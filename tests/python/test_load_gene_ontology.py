"""bin/load_gene_ontology.py: load GO terms from go-basic.obo into the `go` table (#1414).

Gene annotation loads link genes to GO IDs (gene_go_link), but geardb.Gene.load_go_terms
inner-joins the `go` table, so a link to a term missing from `go` is hidden. Refreshing
the gene annotations therefore needs a GO refresh that can run against a filled table.
"""

import importlib.util
import io
import sys
import types
from pathlib import Path

import mysql.connector
import pytest

# Only covers a bin/ script, so CI skips it (see pytest.ini)
pytestmark = pytest.mark.bin_script

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "load_gene_ontology.py"
GO_BASIC_URL = "https://purl.obolibrary.org/obo/go/go-basic.obo"

# A trimmed go-basic.obo: header, three terms (one obsolete), then the [Typedef]
# stanzas that end the real file.
OBO_HEADER = """format-version: 1.2
data-version: releases/2026-07-26
subsetdef: goslim_generic "Generic GO slim"
ontology: go
"""

TERMS = """
[Term]
id: GO:0000001
name: mitochondrion inheritance
namespace: biological_process
def: "The distribution of mitochondria into daughter cells." [GOC:mcc]
is_a: GO:0048308 ! organelle inheritance

[Term]
id: GO:0000005
name: obsolete ribosomal chaperone activity
namespace: molecular_function
def: "OBSOLETE. Assists in the correct assembly of ribosomes." [GOC:jl]
is_obsolete: true

[Term]
id: GO:0005515
name: protein binding
namespace: molecular_function
def: "Binding to a protein." [GOC:go_curators]
"""

TYPEDEFS = """
[Typedef]
id: negatively_regulates
name: negatively regulates
namespace: external
xref: RO:0002212

[Typedef]
id: regulates
name: regulates
namespace: external
xref: RO:0002211
is_transitive: true
"""

# What the `go` table should hold after loading TERMS: (name, namespace, def).
# `def` keeps the OBO text as-is, quotes and references included, like the rows already loaded.
EXPECTED_TERMS = {
    "GO:0000001": (
        "mitochondrion inheritance", "biological_process",
        '"The distribution of mitochondria into daughter cells." [GOC:mcc]',
    ),
    # Obsolete terms are kept: older annotation releases can still link to them.
    "GO:0000005": (
        "obsolete ribosomal chaperone activity", "molecular_function",
        '"OBSOLETE. Assists in the correct assembly of ribosomes." [GOC:jl]',
    ),
    "GO:0005515": ("protein binding", "molecular_function", '"Binding to a protein." [GOC:go_curators]'),
}


@pytest.fixture(scope="module")
def loader():
    spec = importlib.util.spec_from_file_location("load_gene_ontology", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# ---------------------------------------------------------------- a fake database

class FakeGoTable:
    """The `go` table, keyed on its primary key go_id, behind a cursor that enforces that key."""

    def __init__(self, rows=None):
        self.rows = dict(rows or {})

    def insert(self, query, params):
        go_id, name, namespace, definition = params[:4]
        if go_id in self.rows and "ON DUPLICATE KEY UPDATE" not in query.upper():
            raise mysql.connector.IntegrityError(
                msg=f"1062 (23000): Duplicate entry '{go_id}' for key 'go.PRIMARY'", errno=1062
            )
        self.rows[go_id] = (name, namespace, definition)


class FakeCursor:
    def __init__(self, table):
        self.table = table

    def execute(self, query, params=()):
        if " ".join(query.split()).upper().startswith("INSERT INTO GO "):
            self.table.insert(query, params)

    def executemany(self, query, seq_of_params):
        for params in seq_of_params:
            self.execute(query, params)

    def fetchall(self):
        return []

    def close(self):
        pass


class FakeConnection:
    """Works as both a mysql.connector connection (cursor) and a geardb.Connection (get_cursor)."""

    def __init__(self, table):
        self.table = table

    def cursor(self, *args, **kwargs):
        return FakeCursor(self.table)

    def get_cursor(self, use_dict=False):
        return FakeCursor(self.table)

    def commit(self):
        pass

    def close(self):
        pass


@pytest.fixture
def fake_db(loader, monkeypatch, tmp_path):
    """Back both connection routes with one fake `go` table; call it with any rows already loaded.

    The pre-#1414 loader connects with mysql.connector using ./gear.ini, so a stub
    gear.ini is written to the working folder and mysql.connector.connect is faked
    too. `connections` records which route was used.
    """
    monkeypatch.chdir(tmp_path)
    (tmp_path / "gear.ini").write_text("[database]\nuser = u\npassword = p\nhost = h\nname = n\n")

    def make(existing_rows=None):
        table = FakeGoTable(existing_rows)
        connections = []

        def mysql_connect(**kwargs):
            connections.append("mysql.connector")
            return FakeConnection(table)

        def geardb_connection():
            connections.append("geardb")
            return FakeConnection(table)

        monkeypatch.setattr(mysql.connector, "connect", mysql_connect)
        monkeypatch.setattr(loader, "geardb", types.SimpleNamespace(Connection=geardb_connection), raising=False)
        return table, connections

    return make


def write_obo(tmp_path, text):
    path = tmp_path / "go-basic.obo"
    path.write_text(text)
    return path


def run_main(loader, monkeypatch, *args):
    monkeypatch.setattr(sys, "argv", ["load_gene_ontology.py", *args])
    loader.main()


# ---------------------------------------------------------------- parsing

class TestParsing:
    def test_every_term_is_loaded_and_typedefs_are_not(self, loader, monkeypatch, fake_db, tmp_path):
        """The last [Term] before the [Typedef] stanzas is loaded, and no typedef becomes a GO term.

        go-basic.obo ends with [Typedef] stanzas. The old loop let their id/name lines overwrite the
        last term, then never saved it.
        """
        table, _ = fake_db()
        obo = write_obo(tmp_path, OBO_HEADER + TERMS + TYPEDEFS)

        run_main(loader, monkeypatch, "-i", str(obo))

        assert table.rows == EXPECTED_TERMS

    def test_last_term_in_file_is_loaded(self, loader, monkeypatch, fake_db, tmp_path):
        """A file that ends on a [Term] stanza still loads that term."""
        table, _ = fake_db()
        obo = write_obo(tmp_path, OBO_HEADER + TERMS)

        run_main(loader, monkeypatch, "-i", str(obo))

        assert table.rows == EXPECTED_TERMS


# ---------------------------------------------------------------- refreshing a filled table

class TestRefresh:
    def test_existing_terms_are_updated_and_new_terms_added(self, loader, monkeypatch, fake_db, tmp_path):
        """Loading into a table that already has terms updates them instead of failing on the primary key."""
        table, _ = fake_db({"GO:0000001": ("old name", "biological_process", '"Old definition." [GOC:old]')})
        obo = write_obo(tmp_path, OBO_HEADER + TERMS + TYPEDEFS)

        run_main(loader, monkeypatch, "-i", str(obo))

        assert table.rows == EXPECTED_TERMS

    def test_terms_missing_from_the_new_file_are_kept(self, loader, monkeypatch, fake_db, tmp_path):
        """Terms no longer in go-basic.obo stay in the table, since older gene_go_link rows may use them."""
        retired = {"GO:0099999": ("retired term", "cellular_component", '"Gone from GO." [GOC:x]')}
        table, _ = fake_db(retired)
        obo = write_obo(tmp_path, OBO_HEADER + TERMS)

        run_main(loader, monkeypatch, "-i", str(obo))

        assert table.rows == {**retired, **EXPECTED_TERMS}


# ---------------------------------------------------------------- connecting and downloading

class TestConnection:
    def test_connects_through_geardb(self, loader, monkeypatch, fake_db, tmp_path):
        """The loader uses geardb.Connection (gEAR's own gear.ini) rather than a gear.ini in the working folder."""
        _, connections = fake_db()
        obo = write_obo(tmp_path, OBO_HEADER + TERMS)

        run_main(loader, monkeypatch, "-i", str(obo))

        assert connections == ["geardb"]


class TestDownload:
    def test_downloads_go_basic_when_no_input_file_is_given(self, loader, monkeypatch, fake_db, tmp_path):
        """Without -i the loader downloads the current go-basic.obo and loads it."""
        table, _ = fake_db()
        requested = []

        def fake_urlopen(request, timeout=None):
            url = getattr(request, "full_url", request)
            requested.append(url)
            if url != GO_BASIC_URL:
                raise AssertionError(f"unexpected request: {url}")
            return io.BytesIO((OBO_HEADER + TERMS + TYPEDEFS).encode())

        monkeypatch.setattr("urllib.request.urlopen", fake_urlopen)

        run_main(loader, monkeypatch)

        assert requested == [GO_BASIC_URL]
        assert table.rows == EXPECTED_TERMS


# ---------------------------------------------------------------- finding lib/

LIB_DIR = SCRIPT.parents[1] / "lib"


def test_finds_lib_when_run_by_bare_name(monkeypatch):
    """Regression for #1414: `python3 load_gene_ontology.py` from bin/ failed with "No module named geardb".

    The script built its lib path from dirname(sys.argv[0]), which is "" for a bare name, giving "/../lib".
    """
    monkeypatch.chdir(SCRIPT.parent)
    monkeypatch.setattr(sys, "argv", [SCRIPT.name])
    # Start from a sys.path without gEAR's lib, so only the script can add it
    monkeypatch.setattr(sys, "path", [p for p in sys.path if Path(p or ".").resolve() != LIB_DIR])

    spec = importlib.util.spec_from_file_location("load_gene_ontology_bare_name", SCRIPT)
    spec.loader.exec_module(importlib.util.module_from_spec(spec))

    assert LIB_DIR in [Path(p or ".").resolve() for p in sys.path]
