"""bin/load_ensembl_gbk_annotations.py: load Ensembl GenBank annotation into the gene tables (#1414)."""

import gzip
import importlib.util
import io
import sys
from pathlib import Path

import pytest

# Only covers a bin/ script, so CI skips it (see pytest.ini)
pytestmark = pytest.mark.bin_script

# The loader's GenBank parsing uses biocode, which is in docker/requirements.txt but not the test requirements
pytest.importorskip("biocode")

from Bio import SeqIO  # noqa: E402
from Bio.Seq import Seq  # noqa: E402
from Bio.SeqFeature import FeatureLocation, SeqFeature  # noqa: E402
from Bio.SeqRecord import SeqRecord  # noqa: E402

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "load_ensembl_gbk_annotations.py"

RAT = 6
RELEASE = 116
FTP_LISTING = "https://ftp.ensembl.org/pub/release-116/genbank/rattus_norvegicus/"

# File names as Ensembl release 116 writes them (rat moved to the GRCr8 assembly)
CHR20_FILE = "Rattus_norvegicus.GRCr8.116.primary_assembly.20.dat.gz"
NONCHROM_FILE = "Rattus_norvegicus.GRCr8.116.nonchromosomal.dat.gz"
# Older naming, which the loader has always read; used where the test is not about file names
OLD_STYLE_FILE = "Rattus_norvegicus.Rnor_6.0.94.chromosome.20.dat.gz"


@pytest.fixture(scope="module")
def loader():
    spec = importlib.util.spec_from_file_location("load_ensembl_gbk_annotations", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# ---------------------------------------------------------------- a fake database

class FakeCursor:
    """Records every query. Answers the "is this release loaded?" check from existing_releases."""

    def __init__(self, existing_releases=()):
        self.existing_releases = set(existing_releases)
        self.executed = []
        self.lastrowid = 0
        self._rows = []

    def execute(self, query, params=()):
        query = " ".join(query.split())
        self.executed.append((query, tuple(params)))
        self._rows = []
        if query.startswith("SELECT") and "FROM gene WHERE" in query:
            organism_id, release = params
            if release in self.existing_releases:
                self._rows = [(1,)]
        elif query.startswith("INSERT INTO gene "):
            self.lastrowid += 1

    def __iter__(self):
        return iter(self._rows)

    def fetchone(self):
        return self._rows[0] if self._rows else None

    def fetchall(self):
        return list(self._rows)

    def close(self):
        pass

    def inserts(self, table):
        return [params for query, params in self.executed if query.startswith(f"INSERT INTO {table} ")]


class FakeConnection:
    def __init__(self, cursor):
        self.cursor = cursor
        self.commits = 0

    def get_cursor(self, use_dict=False):
        return self.cursor

    def commit(self):
        self.commits += 1

    def close(self):
        pass


@pytest.fixture
def fake_db(loader, monkeypatch):
    """Point the loader at a fake database; returns a function to set which releases are already loaded."""
    state = {"cursor": FakeCursor()}

    def set_existing_releases(*releases):
        state["cursor"] = FakeCursor(existing_releases=releases)
        return state["cursor"]

    monkeypatch.setattr(loader.geardb, "Connection", lambda: FakeConnection(state["cursor"]))
    set_existing_releases.state = state
    return set_existing_releases


# ---------------------------------------------------------------- GenBank fixtures

def gene_record(name, ensembl_version, symbol, go_xrefs=()):
    """One GenBank record with a single protein-coding gene, written the way Ensembl writes them."""
    gene_qualifier = {"gene": [ensembl_version]}
    features = [
        SeqFeature(FeatureLocation(0, 120), type="source", qualifiers={"organism": ["Rattus norvegicus"]}),
        SeqFeature(FeatureLocation(0, 90, strand=1), type="gene",
                   qualifiers={**gene_qualifier, "locus_tag": [symbol],
                               "note": [f"{symbol} protein [Source:RGD Symbol;Acc:RGD:1]"]}),
        SeqFeature(FeatureLocation(0, 90, strand=1), type="mRNA", qualifiers=dict(gene_qualifier)),
        SeqFeature(FeatureLocation(0, 90, strand=1), type="CDS",
                   qualifiers={**gene_qualifier, "note": ["transcript_id=ENSRNOT00000000001.1"],
                               "db_xref": ["RefSeq_mRNA_predicted:XM_000000001", "UniParc:UPI0000000001", *go_xrefs]}),
    ]
    record = SeqRecord(Seq("ACGT" * 30), id=name, name=name, description="test record",
                       annotations={"molecule_type": "DNA"}, features=features)
    return record


def gbk_gz_bytes(record):
    text = io.StringIO()
    SeqIO.write(record, text, "genbank")
    return gzip.compress(text.getvalue().encode())


def write_gbk(path, record):
    path.write_bytes(gbk_gz_bytes(record))


def run_main(loader, monkeypatch, *args):
    monkeypatch.setattr(sys, "argv", ["load_ensembl_gbk_annotations.py", *args])
    loader.main()


# ---------------------------------------------------------------- file names

class TestEnsemblFileNames:
    @pytest.mark.parametrize("file_name, molecule", [
        (CHR20_FILE, "20"),                                                             # release 116 naming
        ("Gallus_gallus.bGalGal1.mat.broiler.GRCg7b.116.primary_assembly.Z.dat.gz", "Z"),
        (OLD_STYLE_FILE, "20"),                                                         # older naming
        (NONCHROM_FILE, "nonchromosomal"),
    ])
    def test_molecule_comes_from_file_name(self, loader, monkeypatch, fake_db, tmp_path, file_name, molecule):
        """Regression for #1414: release 116 names files '...primary_assembly.<chr>.dat.gz', which crashed the loader."""
        cursor = fake_db()
        write_gbk(tmp_path / file_name, gene_record("20", "ENSRNOG00000030109.6", "Kpna5"))

        run_main(loader, monkeypatch, "-i", str(tmp_path), "-id", str(RAT), "-r", str(RELEASE))

        [gene] = cursor.inserts("gene")
        ensembl_id, ensembl_version, release, genbank_acc, organism_id, gene_molecule, *_rest = gene
        assert (ensembl_id, ensembl_version, release, organism_id, gene_molecule) == (
            "ENSRNOG00000030109", "ENSRNOG00000030109.6", RELEASE, RAT, molecule)

    def test_unrecognized_file_name_stops_with_message(self, loader, monkeypatch, fake_db, tmp_path):
        """Regression for #1414: an unexpected name should stop with a clear message, not an AttributeError."""
        fake_db()
        write_gbk(tmp_path / "Rattus_norvegicus.GRCr8.116.scaffold.dat.gz", gene_record("x", "ENSRNOG00000000001.1", "Abc1"))

        with pytest.raises(SystemExit, match="scaffold"):
            run_main(loader, monkeypatch, "-i", str(tmp_path), "-id", str(RAT), "-r", str(RELEASE))


# ---------------------------------------------------------------- GO cross-references

class TestGoCrossReferences:
    def test_doubled_go_prefix_is_stored_once(self, loader, monkeypatch, fake_db, tmp_path):
        """Regression for #1414: release 116 writes some GO xrefs as 'GO:GO:0006412'. They belong in gene_go_link as
        'GO:0006412' only, but the cross-reference parser read the source as 'GO:GO' and also stored them in gene_dbxref."""
        cursor = fake_db()
        write_gbk(tmp_path / OLD_STYLE_FILE,
                  gene_record("20", "ENSRNOG00000030109.6", "Kpna5", go_xrefs=["GO:0005515", "GO:GO:0006412"]))

        run_main(loader, monkeypatch, "-i", str(tmp_path), "-id", str(RAT), "-r", str(RELEASE))

        assert sorted(go_id for _gene_id, go_id in cursor.inserts("gene_go_link")) == ["GO:0005515", "GO:0006412"]
        # GO terms go to gene_go_link only, never into the general cross-reference table
        assert sorted(xref for _gene_id, xref in cursor.inserts("gene_dbxref")) == [
            "RefSeq_mRNA_predicted:XM_000000001", "UniParc:UPI0000000001"]


# ---------------------------------------------------------------- loading a release twice

class TestReleaseAlreadyLoaded:
    def test_refuses_to_load_a_release_twice(self, loader, monkeypatch, fake_db, tmp_path):
        """Regression for #1414: the gene table has no unique key, so a second load would duplicate every gene."""
        cursor = fake_db(RELEASE)
        write_gbk(tmp_path / OLD_STYLE_FILE, gene_record("20", "ENSRNOG00000030109.6", "Kpna5"))

        with pytest.raises(SystemExit, match="already"):
            run_main(loader, monkeypatch, "-i", str(tmp_path), "-id", str(RAT), "-r", str(RELEASE))

        assert cursor.inserts("gene") == []

    def test_other_releases_do_not_block(self, loader, monkeypatch, fake_db, tmp_path):
        cursor = fake_db(94, 99)
        write_gbk(tmp_path / OLD_STYLE_FILE, gene_record("20", "ENSRNOG00000030109.6", "Kpna5"))

        run_main(loader, monkeypatch, "-i", str(tmp_path), "-id", str(RAT), "-r", str(RELEASE))

        assert len(cursor.inserts("gene")) == 1


# ---------------------------------------------------------------- downloading from Ensembl

@pytest.fixture
def fake_ensembl_ftp(loader, monkeypatch):
    """Serve an Ensembl release directory listing and two GenBank files from memory."""
    listing = (
        "<html><body>"
        '<a href="CHECKSUMS">CHECKSUMS</a> <a href="README">README</a> '
        f'<a href="{CHR20_FILE}">{CHR20_FILE}</a> <a href="{NONCHROM_FILE}">{NONCHROM_FILE}</a>'
        "</body></html>"
    )
    responses = {
        FTP_LISTING: listing.encode(),
        FTP_LISTING + CHR20_FILE: gbk_gz_bytes(gene_record("20", "ENSRNOG00000030109.6", "Kpna5")),
        FTP_LISTING + NONCHROM_FILE: gbk_gz_bytes(gene_record("KZ1", "ENSRNOG00000090001.1", "Novel1")),
    }
    requested = []

    def fake_urlopen(request, timeout=None):
        url = getattr(request, "full_url", request)
        requested.append(url)
        if url not in responses:
            raise AssertionError(f"unexpected request: {url}")
        return io.BytesIO(responses[url])

    monkeypatch.setattr("urllib.request.urlopen", fake_urlopen)
    return requested


class TestDownload:
    def test_downloads_species_release_into_download_dir(self, loader, monkeypatch, fake_db, fake_ensembl_ftp, tmp_path):
        """#1414: '-s <species> -r <release>' fetches that release's GenBank files from Ensembl before loading."""
        cursor = fake_db()
        download_dir = tmp_path / "downloads"

        run_main(loader, monkeypatch, "-s", "rattus_norvegicus", "-id", str(RAT), "-r", str(RELEASE),
                 "--download_dir", str(download_dir))

        assert sorted(p.name for p in download_dir.iterdir()) == sorted([CHR20_FILE, NONCHROM_FILE])
        assert sorted((gene[0], gene[5]) for gene in cursor.inserts("gene")) == [
            ("ENSRNOG00000030109", "20"), ("ENSRNOG00000090001", "nonchromosomal")]

    def test_already_loaded_release_is_not_downloaded(self, loader, monkeypatch, fake_db, fake_ensembl_ftp, tmp_path):
        fake_db(RELEASE)

        with pytest.raises(SystemExit, match="already"):
            run_main(loader, monkeypatch, "-s", "rattus_norvegicus", "-id", str(RAT), "-r", str(RELEASE))

        assert fake_ensembl_ftp == []

    def test_needs_input_dir_or_species(self, loader, monkeypatch, fake_db):
        fake_db()
        with pytest.raises(SystemExit):
            run_main(loader, monkeypatch, "-id", str(RAT), "-r", str(RELEASE))


# ---------------------------------------------------------------- finding lib/

LIB_DIR = SCRIPT.parents[1] / "lib"


def test_finds_lib_when_run_by_bare_name(monkeypatch):
    """Regression for #1414: `python3 load_ensembl_gbk_annotations.py` from bin/ failed with "No module named geardb".

    The script built its lib path from dirname(sys.argv[0]), which is "" for a bare name, giving "/../lib".
    """
    monkeypatch.chdir(SCRIPT.parent)
    monkeypatch.setattr(sys, "argv", [SCRIPT.name])
    # Start from a sys.path without gEAR's lib, so only the script can add it
    monkeypatch.setattr(sys, "path", [p for p in sys.path if Path(p or ".").resolve() != LIB_DIR])

    spec = importlib.util.spec_from_file_location("load_ensembl_gbk_annotations_bare_name", SCRIPT)
    spec.loader.exec_module(importlib.util.module_from_spec(spec))

    assert LIB_DIR in [Path(p or ".").resolve() for p in sys.path]
