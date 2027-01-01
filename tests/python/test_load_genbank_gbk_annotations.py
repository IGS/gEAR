"""bin/load_genbank_gbk_annotations.py: load NCBI GenBank (.gbff/.gbk) annotation into the gene tables (#1414).

This script replaces load_genbank_gbk_annotations_v2.py, so it also covers v2's options:
-f (one file), -a/-g (which qualifiers hold the gene ID and symbol) and --dry_run.

GenBank-loaded rows hold NCBI GeneIDs (or locus tags) in the ensembl_id column. Their
release is stored as a negative number (-r 106 becomes -106, and no -r becomes -1,
meaning "not applicable"), so gear.utils.gene_mapping (which only uses releases of 1
or more) never treats them as Ensembl IDs, and they can't collide with an Ensembl
release of the same number.
"""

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

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "load_genbank_gbk_annotations.py"
LIB_DIR = SCRIPT.parents[1] / "lib"

ORGANISM = 8
NCBI_RELEASE = 106          # what the user passes with -r
STORED_RELEASE = -106       # what lands in gene.ensembl_release


@pytest.fixture(scope="module")
def loader():
    spec = importlib.util.spec_from_file_location("load_genbank_gbk_annotations", SCRIPT)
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

    def get_cursor(self, use_dict=False):
        return self.cursor

    def commit(self):
        pass

    def close(self):
        pass


@pytest.fixture
def fake_db(loader, monkeypatch):
    """Point the loader at a fake database; call it with the (stored) releases already loaded."""

    def make(*existing_releases):
        cursor = FakeCursor(existing_releases=existing_releases)
        monkeypatch.setattr(loader.geardb, "Connection", lambda: FakeConnection(cursor))
        return cursor

    return make


# ---------------------------------------------------------------- GenBank fixtures

def ncbi_record(chromosome="20", gene_qualifiers=None):
    """One NCBI RefSeq-style record with a single protein-coding gene."""
    if gene_qualifiers is None:
        gene_qualifiers = {"gene": ["Kpna5"], "db_xref": ["GeneID:100912345"]}
    source_qualifiers = {"organism": ["Rattus norvegicus"]}
    if chromosome is not None:
        source_qualifiers["chromosome"] = [chromosome]
    shared = {key: gene_qualifiers[key] for key in ("gene", "locus_tag") if key in gene_qualifiers}

    features = [
        SeqFeature(FeatureLocation(0, 120), type="source", qualifiers=source_qualifiers),
        SeqFeature(FeatureLocation(0, 90, strand=1), type="gene", qualifiers=dict(gene_qualifiers)),
        SeqFeature(FeatureLocation(0, 90, strand=1), type="mRNA",
                   qualifiers={**shared, "product": ["karyopherin subunit alpha 5"],
                               "transcript_id": ["XM_000000001.1"]}),
        SeqFeature(FeatureLocation(0, 90, strand=1), type="CDS",
                   qualifiers={**shared, "product": ["importin subunit alpha-6"],
                               "protein_id": ["XP_000000001.1"], "db_xref": ["GeneID:100912345"]}),
    ]
    return SeqRecord(Seq("ACGT" * 30), id="NC_086038.1", name="NC_086038",
                     description="test record", annotations={"molecule_type": "DNA"}, features=features)


def genbank_text(record):
    text = io.StringIO()
    SeqIO.write(record, text, "genbank")
    return text.getvalue()


def write_gbff_gz(path, record):
    path.write_bytes(gzip.compress(genbank_text(record).encode()))
    return path


def write_gbk(path, record):
    path.write_text(genbank_text(record))
    return path


def run_main(loader, monkeypatch, *args):
    monkeypatch.setattr(sys, "argv", [SCRIPT.name, *args])
    loader.main()


def gene_row(insert):
    """The columns of an INSERT INTO gene the tests check, by name."""
    (ensembl_id, _version, release, _genbank_acc, organism_id, molecule, _start, _stop, symbol, _product,
     _biotype) = insert
    return {"id": ensembl_id, "release": release, "organism_id": organism_id, "molecule": molecule,
            "symbol": symbol}


# ---------------------------------------------------------------- input files

class TestInputFiles:
    def test_reads_gzipped_gbff_from_a_directory(self, loader, monkeypatch, fake_db, tmp_path):
        """NCBI ships GCF_*_genomic.gbff.gz; the loader reads it without unpacking first."""
        cursor = fake_db()
        write_gbff_gz(tmp_path / "GCF_036323735.1_GRCr8_genomic.gbff.gz", ncbi_record())

        run_main(loader, monkeypatch, "-i", str(tmp_path), "-id", str(ORGANISM), "-r", str(NCBI_RELEASE))

        assert [gene_row(g) for g in cursor.inserts("gene")] == [
            {"id": "100912345", "release": STORED_RELEASE, "organism_id": ORGANISM, "molecule": "20",
             "symbol": "Kpna5"}]

    def test_reads_one_file_with_f(self, loader, monkeypatch, fake_db, tmp_path):
        cursor = fake_db()
        gbk = write_gbk(tmp_path / "genome.gbk", ncbi_record())

        run_main(loader, monkeypatch, "-f", str(gbk), "-id", str(ORGANISM), "-r", str(NCBI_RELEASE))

        assert [gene_row(g)["id"] for g in cursor.inserts("gene")] == ["100912345"]

    def test_directory_without_annotation_files_is_an_error(self, loader, monkeypatch, fake_db, tmp_path):
        """A directory with no .gbff/.gbk files stops with a message instead of loading nothing quietly."""
        cursor = fake_db()
        (tmp_path / "README.txt").write_text("not annotation")

        with pytest.raises(SystemExit, match="gbff"):
            run_main(loader, monkeypatch, "-i", str(tmp_path), "-id", str(ORGANISM), "-r", str(NCBI_RELEASE))

        assert cursor.inserts("gene") == []

    def test_record_without_chromosome_is_still_loaded(self, loader, monkeypatch, fake_db, tmp_path):
        """Plasmids and unplaced scaffolds have no chromosome qualifier; their genes are loaded anyway (v2 behavior)."""
        cursor = fake_db()
        write_gbk(tmp_path / "genome.gbff", ncbi_record(chromosome=None))

        run_main(loader, monkeypatch, "-i", str(tmp_path), "-id", str(ORGANISM), "-r", str(NCBI_RELEASE))

        assert [gene_row(g)["id"] for g in cursor.inserts("gene")] == ["100912345"]


# ---------------------------------------------------------------- which qualifiers hold the ID and symbol

class TestQualifiers:
    def test_locus_tag_as_gene_id(self, loader, monkeypatch, fake_db, tmp_path):
        """-a locus_tag uses the locus tag as the gene ID, for genomes (such as bacteria) without GeneID xrefs."""
        cursor = fake_db()
        record = ncbi_record(gene_qualifiers={"gene": ["ftsZ"], "locus_tag": ["WD_RS00005"]})
        write_gbk(tmp_path / "genome.gbff", record)

        run_main(loader, monkeypatch, "-i", str(tmp_path), "-id", str(ORGANISM), "-r", str(NCBI_RELEASE),
                 "-a", "locus_tag")

        assert [(gene_row(g)["id"], gene_row(g)["symbol"]) for g in cursor.inserts("gene")] == [("WD_RS00005", "ftsZ")]


# ---------------------------------------------------------------- releases

class TestReleases:
    def test_release_is_stored_as_negative(self, loader, monkeypatch, fake_db, tmp_path):
        """-r 106 is stored as -106, so gene_mapping never mistakes GeneIDs for Ensembl release 106."""
        cursor = fake_db()
        write_gbk(tmp_path / "genome.gbff", ncbi_record())

        run_main(loader, monkeypatch, "-i", str(tmp_path), "-id", str(ORGANISM), "-r", str(NCBI_RELEASE))

        assert {gene_row(g)["release"] for g in cursor.inserts("gene")} == {STORED_RELEASE}

    def test_already_loaded_release_is_refused(self, loader, monkeypatch, fake_db, tmp_path):
        """Loading the same release twice would duplicate every gene, so it is refused before any insert."""
        cursor = fake_db(STORED_RELEASE)
        write_gbk(tmp_path / "genome.gbff", ncbi_record())

        with pytest.raises(SystemExit, match="already loaded"):
            run_main(loader, monkeypatch, "-i", str(tmp_path), "-id", str(ORGANISM), "-r", str(NCBI_RELEASE))

        assert cursor.inserts("gene") == []

    def test_an_ensembl_release_of_the_same_number_does_not_block(self, loader, monkeypatch, fake_db, tmp_path):
        cursor = fake_db(NCBI_RELEASE)
        write_gbk(tmp_path / "genome.gbff", ncbi_record())

        run_main(loader, monkeypatch, "-i", str(tmp_path), "-id", str(ORGANISM), "-r", str(NCBI_RELEASE))

        assert len(cursor.inserts("gene")) == 1

    def test_no_release_is_stored_as_minus_one(self, loader, monkeypatch, fake_db, tmp_path):
        """Without -r no release number applies, so -1 ("not applicable") is stored (the value GenBank loads have always used)."""
        cursor = fake_db()
        write_gbk(tmp_path / "genome.gbff", ncbi_record())

        run_main(loader, monkeypatch, "-i", str(tmp_path), "-id", str(ORGANISM))

        assert {gene_row(g)["release"] for g in cursor.inserts("gene")} == {-1}

    def test_release_not_applicable_already_loaded_is_refused(self, loader, monkeypatch, fake_db, tmp_path):
        cursor = fake_db(-1)
        write_gbk(tmp_path / "genome.gbff", ncbi_record())

        with pytest.raises(SystemExit, match="already loaded"):
            run_main(loader, monkeypatch, "-i", str(tmp_path), "-id", str(ORGANISM))

        assert cursor.inserts("gene") == []

    @pytest.mark.parametrize("release", ["0", "-5", "1"])
    def test_release_must_be_above_one(self, loader, monkeypatch, fake_db, tmp_path, release):
        """-r must be 2 or more: 0 and negatives make no sense, and 1 would be stored as -1, "not applicable"."""
        cursor = fake_db()
        write_gbk(tmp_path / "genome.gbff", ncbi_record())

        with pytest.raises(SystemExit):
            run_main(loader, monkeypatch, "-i", str(tmp_path), "-id", str(ORGANISM), "-r", release)

        assert cursor.inserts("gene") == []

    def test_dry_run_writes_nothing(self, loader, monkeypatch, fake_db, tmp_path):
        cursor = fake_db()
        write_gbk(tmp_path / "genome.gbff", ncbi_record())

        run_main(loader, monkeypatch, "-i", str(tmp_path), "-id", str(ORGANISM), "-r", str(NCBI_RELEASE),
                 "--dry_run")

        assert [query for query, _params in cursor.executed if query.startswith("INSERT")] == []


# ---------------------------------------------------------------- finding lib/

def test_finds_lib_when_run_by_bare_name(monkeypatch):
    """Regression for #1414: `python3 load_genbank_gbk_annotations.py` from bin/ failed with "No module named geardb".

    The script built its lib path from dirname(sys.argv[0]), which is "" for a bare name, giving "/../lib".
    """
    monkeypatch.chdir(SCRIPT.parent)
    monkeypatch.setattr(sys, "argv", [SCRIPT.name])
    # Start from a sys.path without gEAR's lib, so only the script can add it
    monkeypatch.setattr(sys, "path", [p for p in sys.path if Path(p or ".").resolve() != LIB_DIR])

    spec = importlib.util.spec_from_file_location("load_genbank_gbk_annotations_bare_name", SCRIPT)
    spec.loader.exec_module(importlib.util.module_from_spec(spec))

    assert LIB_DIR in [Path(p or ".").resolve() for p in sys.path]
