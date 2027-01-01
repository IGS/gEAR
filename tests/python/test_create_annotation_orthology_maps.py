"""bin/create_annotation_orthology_maps.py: build orthomap HDF5 files from Alliance and Ensembl Compara downloads (#516)."""

import gzip
import importlib.util
import io
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import pytest

# Only covers a bin/ script, so CI skips it (see pytest.ini)
pytestmark = pytest.mark.bin_script

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "create_annotation_orthology_maps.py"

ORTHO_HEADER_COLUMNS = [
    "Gene1ID", "Gene1Symbol", "Gene1SpeciesTaxonID", "Gene1SpeciesName",
    "Gene2ID", "Gene2Symbol", "Gene2SpeciesTaxonID", "Gene2SpeciesName",
    "Algorithms", "AlgorithmsMatch", "OutOfAlgorithms", "IsBestScore", "IsBestRevScore",
]
XREF_HEADER_COLUMNS = ["GeneID", "GlobalCrossReferenceID", "CrossReferenceCompleteURL", "ResourceDescriptorPage", "TaxonID"]

MOUSE = "NCBITaxon:10090"
HUMAN = "NCBITaxon:9606"
YEAST = "NCBITaxon:559292"


@pytest.fixture(scope="module")
def orthomaps():
    spec = importlib.util.spec_from_file_location("create_annotation_orthology_maps", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def write_alliance_tsv(path, columns, rows, version="9.0.0"):
    """Write a gzipped TSV with the same kind of comment header the Alliance downloads have."""
    lines = ["#" * 20, "#", "# Source: Alliance of Genome Resources (Alliance)"]
    if version is not None:
        lines.append(f"# Alliance Database Version: {version}")
    lines += ["#", "#" * 20, "\t".join(columns)]
    lines += ["\t".join(row) for row in rows]
    with gzip.open(path, "wt") as fh:
        fh.write("\n".join(lines) + "\n")


def xref_row(gene_id, xref_id, taxon):
    return [gene_id, xref_id, "http://example.org/" + xref_id, "generic_cross_reference", taxon]


def ortho_row(gene1, symbol1, taxon1, gene2, symbol2, taxon2, match_count):
    return [gene1, symbol1, taxon1, "species 1", gene2, symbol2, taxon2, "species 2",
            "OMA|PANTHER", str(match_count), "9", "Yes", "Yes"]


XREF_ROWS = [
    xref_row("MGI:104654", "ENSEMBL:ENSMUSG00000073043", MOUSE),     # Atoh1
    xref_row("MGI:104654", "NCBI_Gene:11921", MOUSE),                 # not Ensembl: ignored
    xref_row("HGNC:797", "ENSEMBL:ENSG00000172238", HUMAN),           # ATOH1
    xref_row("MGI:95661", "ENSEMBL:ENSMUSG00000000001", MOUSE),       # Gnai3, older ID
    xref_row("MGI:95661", "ENSEMBL:ENSMUSG00000099999", MOUSE),       # Gnai3, newer ID wins
    xref_row("HGNC:4387", "ENSEMBL:ENSG00000065135", HUMAN),          # GNAI3
    xref_row("SGD:S000002810", "ENSEMBL:YDR402C", YEAST),             # taxon not requested
    # MGI:1 (Nomap) has no Ensembl cross-reference at all
]

ORTHO_ROWS = [
    ortho_row("MGI:104654", "Atoh1", MOUSE, "HGNC:797", "ATOH1", HUMAN, 8),
    ortho_row("MGI:95661", "Gnai3", MOUSE, "HGNC:4387", "GNAI3", HUMAN, 9),
    ortho_row("MGI:1", "Nomap", MOUSE, "HGNC:797", "ATOH1", HUMAN, 1),
    ortho_row("HGNC:797", "ATOH1", HUMAN, "MGI:104654", "Atoh1", MOUSE, 8),
    ortho_row("MGI:104654", "Atoh1", MOUSE, "SGD:S000002810", "DIT2", YEAST, 2),
]


@pytest.fixture
def alliance_dir(tmp_path, orthomaps):
    input_dir = tmp_path / "input"
    input_dir.mkdir()
    write_alliance_tsv(input_dir / orthomaps.XREF_FILE_NAME, XREF_HEADER_COLUMNS, XREF_ROWS)
    write_alliance_tsv(input_dir / orthomaps.ORTHOLOGY_FILE_NAME, ORTHO_HEADER_COLUMNS, ORTHO_ROWS)
    return input_dir


def run_main(orthomaps, monkeypatch, input_dir, output_dir, taxa, extra_args=()):
    """Run the script's main(); input_dir None means the script downloads the files."""
    monkeypatch.setattr(orthomaps, "ALLIANCE_TAXON_TO_ORGANISM_ID", taxa)
    input_args = ["-i", str(input_dir)] if input_dir is not None else []
    monkeypatch.setattr(sys, "argv", ["create_annotation_orthology_maps.py", *input_args, "-o", str(output_dir), *extra_args])
    orthomaps.main()


class TestReadAllianceVersion:
    def test_reads_version_from_header(self, orthomaps, tmp_path):
        path = tmp_path / "file.tsv.gz"
        write_alliance_tsv(path, XREF_HEADER_COLUMNS, [], version="9.3.0")
        assert orthomaps.read_alliance_version(path) == "9.3.0"

    def test_missing_version_returns_none(self, orthomaps, tmp_path):
        path = tmp_path / "file.tsv.gz"
        write_alliance_tsv(path, XREF_HEADER_COLUMNS, [], version=None)
        assert orthomaps.read_alliance_version(path) is None


class TestLoadEnsemblXrefs:
    def test_keeps_only_ensembl_xrefs_for_requested_taxa(self, orthomaps, alliance_dir):
        xrefs = orthomaps.load_ensembl_xrefs(alliance_dir / orthomaps.XREF_FILE_NAME, [10090, 9606])

        assert set(xrefs) == {10090, 9606}
        assert xrefs[9606] == {"HGNC:797": ["ENSG00000172238"], "HGNC:4387": ["ENSG00000065135"]}
        assert xrefs[10090]["MGI:104654"] == ["ENSMUSG00000073043"]
        assert "SGD:S000002810" not in xrefs[10090]

    def test_duplicate_gene_keeps_highest_ensembl_id(self, orthomaps, alliance_dir):
        xrefs = orthomaps.load_ensembl_xrefs(alliance_dir / orthomaps.XREF_FILE_NAME, [10090])
        assert xrefs[10090]["MGI:95661"] == ["ENSMUSG00000099999"]

    def test_duplicate_gene_prefers_id_in_gear_gene_table(self, orthomaps, alliance_dir):
        known = {10090: {"ENSMUSG00000000001", "ENSMUSG00000073043"}}
        xrefs = orthomaps.load_ensembl_xrefs(alliance_dir / orthomaps.XREF_FILE_NAME, [10090], known)
        assert xrefs[10090]["MGI:95661"] == ["ENSMUSG00000000001"]
        # A gene with a single Ensembl ID keeps it, known or not
        assert xrefs[10090]["MGI:104654"] == ["ENSMUSG00000073043"]


class TestChooseEnsemblIds:
    @pytest.mark.parametrize("candidates, known, expected", [
        # Rat genes often have an ENSRNOG00000... ID, which gEAR uses, and a higher ENSRNOG00065... ID
        (["ENSRNOG00065033930", "ENSRNOG00000020196"], {"ENSRNOG00000020196"}, ["ENSRNOG00000020196"]),
        (["ENSRNOG00065033930", "ENSRNOG00000020196"], None, ["ENSRNOG00065033930"]),
        (["ENSRNOG00065033930", "ENSRNOG00000020196"], set(), ["ENSRNOG00065033930"]),
        # gEAR knows both (#1416): both are kept, highest first
        (["ENSG00000000001", "ENSG00000000002"], {"ENSG00000000001", "ENSG00000000002"},
         ["ENSG00000000002", "ENSG00000000001"]),
        # The same ID listed twice is kept once
        (["ENSG00000000001", "ENSG00000000001"], None, ["ENSG00000000001"]),
    ])
    def test_keeps_known_ids_else_highest(self, orthomaps, candidates, known, expected):
        assert orthomaps.choose_ensembl_ids(candidates, known) == expected


class TestMain:
    def test_writes_pairwise_orthomaps(self, orthomaps, monkeypatch, alliance_dir, tmp_path):
        output_dir = tmp_path / "output"
        output_dir.mkdir()
        run_main(orthomaps, monkeypatch, alliance_dir, output_dir, {10090: 1, 9606: 2})

        assert sorted(p.name for p in output_dir.iterdir()) == [
            "orthomap.1.ensembl__2.ensembl.hdf5",
            "orthomap.2.ensembl__1.ensembl.hdf5",
        ]

        mouse_to_human = pd.read_hdf(output_dir / "orthomap.1.ensembl__2.ensembl.hdf5", key="orthomap")
        assert list(mouse_to_human.columns) == ["id1", "gs1", "id2", "gs2", "algorithms_match_count"]
        # Symbols come from the orthology file; the unmapped MGI:1 row and the yeast row are dropped
        assert mouse_to_human.sort_values("id1").to_numpy().tolist() == [
            ["ENSMUSG00000073043", "Atoh1", "ENSG00000172238", "ATOH1", 8],
            ["ENSMUSG00000099999", "Gnai3", "ENSG00000065135", "GNAI3", 9],
        ]

        human_to_mouse = pd.read_hdf(output_dir / "orthomap.2.ensembl__1.ensembl.hdf5", key="orthomap")
        assert human_to_mouse.to_numpy().tolist() == [
            ["ENSG00000172238", "ATOH1", "ENSMUSG00000073043", "Atoh1", 8],
        ]

    def test_gear_db_flag_prefers_gear_gene_table_ids(self, orthomaps, monkeypatch, alliance_dir, tmp_path):
        requested = []

        def fake_load_gear_gene_symbols(organism_ids):
            requested.extend(organism_ids)
            return {1: {"ENSMUSG00000000001"}, 2: set()}

        monkeypatch.setattr(orthomaps, "load_gear_gene_symbols", fake_load_gear_gene_symbols)
        output_dir = tmp_path / "output"
        output_dir.mkdir()
        run_main(orthomaps, monkeypatch, alliance_dir, output_dir, {10090: 1, 9606: 2}, ["--gear_db"])

        # Alliance organisms, plus the Compara ones (chicken, marmoset)
        assert sorted(requested) == [1, 2, 3, 5, 6, 7]
        mouse_to_human = pd.read_hdf(output_dir / "orthomap.1.ensembl__2.ensembl.hdf5", key="orthomap")
        assert mouse_to_human.set_index("gs1").loc["Gnai3", "id1"] == "ENSMUSG00000000001"

    def test_gear_db_flag_keeps_every_id_gear_knows(self, orthomaps, monkeypatch, alliance_dir, tmp_path):
        """Regression for #1416: when gEAR's gene table holds more than one of a gene's Ensembl IDs, the map has a row for each, so datasets on any release can match."""
        monkeypatch.setattr(orthomaps, "load_gear_gene_symbols",
                            lambda organism_ids: {1: {"ENSMUSG00000000001", "ENSMUSG00000099999"}, 2: set()})
        output_dir = tmp_path / "output"
        output_dir.mkdir()
        run_main(orthomaps, monkeypatch, alliance_dir, output_dir, {10090: 1, 9606: 2}, ["--gear_db"])

        mouse_to_human = pd.read_hdf(output_dir / "orthomap.1.ensembl__2.ensembl.hdf5", key="orthomap")
        gnai3 = mouse_to_human[mouse_to_human["gs1"] == "Gnai3"]
        assert sorted(gnai3["id1"]) == ["ENSMUSG00000000001", "ENSMUSG00000099999"]
        assert set(gnai3["id2"]) == {"ENSG00000065135"}

        human_to_mouse = pd.read_hdf(output_dir / "orthomap.2.ensembl__1.ensembl.hdf5", key="orthomap")
        # Atoh1 has a single Ensembl ID, so it keeps one row
        assert human_to_mouse.to_numpy().tolist() == [
            ["ENSG00000172238", "ATOH1", "ENSMUSG00000073043", "Atoh1", 8],
        ]

    def test_mismatched_releases_stop_before_writing(self, orthomaps, monkeypatch, alliance_dir, tmp_path):
        write_alliance_tsv(alliance_dir / orthomaps.XREF_FILE_NAME, XREF_HEADER_COLUMNS, XREF_ROWS, version="9.1.0")
        output_dir = tmp_path / "output"
        output_dir.mkdir()

        with pytest.raises(SystemExit, match="different Alliance releases"):
            run_main(orthomaps, monkeypatch, alliance_dir, output_dir, {10090: 1, 9606: 2})

        assert list(output_dir.iterdir()) == []


# ---------------------------------------------------------------- downloading from the Alliance

FMS = "https://fms.alliancegenome.org/api"
S3 = "https://download.alliancegenome.org/9.0.0"

RELEASES = [
    {"releaseVersion": "8.3.0", "releaseDate": "2025-11-01T00:00:00.000+00:00"},
    {"releaseVersion": "9.0.0", "releaseDate": "2026-05-14T16:00:00.000+00:00"},
    {"releaseVersion": "10.0.0", "releaseDate": "2026-04-01T00:00:00.000+00:00"},   # out, despite listing order
    {"releaseVersion": "10.1.0", "releaseDate": "2026-12-16T10:00:00.000+00:00"},   # scheduled, not out yet
]


def snapshot_file(data_type, sub_type, url):
    return {"dataType": {"name": data_type}, "dataSubType": {"name": sub_type}, "s3Url": url}


SNAPSHOT = {"status": "success", "snapShot": {"dataFiles": [
    snapshot_file("ORTHOLOGY-ALLIANCE", "HUMAN", f"{S3}/ORTHOLOGY-ALLIANCE_HUMAN.tsv.gz"),
    snapshot_file("ORTHOLOGY-ALLIANCE", "COMBINED", f"{S3}/ORTHOLOGY-ALLIANCE_COMBINED_13.tsv.gz"),
    snapshot_file("GENECROSSREFERENCE", "COMBINED", f"{S3}/GENECROSSREFERENCE_COMBINED_11.tsv.gz"),
    snapshot_file("BGI", "COMBINED", f"{S3}/BGI_COMBINED.json.gz"),
]}}


@pytest.fixture
def fake_alliance(orthomaps, monkeypatch, alliance_dir):
    """Serve the FMS API and the two downloads from memory; returns the list of requested URLs."""
    responses = {
        f"{FMS}/releaseversion/all": json.dumps(RELEASES).encode(),
        f"{FMS}/snapshot/release/9.0.0": json.dumps(SNAPSHOT).encode(),
        f"{S3}/ORTHOLOGY-ALLIANCE_COMBINED_13.tsv.gz": (alliance_dir / orthomaps.ORTHOLOGY_FILE_NAME).read_bytes(),
        f"{S3}/GENECROSSREFERENCE_COMBINED_11.tsv.gz": (alliance_dir / orthomaps.XREF_FILE_NAME).read_bytes(),
    }
    requested = []

    def fake_urlopen(request, timeout=None):
        url = request.full_url
        requested.append(url)
        if url not in responses:
            raise AssertionError(f"unexpected request: {url}")
        return io.BytesIO(responses[url])

    monkeypatch.setattr(orthomaps.urllib.request, "urlopen", fake_urlopen)
    return requested


class TestLatestAllianceRelease:
    def test_newest_release_already_out(self, orthomaps, monkeypatch):
        monkeypatch.setattr(orthomaps, "fetch_json", lambda url: RELEASES)
        now = datetime(2026, 12, 8, tzinfo=timezone.utc)
        # 10.1.0 is scheduled for later; 10.0.0 beats 9.0.0 by version, not by listing order
        assert orthomaps.latest_alliance_release(now) == "10.0.0"

    def test_no_release_out_yet_stops(self, orthomaps, monkeypatch):
        monkeypatch.setattr(orthomaps, "fetch_json", lambda url: RELEASES)
        with pytest.raises(SystemExit, match="no release"):
            orthomaps.latest_alliance_release(datetime(2020, 1, 1, tzinfo=timezone.utc))


class TestAllianceFileUrls:
    def test_picks_the_combined_files_of_the_release(self, orthomaps, monkeypatch):
        monkeypatch.setattr(orthomaps, "fetch_json", lambda url: SNAPSHOT)
        assert orthomaps.alliance_file_urls("9.0.0") == {
            orthomaps.ORTHOLOGY_FILE_NAME: f"{S3}/ORTHOLOGY-ALLIANCE_COMBINED_13.tsv.gz",
            orthomaps.XREF_FILE_NAME: f"{S3}/GENECROSSREFERENCE_COMBINED_11.tsv.gz",
        }

    def test_missing_file_stops(self, orthomaps, monkeypatch):
        snapshot = {"snapShot": {"dataFiles": SNAPSHOT["snapShot"]["dataFiles"][:2]}}
        monkeypatch.setattr(orthomaps, "fetch_json", lambda url: snapshot)
        with pytest.raises(SystemExit, match="GENECROSSREFERENCE_COMBINED"):
            orthomaps.alliance_file_urls("9.0.0")

    def test_unknown_release_stops(self, orthomaps, monkeypatch):
        monkeypatch.setattr(orthomaps, "fetch_json", lambda url: {"status": "failure"})
        with pytest.raises(SystemExit, match="no snapshot for release 99.0.0"):
            orthomaps.alliance_file_urls("99.0.0")


class TestMainDownloads:
    def test_downloads_release_into_download_dir(self, orthomaps, monkeypatch, fake_alliance, tmp_path):
        download_dir = tmp_path / "downloads"
        output_dir = tmp_path / "output"
        output_dir.mkdir()
        run_main(orthomaps, monkeypatch, None, output_dir, {10090: 1, 9606: 2},
                 ["--release", "9.0.0", "--download_dir", str(download_dir)])

        # The release was given, so the release list is never fetched
        assert f"{FMS}/releaseversion/all" not in fake_alliance
        assert sorted(p.name for p in download_dir.iterdir()) == sorted([orthomaps.ORTHOLOGY_FILE_NAME, orthomaps.XREF_FILE_NAME])
        assert len(list(output_dir.iterdir())) == 2

    def test_newest_release_into_temporary_dir(self, orthomaps, monkeypatch, fake_alliance, tmp_path):
        monkeypatch.setattr(orthomaps, "latest_alliance_release", lambda: "9.0.0")
        output_dir = tmp_path / "output"
        output_dir.mkdir()
        run_main(orthomaps, monkeypatch, None, output_dir, {10090: 1, 9606: 2})

        assert f"{FMS}/snapshot/release/9.0.0" in fake_alliance
        mouse_to_human = pd.read_hdf(output_dir / "orthomap.1.ensembl__2.ensembl.hdf5", key="orthomap")
        assert set(mouse_to_human["gs1"]) == {"Atoh1", "Gnai3"}

    def test_input_directory_with_release_is_refused(self, orthomaps, monkeypatch, alliance_dir, tmp_path):
        with pytest.raises(SystemExit):
            run_main(orthomaps, monkeypatch, alliance_dir, tmp_path, {10090: 1, 9606: 2}, ["--release", "9.0.0"])
        assert list(tmp_path.glob("orthomap.*")) == []


# ---------------------------------------------------------------- Ensembl Compara (#516)

COMPARA_HEADER_COLUMNS = [
    "gene_stable_id", "protein_stable_id", "species", "identity", "homology_type",
    "homology_gene_stable_id", "homology_protein_stable_id", "homology_species", "homology_identity",
    "dn", "ds", "goc_score", "wga_coverage", "is_high_confidence", "homology_id",
]

# Release 94 files have no is_high_confidence or homology_id column
COMPARA_94_HEADER_COLUMNS = COMPARA_HEADER_COLUMNS[:-2]

COMPARA_SPECIES = {"mus_musculus": 1, "homo_sapiens": 2, "gallus_gallus": 5}


def compara_row(gene1, species1, homology_type, gene2, species2, high_confidence="1", columns=COMPARA_HEADER_COLUMNS):
    row = [gene1, "P" + gene1, species1, "50.0", homology_type, gene2, "P" + gene2, species2, "50.0",
           "NULL", "NULL", "NULL", "NULL", high_confidence, "1"]
    return row[:len(columns)]


def write_compara_tsv(path, rows, columns=COMPARA_HEADER_COLUMNS):
    lines = ["\t".join(columns)] + ["\t".join(row) for row in rows]
    with gzip.open(path, "wt") as fh:
        fh.write("\n".join(lines) + "\n")


# Chicken-mouse orthologs are split between the two species' files, in either column order
CHICKEN_116_ROWS = [
    compara_row("ENSGALG00010000001", "gallus_gallus", "ortholog_one2one", "ENSMUSG00000000001", "mus_musculus"),
    compara_row("ENSGALG00010000002", "gallus_gallus", "ortholog_one2many", "ENSMUSG00000000002", "mus_musculus", "0"),
    compara_row("ENSGALG00010000002", "gallus_gallus", "ortholog_one2many", "ENSMUSG00000000003", "mus_musculus", "1"),
    compara_row("ENSGALG00010000002", "gallus_gallus", "other_paralog", "ENSGALG00010000001", "gallus_gallus", "NULL"),
    compara_row("ENSGALG00010000001", "gallus_gallus", "ortholog_one2one", "ENSCCRG00000000001", "cyprinus_carpio_carpio"),
    # the mouse gene is not in gEAR's gene table
    compara_row("ENSGALG00010000004", "gallus_gallus", "ortholog_one2one", "ENSMUSG00000000009", "mus_musculus"),
]
MOUSE_116_ROWS = [
    compara_row("ENSMUSG00000000004", "mus_musculus", "ortholog_one2one", "ENSGALG00010000003", "gallus_gallus", "0"),
    # mouse-human: Alliance builds that map, so Compara leaves it alone
    compara_row("ENSMUSG00000000001", "mus_musculus", "ortholog_one2one", "ENSG00000000001", "homo_sapiens"),
]
HUMAN_116_ROWS = [
    compara_row("ENSG00000000001", "homo_sapiens", "ortholog_one2one", "ENSGALG00010000001", "gallus_gallus"),
]

GEAR_GENES = {
    1: {"ENSMUSG00000000001": "Atoh1", "ENSMUSG00000000002": "Pou4f3", "ENSMUSG00000000003": "Pou4f3b",
        "ENSMUSG00000000004": "Myo7a", "ENSMUSG00000073043": "Atoh1", "ENSMUSG00000099999": "Gnai3"},
    2: {"ENSG00000000001": "ATOH1", "ENSG00000172238": "ATOH1"},
    5: {"ENSGALG00010000001": "ATOH1", "ENSGALG00010000002": "POU4F3", "ENSGALG00010000003": "MYO7A",
        "ENSGALG00010000004": "OTOF", "ENSGALG00000000001": "ATOH1"},
}


def write_compara_files(directory, orthomaps, release=116, rows_by_species=None, columns=COMPARA_HEADER_COLUMNS):
    rows_by_species = rows_by_species or {"gallus_gallus": CHICKEN_116_ROWS, "mus_musculus": MOUSE_116_ROWS,
                                          "homo_sapiens": HUMAN_116_ROWS}
    for species in COMPARA_SPECIES:
        path = directory / orthomaps.COMPARA_FILE_NAME.format(species=species, release=release)
        write_compara_tsv(path, rows_by_species.get(species, []), columns)


@pytest.fixture
def compara_setup(orthomaps, monkeypatch, alliance_dir):
    """Alliance and Compara files in one input directory, with chicken as the only Compara-only organism."""
    monkeypatch.setattr(orthomaps, "COMPARA_SPECIES_TO_ORGANISM_ID", COMPARA_SPECIES)
    monkeypatch.setattr(orthomaps, "COMPARA_ONLY_ORGANISM_IDS", {5})
    monkeypatch.setattr(orthomaps, "load_gear_gene_symbols", lambda organism_ids: GEAR_GENES)
    write_compara_files(alliance_dir, orthomaps)
    return alliance_dir


def read_orthomap(output_dir, organism_id1, organism_id2):
    return pd.read_hdf(output_dir / f"orthomap.{organism_id1}.ensembl__{organism_id2}.ensembl.hdf5", key="orthomap")


class TestComparaSupportScore:
    @pytest.mark.parametrize("homology_type, high_confidence, expected", [
        ("ortholog_one2one", True, 4),
        ("ortholog_one2one", False, 3),
        ("ortholog_one2many", True, 2),
        ("ortholog_one2many", False, 1),
        ("ortholog_many2many", True, 1),
    ])
    def test_scores(self, orthomaps, homology_type, high_confidence, expected):
        score = orthomaps.compara_support_score(pd.Series([homology_type]), pd.Series([high_confidence]))
        assert score.tolist() == [expected]


class TestLoadComparaOrthologs:
    def test_keeps_orthologs_in_both_directions(self, orthomaps, monkeypatch, tmp_path):
        monkeypatch.setattr(orthomaps, "COMPARA_SPECIES_TO_ORGANISM_ID", COMPARA_SPECIES)
        monkeypatch.setattr(orthomaps, "COMPARA_ONLY_ORGANISM_IDS", {5})
        write_compara_files(tmp_path, orthomaps)

        orthologs = orthomaps.load_compara_orthologs(sorted(tmp_path.glob("*.tsv.gz")))
        pairs = {(row.org1, row.id1, row.org2, row.id2) for row in orthologs.itertuples()}

        # The mouse file lists Myo7a mouse-first; both directions are kept
        assert (1, "ENSMUSG00000000004", 5, "ENSGALG00010000003") in pairs
        assert (5, "ENSGALG00010000003", 1, "ENSMUSG00000000004") in pairs
        # Paralogs, species gEAR doesn't have, and pairs without chicken are dropped
        assert not any(org1 == org2 for org1, _, org2, _ in pairs)
        assert not any("ENSCCRG" in id2 for _, _, _, id2 in pairs)
        assert (1, "ENSMUSG00000000001", 2, "ENSG00000000001") not in pairs

    def test_older_release_without_high_confidence_column(self, orthomaps, monkeypatch, tmp_path):
        monkeypatch.setattr(orthomaps, "COMPARA_SPECIES_TO_ORGANISM_ID", COMPARA_SPECIES)
        monkeypatch.setattr(orthomaps, "COMPARA_ONLY_ORGANISM_IDS", {5})
        path = tmp_path / "gallus_gallus.Compara.94.protein_default.homologies.tsv.gz"
        write_compara_tsv(path, [compara_row("ENSGALG00000000001", "gallus_gallus", "ortholog_one2one",
                                             "ENSMUSG00000000001", "mus_musculus", columns=COMPARA_94_HEADER_COLUMNS)],
                          COMPARA_94_HEADER_COLUMNS)

        orthologs = orthomaps.load_compara_orthologs([path])

        # A one-to-one ortholog with no confidence flag counts as not high-confidence
        assert set(orthologs["score"]) == {3}

    def test_same_ortholog_in_two_releases_keeps_best_score(self, orthomaps, monkeypatch, tmp_path):
        monkeypatch.setattr(orthomaps, "COMPARA_SPECIES_TO_ORGANISM_ID", COMPARA_SPECIES)
        monkeypatch.setattr(orthomaps, "COMPARA_ONLY_ORGANISM_IDS", {5})
        older = tmp_path / "older.tsv.gz"
        newer = tmp_path / "newer.tsv.gz"
        write_compara_tsv(older, [compara_row("ENSGALG00010000001", "gallus_gallus", "ortholog_one2one",
                                              "ENSMUSG00000000001", "mus_musculus", "0")])
        write_compara_tsv(newer, [compara_row("ENSGALG00010000001", "gallus_gallus", "ortholog_one2one",
                                              "ENSMUSG00000000001", "mus_musculus", "1")])

        orthologs = orthomaps.load_compara_orthologs([older, newer])

        assert len(orthologs) == 2   # one row per direction
        assert set(orthologs["score"]) == {4}


class TestComparaMaps:
    def test_gear_db_builds_compara_maps_for_chicken(self, orthomaps, monkeypatch, compara_setup, tmp_path):
        output_dir = tmp_path / "output"
        output_dir.mkdir()
        run_main(orthomaps, monkeypatch, compara_setup, output_dir, {10090: 1, 9606: 2}, ["--gear_db"])

        assert sorted(p.name for p in output_dir.iterdir()) == [
            "orthomap.1.ensembl__2.ensembl.hdf5",
            "orthomap.1.ensembl__5.ensembl.hdf5",
            "orthomap.2.ensembl__1.ensembl.hdf5",
            "orthomap.2.ensembl__5.ensembl.hdf5",
            "orthomap.5.ensembl__1.ensembl.hdf5",
            "orthomap.5.ensembl__2.ensembl.hdf5",
        ]

        chicken_to_mouse = read_orthomap(output_dir, 5, 1)
        assert list(chicken_to_mouse.columns) == ["id1", "gs1", "id2", "gs2", "algorithms_match_count"]
        # Symbols come from gEAR's gene table, a gene's orthologs are best first, and OTOF
        # (whose mouse ortholog gEAR doesn't have) is dropped
        assert chicken_to_mouse.to_numpy().tolist() == [
            ["ENSGALG00010000001", "ATOH1", "ENSMUSG00000000001", "Atoh1", 4],
            ["ENSGALG00010000002", "POU4F3", "ENSMUSG00000000003", "Pou4f3b", 2],
            ["ENSGALG00010000002", "POU4F3", "ENSMUSG00000000002", "Pou4f3", 1],
            ["ENSGALG00010000003", "MYO7A", "ENSMUSG00000000004", "Myo7a", 3],
        ]

        mouse_to_chicken = read_orthomap(output_dir, 1, 5)
        assert set(mouse_to_chicken["id1"]) == {"ENSMUSG00000000001", "ENSMUSG00000000002",
                                                "ENSMUSG00000000003", "ENSMUSG00000000004"}

        # The mouse-human map still comes from the Alliance only
        mouse_to_human = read_orthomap(output_dir, 1, 2)
        assert "ENSG00000000001" not in set(mouse_to_human["id2"])

    def test_known_gene_without_symbol_is_kept(self, orthomaps, monkeypatch, compara_setup, tmp_path, capsys):
        """Regression for #516: an ortholog of a gene gEAR has but that has no symbol (an unnamed Ensembl gene) is kept with an empty symbol, so ID-based projection can still use it."""
        unnamed_chicken = "ENSGALG00010000005"
        monkeypatch.setattr(orthomaps, "load_gear_gene_symbols",
                            lambda organism_ids: {**GEAR_GENES, 5: {**GEAR_GENES[5], unnamed_chicken: None}})
        write_compara_files(compara_setup, orthomaps, rows_by_species={
            "gallus_gallus": CHICKEN_116_ROWS + [compara_row(unnamed_chicken, "gallus_gallus", "ortholog_one2one",
                                                             "ENSMUSG00000099999", "mus_musculus")],
            "mus_musculus": MOUSE_116_ROWS, "homo_sapiens": HUMAN_116_ROWS})
        output_dir = tmp_path / "output"
        output_dir.mkdir()
        run_main(orthomaps, monkeypatch, compara_setup, output_dir, {10090: 1, 9606: 2}, ["--gear_db"])

        chicken_to_mouse = read_orthomap(output_dir, 5, 1)
        unnamed = chicken_to_mouse[chicken_to_mouse["id1"] == unnamed_chicken]
        assert unnamed[["id2", "gs2", "algorithms_match_count"]].to_numpy().tolist() == [["ENSMUSG00000099999", "Gnai3", 4]]
        assert unnamed["gs1"].isna().all()   # empty, never the Ensembl ID in its place

        mouse_to_chicken = read_orthomap(output_dir, 1, 5)
        assert mouse_to_chicken.loc[mouse_to_chicken["id2"] == unnamed_chicken, "gs2"].isna().all()

        # OTOF's mouse ortholog is not in gEAR's gene table, so that row is still dropped, and the log tells the two apart
        assert "ENSGALG00010000004" not in set(chicken_to_mouse["id1"])
        log = capsys.readouterr().err
        assert "1 of 6 orthologs dropped: an ID isn't in gEAR's gene table; 1 kept without a gene symbol" in log

    def test_without_gear_db_compara_is_skipped(self, orthomaps, monkeypatch, compara_setup, tmp_path, capsys):
        output_dir = tmp_path / "output"
        output_dir.mkdir()
        run_main(orthomaps, monkeypatch, compara_setup, output_dir, {10090: 1, 9606: 2})

        assert sorted(p.name for p in output_dir.iterdir()) == [
            "orthomap.1.ensembl__2.ensembl.hdf5",
            "orthomap.2.ensembl__1.ensembl.hdf5",
        ]
        assert "Skipping the Compara maps" in capsys.readouterr().err

    def test_organism_without_genes_in_gear_is_skipped(self, orthomaps, monkeypatch, compara_setup, tmp_path):
        monkeypatch.setattr(orthomaps, "load_gear_gene_symbols", lambda organism_ids: {**GEAR_GENES, 2: {}})
        output_dir = tmp_path / "output"
        output_dir.mkdir()
        run_main(orthomaps, monkeypatch, compara_setup, output_dir, {10090: 1, 9606: 2}, ["--gear_db"])

        compara_maps = sorted(p.name for p in output_dir.iterdir() if "5.ensembl" in p.name)
        assert compara_maps == ["orthomap.1.ensembl__5.ensembl.hdf5", "orthomap.5.ensembl__1.ensembl.hdf5"]

    def test_some_compara_files_missing_stops(self, orthomaps, monkeypatch, compara_setup, tmp_path):
        (compara_setup / orthomaps.COMPARA_FILE_NAME.format(species="homo_sapiens", release=116)).unlink()
        output_dir = tmp_path / "output"
        output_dir.mkdir()

        with pytest.raises(SystemExit, match="missing Compara homology files"):
            run_main(orthomaps, monkeypatch, compara_setup, output_dir, {10090: 1, 9606: 2}, ["--gear_db"])

        assert not any("5.ensembl" in p.name for p in output_dir.iterdir())

    def test_older_release_adds_its_ids(self, orthomaps, monkeypatch, compara_setup, tmp_path):
        write_compara_files(compara_setup, orthomaps, release=104, rows_by_species={"gallus_gallus": [
            compara_row("ENSGALG00000000001", "gallus_gallus", "ortholog_one2one", "ENSMUSG00000000001", "mus_musculus"),
        ]})
        output_dir = tmp_path / "output"
        output_dir.mkdir()
        run_main(orthomaps, monkeypatch, compara_setup, output_dir, {10090: 1, 9606: 2},
                 ["--gear_db", "--compara_release", "116", "104"])

        chicken_to_mouse = read_orthomap(output_dir, 5, 1)
        atoh1 = chicken_to_mouse[chicken_to_mouse["gs1"] == "ATOH1"]
        assert sorted(atoh1["id1"]) == ["ENSGALG00000000001", "ENSGALG00010000001"]


class TestComparaDownloads:
    def test_downloads_every_species_file(self, orthomaps, monkeypatch, fake_alliance, tmp_path):
        monkeypatch.setattr(orthomaps, "COMPARA_SPECIES_TO_ORGANISM_ID", COMPARA_SPECIES)
        monkeypatch.setattr(orthomaps, "COMPARA_ONLY_ORGANISM_IDS", {5})
        monkeypatch.setattr(orthomaps, "load_gear_gene_symbols", lambda organism_ids: GEAR_GENES)

        source = tmp_path / "compara_source"
        source.mkdir()
        write_compara_files(source, orthomaps)
        compara_urls = {}
        for species in COMPARA_SPECIES:
            url = orthomaps.COMPARA_URL.format(species=species, release=116)
            compara_urls[url] = (source / orthomaps.COMPARA_FILE_NAME.format(species=species, release=116)).read_bytes()

        alliance_urlopen = orthomaps.urllib.request.urlopen

        def fake_urlopen(request, timeout=None):
            if request.full_url in compara_urls:
                fake_alliance.append(request.full_url)
                return io.BytesIO(compara_urls[request.full_url])
            return alliance_urlopen(request, timeout)

        monkeypatch.setattr(orthomaps.urllib.request, "urlopen", fake_urlopen)
        download_dir = tmp_path / "downloads"
        output_dir = tmp_path / "output"
        output_dir.mkdir()
        run_main(orthomaps, monkeypatch, None, output_dir, {10090: 1, 9606: 2},
                 ["--release", "9.0.0", "--download_dir", str(download_dir), "--gear_db"])

        assert set(compara_urls) <= set(fake_alliance)
        assert "https://ftp.ensembl.org/pub/release-116/tsv/ensembl-compara/homologies/gallus_gallus/" \
               "Compara.116.protein_default.homologies.tsv.gz" in fake_alliance
        assert (download_dir / "gallus_gallus.Compara.116.protein_default.homologies.tsv.gz").is_file()
        assert (output_dir / "orthomap.5.ensembl__1.ensembl.hdf5").is_file()
