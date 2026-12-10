"""bin/create_annotation_orthology_maps.py: build orthomap HDF5 files from Alliance downloads (#516)."""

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

        def fake_load_gear_ensembl_ids(organism_ids):
            requested.extend(organism_ids)
            return {1: {"ENSMUSG00000000001"}, 2: set()}

        monkeypatch.setattr(orthomaps, "load_gear_ensembl_ids", fake_load_gear_ensembl_ids)
        output_dir = tmp_path / "output"
        output_dir.mkdir()
        run_main(orthomaps, monkeypatch, alliance_dir, output_dir, {10090: 1, 9606: 2}, ["--gear_db"])

        assert sorted(requested) == [1, 2]
        mouse_to_human = pd.read_hdf(output_dir / "orthomap.1.ensembl__2.ensembl.hdf5", key="orthomap")
        assert mouse_to_human.set_index("gs1").loc["Gnai3", "id1"] == "ENSMUSG00000000001"

    def test_gear_db_flag_keeps_every_id_gear_knows(self, orthomaps, monkeypatch, alliance_dir, tmp_path):
        """Regression for #1416: when gEAR's gene table holds more than one of a gene's Ensembl IDs, the map has a row for each, so datasets on any release can match."""
        monkeypatch.setattr(orthomaps, "load_gear_ensembl_ids",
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
