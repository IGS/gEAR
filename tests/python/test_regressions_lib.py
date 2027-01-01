"""Regression tests for closed GitHub issues in gear.analysis, gear.anndata_processor, gear.userhistory
and gear.search."""

import json
import types
from pathlib import Path

import gear.anndata_processor as ap
import pandas as pd
import pytest
from gear import analysis

# ---------------------------------------------------------------- #1339 stored analysis JSON


@pytest.fixture
def pipeline_json(tmp_path, monkeypatch):
    """Write a <dataset_id>.pipeline.json and point Analysis.settings_path at it."""
    path = tmp_path / "DS1.pipeline.json"
    monkeypatch.setattr(analysis.Analysis, "settings_path", property(lambda self: path))

    def _write(data: dict) -> dict:
        path.write_text(json.dumps(data))
        return json.loads(repr(analysis.Analysis(dataset_id="DS1")))

    return _write


def test_analysis_json_group_labels_dict_becomes_list(pipeline_json):
    """Regression for #1339: group_labels stored as a dict comes back as a list of its values."""
    data = pipeline_json({"group_labels": {"0": "hair cells", "1": "support cells"}})
    assert data["group_labels"] == ["hair cells", "support cells"]
    assert data["success"] == 1


def test_analysis_json_group_labels_list_is_unchanged(pipeline_json):
    """Regression for #1339: group_labels already stored as a list is returned as is (it used to raise, breaking "retrieve stored analysis")."""
    data = pipeline_json({"group_labels": ["hair cells", "support cells"], "user_session_id": "abc"})
    assert data["group_labels"] == ["hair cells", "support cells"]
    # The saving user's session ID is never sent back (it would let anyone viewing a public analysis log in as them)
    assert "analysis_session_id" not in data and "user_session_id" not in data
    assert "abc" not in json.dumps(data)


def test_analysis_json_without_group_labels(pipeline_json):
    """Regression for #1339: a stored analysis without group_labels loads."""
    assert pipeline_json({"tsne": {"tsne_calculated": True}}) == {"tsne": {"tsne_calculated": True}, "success": 1}


# ---------------------------------------------------------------- #1090 invisible characters in expression values


def test_clean_chunk_strips_whitespace_and_zero_fills_unparseable_values():
    """Regression for #1090: clean_chunk strips surrounding whitespace (including non-breaking spaces) before
    converting to numbers; values that still don't parse, such as one with an escape sequence inside, become 0."""
    chunk = pd.DataFrame(
        {"c1": [" 4.662665156", "1 "], "c2": ["5.903697\x1b[O318", "\t2.5 "], "c3": [6.455984369, "abc"]},
        index=pd.Index(["ENSG00000068781", "ENSG2"], name="gene"),
    )
    cleaned = ap.clean_chunk(chunk)
    assert cleaned.to_dict("index") == {
        "ENSG00000068781": {"c1": 4.662665156, "c2": 0.0, "c3": 6.455984369},
        "ENSG2": {"c1": 1.0, "c2": 2.5, "c3": 0.0},
    }
    assert all(dtype.kind == "f" for dtype in cleaned.dtypes)


def test_expression_matrix_with_invisible_characters_is_read_with_cleanup(tmp_path, monkeypatch):
    """Regression for #1090: an expression matrix whose values contain invisible characters still loads
    (the reader retries with clean_chunk) instead of failing the upload."""
    monkeypatch.setattr(ap, "UPLOADS_BASE_DIR", tmp_path)
    staging = tmp_path / "sess" / "SHARE"
    staging.mkdir(parents=True)
    matrix = staging / "expression.tab"
    matrix.write_text(
        "gene\tcellA\tcellB\tcellC\n"
        "ENSG00000068781\t4.662665156\t5.903697\x1b[O318\t6.455984369\n"
        "ENSG2\t 1.5 \t2\t0\n"
    )
    processor = ap.AnndataProcessor("job-1", "SHARE", staging, staging / "status.json", "DS")
    x = processor._read_expression_matrix_chunks(matrix, chunk_size=1, total_rows=2).toarray()
    assert x.tolist() == [[4.662665156, 0.0, 6.455984369], [1.5, 2.0, 0.0]]


# ---------------------------------------------------------------- UserHistory.get_latest_entries

class _Cursor:
    def __init__(self):
        self.calls = []

    def execute(self, qry, args):
        self.calls.append((" ".join(qry.split()), list(args)))

    def __iter__(self):
        return iter([("2026-10-01", "gene_search", "Sox2", "/p?g=Sox2")])


@pytest.fixture
def history_config(monkeypatch):
    """UserHistory.__init__ reads the [history] section of gear.ini, which doesn't exist in CI."""
    import configparser

    from gear import userhistory

    config = configparser.ConfigParser()
    config.read_dict({"history": {"enable_user_history": "1", "history_count": "10"}})
    monkeypatch.setattr(userhistory.ServerConfig, "parse", lambda self: config)


@pytest.mark.parametrize("category, expected_where, expected_args", [
    (None, "WHERE user_id = %s ORDER BY", [7, 5]),
    ("gene_search", "WHERE user_id = %s AND entry_category = %s ORDER BY", [7, "gene_search", 5]),
])
def test_latest_entries_query(history_config, category, expected_where, expected_args):
    """The category filter goes before ORDER BY (it was appended after it, which is invalid SQL),
    filters on the requested category, and LIMIT is a query parameter."""
    from gear.userhistory import UserHistory

    cursor = _Cursor()
    history = UserHistory.__new__(UserHistory)
    history.user_id = 7
    history.entry_category = None
    history.connection = types.SimpleNamespace(get_cursor=lambda: cursor)

    entries = history.get_latest_entries(entry_category=category)

    ((qry, args),) = cursor.calls
    assert expected_where in qry and qry.endswith("ORDER BY entry_date DESC LIMIT %s")
    assert args == expected_args
    assert [e.label for e in entries] == ["Sox2"]


def test_history_is_off_without_a_history_section(monkeypatch):
    """A gear.ini with no [history] section turns history off instead of raising NoSectionError
    wherever a page records history."""
    import configparser

    from gear import userhistory

    monkeypatch.setattr(userhistory.ServerConfig, "parse", lambda self: configparser.ConfigParser())
    cursor = _Cursor()
    history = userhistory.UserHistory(connection=types.SimpleNamespace(get_cursor=lambda: cursor))

    assert history.user_history_enabled is False
    assert history.history_count == 10
    assert history.add_record(user_id=7, entry_category="gene_search", label="Sox2", gene_symbol="Sox2") is False
    assert cursor.calls == []


class TestStudySearchReadsRealStudyPages:
    """The unified search's study pages, read from the real www/landing folders (not a test tree)."""

    LANDING_DIR = Path(__file__).resolve().parents[2] / "www" / "landing"

    def study_folders(self):
        folders = sorted(path.parent for path in self.LANDING_DIR.glob("*/study.json"))
        assert folders, f"no study pages found under {self.LANDING_DIR}"
        return folders

    def test_every_study_page_is_searchable_on_its_portals(self):
        """Regression for #1383: the search read landing.json, but study pages describe themselves in
        study.json, so no study page was ever found."""
        from gear.search import Criteria
        from gear.search.study_pages import StudyPageSearcher

        for folder in self.study_folders():
            portals = json.loads((folder / "study.json").read_text(encoding="utf-8"))["portals"]
            for portal in portals:
                domain_label = "gear" if portal == "*" else portal
                found = [hit.key for hit in StudyPageSearcher(domain_label).find(Criteria(), None, None)]
                assert folder.name in found, f"{folder.name} is not searchable on the {domain_label} portal"

    @pytest.mark.parametrize("words", ["hiedra", "atlas"])
    def test_hiedra_is_found_on_umgear(self, words):
        """Regression for #1383: searching umgear.org for "hiedra" or "atlas" found no studies."""
        from gear.search import Criteria
        from gear.search.study_pages import StudyPageSearcher

        hits = StudyPageSearcher("gear").find(Criteria(q=words), None, None)
        assert "hiedra" in [hit.key for hit in hits]


class TestSeuratGenesKeepTheirExpression:
    """
    RDS uploads map gene symbols to Ensembl IDs through MyGene. The new var must stay in the
    matrix's column order, or genes after an unmapped one are given another gene's values.
    """

    @pytest.fixture
    def seurat_uploader(self, monkeypatch):
        """gear.seuratuploader imported with rpy2 (not installed for the tests) stubbed, and MyGene faked."""
        import sys
        from unittest import mock

        for name in ("rpy2", "rpy2.rinterface_lib", "rpy2.rinterface_lib.callbacks",
                     "rpy2.robjects", "rpy2.robjects.packages"):
            monkeypatch.setitem(sys.modules, name, mock.MagicMock())
        monkeypatch.delitem(sys.modules, "gear.seuratuploader", raising=False)
        import gear.seuratuploader as seurat_uploader

        # MyGene resolves A and B, not X; like MyGene, unresolved symbols are left out
        known = {"A": "ENSMUSG00000000001", "B": "ENSMUSG00000000002"}
        monkeypatch.setattr(seurat_uploader, "map_gene_symbols_via_mygene",
                            lambda genes, taxid, verbose=False: {g: known[g] for g in genes if g in known})
        return seurat_uploader

    def test_unmapped_gene_in_the_middle_keeps_gene_order(self, seurat_uploader):
        """Regression for #1421: after Ensembl mapping, each gene symbol still labels its own expression column, even when an unmapped gene comes before mapped ones."""
        import anndata
        import numpy as np

        values = {"A": 1.0, "X": 100.0, "B": 2.0}
        adata = anndata.AnnData(X=np.array([list(values.values())], dtype=np.float32),
                                var=pd.DataFrame(index=list(values)))

        result = seurat_uploader.genes_to_ensembl(adata, "10090")

        assert result.var["gene_symbol"].tolist() == ["A", "X", "B"]
        assert dict(zip(result.var["gene_symbol"], result.X[0])) == values
        assert dict(zip(result.var["gene_symbol"], result.var.index))["B"] == "ENSMUSG00000000002"
# ---------------------------------------------------------------- #1385 dataset.math_default no longer read


def test_dataset_collection_maps_each_column_without_math_default(monkeypatch, tmp_path):
    """
    Regression for #1385: DatasetCollection.get_by_dataset_ids no longer selects dataset.math_default, so the
    columns after it moved up one place. Each column must still land on the right Dataset attribute.
    """
    import datetime

    import geardb

    row = ("DS1", "Utricle", "mouse", "12345", "GSE1", 1, 0, "A description", "single-cell-rnaseq", 7, "Sally",
           "img.png", "S1", 0, datetime.datetime(2026, 1, 2), "completed", "Hair cells,Utricle", "Ensembl", "104", 3)

    class Cursor:
        def execute(self, query, params):
            self.query = query

        def fetchall(self):
            return [row]

        def close(self):
            pass

    class Connection:
        def get_cursor(self, use_dict=False):
            return Cursor()

        def close(self):
            pass

    monkeypatch.setattr(geardb, "Connection", Connection)
    (dataset,) = geardb.DatasetCollection().get_by_dataset_ids(["DS1"])

    assert (dataset.id, dataset.title, dataset.organism, dataset.pubmed_id, dataset.geo_id) == \
        ("DS1", "Utricle", "mouse", "12345", "GSE1")
    assert (dataset.is_public, dataset.is_downloadable, dataset.ldesc, dataset.dtype) == \
        (1, 0, "A description", "single-cell-rnaseq")
    assert (dataset.owner_id, dataset.user_name, dataset.schematic_image, dataset.share_id) == \
        (7, "Sally", "img.png", "S1")
    assert (dataset.date_added, dataset.load_status, dataset.tags) == \
        ("2026-01-02T00:00:00", "completed", ["Hair cells", "Utricle"])
    assert (dataset.annotation_source, dataset.annotation_release, dataset.organism_id) == ("Ensembl", "104", 3)
    assert not hasattr(dataset, "math_default") and not hasattr(dataset, "math_format")


@pytest.fixture
def trackhub(monkeypatch):
    """The real gear.trackhub, even if another test left the stub from fakes/api_trackhub.py in sys.modules."""
    import importlib
    import sys

    pytest.importorskip("pyBigWig")
    pytest.importorskip("Bio")
    real_path = Path(__file__).resolve().parents[2] / "lib" / "gear" / "trackhub.py"
    module = sys.modules.get("gear.trackhub")
    if module is None or Path(getattr(module, "__file__", "")).resolve() != real_path:
        monkeypatch.delitem(sys.modules, "gear.trackhub", raising=False)
        module = importlib.import_module("gear.trackhub")
    return module


class TestTrackHubBigBedGosUrl:
    """The upload pipeline writes a bigBed track's converted BED file to the hub as a URL, not a local path."""

    HUB_URL = "https://gear.example.org/tracks/DS1"

    def test_bigbed_gos_url_is_served_from_the_hub_folder(self, trackhub, tmp_path, monkeypatch):
        """An uploaded bigBed track's gos_url is the hub folder URL plus the BED file name."""
        staging = tmp_path / "staging"
        staging.mkdir()
        (staging / "peaks.bb").write_bytes(b"")

        # Stand-in for the real conversion, which returns the local path of the bgzipped BED file
        monkeypatch.setattr(trackhub, "bigbed_to_bed", lambda bigbed_path, outdir: (outdir / "peaks.bed.gz").as_posix())

        hub_json = {"hub": "myhub", "shortLabel": "My hub", "longLabel": "My hub", "email": "a@b.org"}
        track = {
            "track": "peaks", "type": "bigBed", "shortLabel": "Peaks", "longLabel": "Peaks",
            "visibility": "dense", "bigDataUrl": "", "uploadedFileName": "peaks.bb",
        }
        processor = trackhub.TrackHubProcessor(
            job_id="J1", share_uid="S1", staging_area=staging, status_file=staging / "status.json", hub_url=self.HUB_URL,
        )
        result = processor.process(hub_json, "mm10", [track])
        assert result["success"], result["message"]

        hub_lines = (staging / "hub.txt").read_text().splitlines()
        assert f"bigDataUrl {self.HUB_URL}/peaks.bb" in hub_lines
        assert f"gos_url {self.HUB_URL}/peaks.bed.gz" in hub_lines


# ---------------------------------------------------------------- #1428 track files checked and prepared at upload

UPLOAD_HUB_URL = "https://gear.example.org/tracks/DS1"
UPLOAD_HUB_JSON = {"hub": "myhub", "shortLabel": "My hub", "longLabel": "My hub", "email": "a@b.org"}


def _upload(trackhub, staging, tracks):
    """Runs the upload pipeline on the given track stanzas and returns (result, lines of the written hub.txt)."""
    processor = trackhub.TrackHubProcessor(
        job_id="J1", share_uid="S1", staging_area=staging, status_file=staging / "status.json", hub_url=UPLOAD_HUB_URL,
    )
    result = processor.process(dict(UPLOAD_HUB_JSON), "mm10", tracks)
    hub_txt = staging / "hub.txt"
    return result, hub_txt.read_text().splitlines() if hub_txt.is_file() else []


# A small VCF, sorted by position, as an uploader would send it
VCF_TEXT = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr7,length=145441459>\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    "chr7\t100100\t.\tA\tG\t50\tPASS\t.\n"
    "chr7\t100200\t.\tC\tT\t50\tPASS\t.\n"
)


def _is_bgzf(path):
    """True if the file starts with a BGZF block header (gzip with the "BC" extra field), which tabix needs."""
    head = path.read_bytes()[:16]
    return head[:4] == b"\x1f\x8b\x08\x04" and head[12:14] == b"BC"


class TestTrackHubVcfIndex:
    """An uploaded VCF track gets a tabix index next to it, as Gosling needs, like a converted bigBed."""

    TRACK = {"track": "variants", "type": "vcfTabix", "shortLabel": "Variants", "longLabel": "Variants",
             "visibility": "dense", "bigDataUrl": "", "uploadedFileName": "variants.vcf.gz"}

    @pytest.fixture
    def staging(self, tmp_path):
        """A staging folder holding an uploaded VCF that is gzipped but not BGZF-compressed."""
        import gzip

        staging = tmp_path / "staging"
        staging.mkdir()
        (staging / "variants.vcf.gz").write_bytes(gzip.compress(VCF_TEXT.encode()))
        return staging

    def test_uploaded_vcf_is_bgzipped_and_indexed(self, trackhub, staging, monkeypatch):
        """The VCF is rewritten as BGZF, indexed with tabix's VCF preset, and gos_url points to it in the hub folder."""
        commands = []

        def fake_run(cmd, **kwargs):
            commands.append(cmd)
            Path(cmd[-1] + ".tbi").write_bytes(b"index")
        monkeypatch.setattr(trackhub.subprocess, "run", fake_run)

        result, hub_lines = _upload(trackhub, staging, [dict(self.TRACK)])
        assert result["success"], result["message"]

        tabix_commands = [cmd for cmd in commands if cmd[0] == "tabix"]
        assert len(tabix_commands) == 1, commands
        command = tabix_commands[0]
        assert command[command.index("-p") + 1] == "vcf"
        assert "-s" not in tabix_commands[0]  # BED's column options would break a VCF index
        assert _is_bgzf(staging / "variants.vcf.gz")
        assert (staging / "variants.vcf.gz.tbi").is_file()
        assert f"gos_url {UPLOAD_HUB_URL}/variants.vcf.gz" in hub_lines

    def test_vcf_that_cannot_be_indexed_is_reported_to_the_uploader(self, trackhub, staging, monkeypatch):
        """If tabix fails (e.g. the VCF isn't sorted), the upload fails with a message naming the track."""
        import subprocess

        def failing_run(cmd, **kwargs):
            raise subprocess.CalledProcessError(1, cmd)
        monkeypatch.setattr(trackhub.subprocess, "run", failing_run)

        result, _ = _upload(trackhub, staging, [dict(self.TRACK)])
        assert not result["success"]
        assert "Variants" in result["message"]
        assert "sort" in result["message"].lower()

    def test_real_tabix_indexes_the_uploaded_vcf(self, trackhub, staging):
        """With the real tabix, the uploaded VCF ends up with a usable .tbi."""
        import shutil

        if shutil.which("tabix") is None:
            pytest.skip("tabix is not installed")
        result, _ = _upload(trackhub, staging, [dict(self.TRACK)])
        assert result["success"], result["message"]
        index = staging / "variants.vcf.gz.tbi"
        assert index.is_file() and index.stat().st_size > 0


class TestTrackHubDownloadedFileName:
    """A track downloaded from a URL is saved under the URL path's file name, without the query string."""

    def test_query_string_is_not_part_of_the_file_name(self, trackhub, tmp_path, monkeypatch):
        """'.../signal.bw?download=1' is saved as signal.bw, and bigDataUrl points to that file in the hub folder."""
        staging = tmp_path / "staging"
        staging.mkdir()
        saved = []

        class _Ok:
            def raise_for_status(self):
                pass
        monkeypatch.setattr(trackhub.requests, "head", lambda url, **kwargs: _Ok())

        def fake_download(url, destination):
            saved.append(destination.name)
            destination.write_bytes(b"bigwig")
        monkeypatch.setattr(trackhub, "download_large_file", fake_download)

        track = {"track": "signal", "type": "bigWig", "shortLabel": "Signal", "longLabel": "Signal",
                 "visibility": "dense", "bigDataUrl": "https://data.example.org/files/signal.bw?download=1"}
        result, hub_lines = _upload(trackhub, staging, [track])
        assert result["success"], result["message"]
        assert saved == ["signal.bw"]
        assert f"bigDataUrl {UPLOAD_HUB_URL}/signal.bw" in hub_lines


class TestTrackHubBigInteractNeedsTileset:
    """Gosling can't read a bigInteract file directly; the track needs gos_url pointing to a HiGlass beddb tileset."""

    HUB_JSON = {**UPLOAD_HUB_JSON, "useOneFile": "on", "genome": "mm10"}
    TRACK = {"track": "junctions", "type": "bigInteract", "shortLabel": "Junctions", "longLabel": "Junctions",
             "visibility": "dense", "bigDataUrl": "https://data.example.org/junctions.bb"}

    def test_biginteract_without_gos_url_is_refused(self, trackhub):
        """An uploaded bigInteract track with no gos_url is refused with a message naming the track."""
        with pytest.raises(trackhub.TrackHubProcessingError, match="gos_url") as error:
            trackhub.validate_hub_contents(dict(self.HUB_JSON), [dict(self.TRACK)])
        assert "junctions" in str(error.value)

    def test_biginteract_with_gos_url_is_accepted(self, trackhub):
        """A bigInteract track that already points gos_url at a tileset passes."""
        track = {**self.TRACK, "gos_url": "https://higlass.example.org/api/v1/tileset_info/?d=abc"}
        trackhub.validate_hub_contents(dict(self.HUB_JSON), [track])


class TestTrackHubFileExtensions:
    """bigWig and VCF tracks whose file Gosling can't read (by its ending) are refused at upload, not skipped later."""

    HUB_JSON = {**UPLOAD_HUB_JSON, "useOneFile": "on", "genome": "mm10"}

    def _track(self, **fields):
        return {"track": "signal", "type": "bigWig", "shortLabel": "Signal", "longLabel": "Signal",
                "visibility": "dense", **fields}

    @pytest.mark.parametrize("fields", [
        {"bigDataUrl": "https://data.example.org/signal.txt"},
        {"bigDataUrl": "https://data.example.org/signal"},
        {"bigDataUrl": "", "uploadedFileName": "signal.txt"},
    ])
    def test_bigwig_with_wrong_ending_is_refused(self, trackhub, fields):
        """A bigWig URL or uploaded file not ending in .bw or .bigwig is refused with a message naming the track."""
        with pytest.raises(trackhub.TrackHubProcessingError, match=r"\.bw") as error:
            trackhub.validate_hub_contents(dict(self.HUB_JSON), [self._track(**fields)])
        assert "signal" in str(error.value)

    @pytest.mark.parametrize("fields", [
        {"bigDataUrl": "https://data.example.org/signal.bw"},
        {"bigDataUrl": "https://data.example.org/signal.BigWig?download=1"},
        {"bigDataUrl": "", "uploadedFileName": "signal.bw"},
    ])
    def test_bigwig_with_right_ending_is_accepted(self, trackhub, fields):
        """Endings are matched case-insensitively, on the URL path (a query string doesn't matter)."""
        trackhub.validate_hub_contents(dict(self.HUB_JSON), [self._track(**fields)])

    def test_vcf_must_end_in_vcf_gz(self, trackhub):
        """A VCF track must be a .vcf.gz file."""
        track = self._track(type="vcfTabix", bigDataUrl="https://data.example.org/variants.vcf")
        with pytest.raises(trackhub.TrackHubProcessingError, match=r"\.vcf\.gz"):
            trackhub.validate_hub_contents(dict(self.HUB_JSON), [track])

    def test_converted_types_are_not_checked(self, trackhub):
        """bigBed and Hi-C files are converted at upload, so their original ending isn't checked."""
        tracks = [
            self._track(track="peaks", type="bigBed", bigDataUrl="https://data.example.org/peaks.bigbed"),
            self._track(track="contacts", type="hic", bigDataUrl="https://data.example.org/contacts.hic"),
        ]
        trackhub.validate_hub_contents(dict(self.HUB_JSON), tracks)


class TestMyGeneIdsMatchTheSpecies:
    """
    MyGene can list several species' Ensembl IDs under one gene, even when asked for one species,
    and the dataset's own species isn't always first. Responses below are trimmed from mygene.info.
    """

    @pytest.fixture
    def map_symbols(self, monkeypatch):
        """Return a function that maps symbols with MyGene's response replaced by the given hits."""
        import mygene
        from gear.utils.gene_mapping import map_gene_symbols_via_mygene

        def _map(hits: list[dict], taxid: int) -> dict:
            monkeypatch.setattr(mygene.MyGeneInfo, "querymany", lambda self, *args, **kwargs: hits)
            return map_gene_symbols_via_mygene([hit["query"] for hit in hits], taxid)

        return _map

    @pytest.mark.parametrize("taxid", [10090, "10090"])
    def test_mouse_genes_get_mouse_ids(self, map_symbols, taxid):
        """Regression: mouse genes were given ferret, flycatcher or mink IDs when MyGene listed those first."""
        hits = [
            {"query": "Xkr4", "taxid": 10090,
             "ensembl": [{"gene": "ENSFALG00000027258"}, {"gene": "ENSMUSG00000051951"}]},
            {"query": "Sox17", "taxid": 10090,
             "ensembl": [{"gene": "ENSMUSG00000025902"}, {"gene": "ENSMSIG00000023511"}]},
            {"query": "Actb", "taxid": 10090,
             "ensembl": [{"gene": "ENSNVIG00000005620"}, {"gene": "ENSMSIG00000029528"},
                         {"gene": "ENSMPUG00000016612"}, {"gene": "ENSMUSG00000029580"}]},
        ]
        assert map_symbols(hits, taxid) == {
            "Xkr4": "ENSMUSG00000051951",
            "Sox17": "ENSMUSG00000025902",
            "Actb": "ENSMUSG00000029580",
        }

    @pytest.mark.parametrize("ensembl", [
        {"gene": "ENSMPUG00000010497"},
        [{"gene": "ENSMPUG00000010497"}, {"gene": "ENSFALG00000027258"}],
    ])
    def test_gene_with_only_other_species_ids_is_unmapped(self, map_symbols, ensembl):
        """Regression: a gene MyGene has only other species' IDs for is left out, so callers treat it as unmapped."""
        assert map_symbols([{"query": "Rp1", "taxid": 10090, "ensembl": ensembl}], 10090) == {}

    def test_first_id_is_kept_when_all_are_the_right_species(self, map_symbols):
        """A gene with several IDs from its own species still gets the first one."""
        hits = [{"query": "actb1", "taxid": 7955,
                 "ensembl": [{"gene": "ENSDARG00000113649"}, {"gene": "ENSDARG00000037746"}]}]
        assert map_symbols(hits, 7955) == {"actb1": "ENSDARG00000113649"}

    def test_organism_without_a_known_prefix_gets_the_first_id(self, map_symbols):
        """An organism missing from ENSEMBL_GENE_PREFIXES can't be checked, so its genes are still mapped."""
        hits = [{"query": "Act5C", "taxid": 7227, "ensembl": {"gene": "FBgn0000042"}}]
        assert map_symbols(hits, 7227) == {"Act5C": "FBgn0000042"}
