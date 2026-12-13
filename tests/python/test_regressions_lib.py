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


class TestTrackHubBigBedGosUrl:
    """The upload pipeline writes a bigBed track's converted BED file to the hub as a URL, not a local path."""

    HUB_URL = "https://gear.example.org/tracks/DS1"

    @pytest.fixture
    def trackhub(self, monkeypatch):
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
