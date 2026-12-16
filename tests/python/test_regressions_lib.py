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
