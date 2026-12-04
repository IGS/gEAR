"""get_dataset_comparison.cgi: error responses, obs filters and per-gene list alignment."""

import importlib.util
import json
import math
from pathlib import Path

import pytest

from helpers.cgi_harness import run_cgi

# Each test runs get_dataset_comparison.cgi, which imports scanpy in a subprocess
pytestmark = pytest.mark.slow

FAKES = Path(__file__).resolve().parent / "fakes"
DB = {"datasets": [{"id": "DS1", "share_id": "S1", "owner_id": 1, "dtype": "single-cell-rnaseq"}]}
FAKE_MODULES = {"gear.analysis": FAKES / "comparison_analysis.py"}

N_GENES = 12


def load_fake_analysis():
    """Import the fake gear.analysis module so a test can build the same AnnData the CGI sees."""
    spec = importlib.util.spec_from_file_location("comparison_analysis", FAKES / "comparison_analysis.py")
    fake = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fake)
    return fake


def db_with_log_transformation(log_transformation):
    """The DS1 database with dataset.log_transformation set to the given stored value."""
    return {"datasets": [{**DB["datasets"][0], "log_transformation": log_transformation}]}


def compare(db=DB, **overrides):
    """Run the CGI comparing cond A (x) against cond B (y) on DS1, with query overrides."""
    query = {
        "dataset_id": "DS1",
        "compare_key": "cond",
        "condition_x": json.dumps(["A"]),
        "condition_y": json.dumps(["B"]),
        "obs_filters": "",
    }
    query.update(overrides)
    query = {k: v for k, v in query.items() if v is not None}
    result = run_cgi("get_dataset_comparison.cgi", query=query, db=db, fake_modules=FAKE_MODULES)
    assert result.returncode == 0, result.stderr[-2000:]
    return result.json()


def test_unknown_dataset():
    body = compare(dataset_id="NOPE")
    assert body["success"] == 0
    assert body["error"] == body["message"] == "No dataset found with that ID"


def test_no_filters_and_no_transformation():
    body = compare()
    assert body["success"] == 1, body
    assert len(body["gene_ids"]) == N_GENES
    assert body["gene_ids"][0] == "Gene1" and body["symbols"][0] == "G1"
    # G1 is higher in condition A (x)
    assert body["x"][0] > body["y"][0]
    assert body["pvals_adj"] == []
    assert body["compare_key"] == "cond"
    assert body["condition_x"] == ["A"] and body["condition_y"] == ["B"]


@pytest.mark.parametrize("overrides, fragment", [
    ({"obs_filters": "{not json"}, "Invalid JSON"),
    ({"condition_x": "[A"}, "Invalid JSON"),
    ({"compare_key": "nope"}, "Comparison column 'nope' was not found"),
    ({"obs_filters": json.dumps({"tissue": ["x"]})}, "Filter column 'tissue'"),
    # The filter keeps only cond A cells, so condition Y (B) has no cells left
    ({"obs_filters": json.dumps({"cond": ["A"]})}, "No observations match"),
    ({"condition_x": json.dumps(["Z"])}, "No observations match"),
    ({"condition_y": None}, "Please select a condition"),
    ({"condition_y": json.dumps(["A"])}, "identical"),
])
def test_errors_are_single_json_documents(overrides, fragment):
    body = compare(**overrides)
    assert body["success"] == 0
    assert fragment in body["error"]
    assert body["message"] == body["error"]


def test_filter_keeping_both_conditions():
    body = compare(obs_filters=json.dumps({"cond": ["A", "B"]}))
    assert body["success"] == 1, body
    assert len(body["gene_ids"]) == N_GENES


PER_GENE_KEYS = ("gene_ids", "symbols", "fold_changes", "x", "y", "values")


def test_log2_drops_negative_gene_from_every_list():
    body = compare(log_transformation="2")
    assert body["success"] == 1, body
    lengths = {key: len(body[key]) for key in PER_GENE_KEYS}
    assert set(lengths.values()) == {N_GENES - 1}, lengths
    assert "Gene12" not in body["gene_ids"]
    assert "G12" not in body["symbols"]
    # Lists stay aligned: G1 is still first and is still higher in X after the log
    assert body["gene_ids"][0] == "Gene1" and body["symbols"][0] == "G1"
    assert body["x"][0] > body["y"][0]


@pytest.mark.parametrize("statistical_test, log_transformation", [
    ("t-test", None),
    ("wilcoxon", "2"),
])
def test_statistical_tests(statistical_test, log_transformation):
    body = compare(statistical_test=statistical_test, log_transformation=log_transformation)
    assert body["success"] == 1, body
    # G12 has no expressing cells, so filter_genes removes it before ranking
    assert "Gene12" not in body["gene_ids"]
    assert len(body["pvals_adj"]) == len(body["gene_ids"]) == N_GENES - 1
    for key in PER_GENE_KEYS:
        assert len(body[key]) == len(body["gene_ids"]), key
    assert all(0.0 <= p <= 1.0 for p in body["pvals_adj"])


def test_pvals_follow_their_genes():
    """rank_genes_groups orders genes by score; each p-value must stay with its own gene."""
    import scanpy as sc

    adata = load_fake_analysis().build_adata()
    sc.pp.filter_cells(adata, min_genes=10)
    sc.pp.filter_genes(adata, min_cells=1)
    adata.obs["compare"] = adata.obs["cond"].map({"A": "x", "B": "y"}).astype(str)
    sc.tl.rank_genes_groups(adata, "compare", groups=["x"], reference="y", n_genes=0, rankby_abs=False,
                            method="t-test", corr_method="benjamini-hochberg", log_transformed=False)
    ranked = sc.get.rank_genes_groups_df(adata, group="x")
    expected = dict(zip(ranked["names"], ranked["pvals_adj"]))

    body = compare(statistical_test="t-test")
    assert body["success"] == 1, body
    actual = dict(zip(body["gene_ids"], body["pvals_adj"]))
    assert actual == pytest.approx(expected)
    # Rank order differs from gene order in this data, so a positional copy would not match
    assert list(ranked["names"]) != body["gene_ids"]


# ---------------------------------------------------------------- stored log transformation (#1385)

# dataset.log_transformation values (gear.metadata_fields.LOG_TRANSFORMATIONS) for logged data,
#  with the log base each one means and the base the CGI reports back as data_log_base
LOGGED_DATASETS = [
    ("natural log transformation", math.e, "e"),
    ("log2 transformation", 2, "2"),
    ("log10 transformation", 10, "10"),
]


def condition_means():
    """Each gene's mean in condition A (x) and condition B (y) of the fake dataset, as stored."""
    adata = load_fake_analysis().build_adata()
    in_a = (adata.obs["cond"] == "A").to_numpy()
    mean_x = adata.X[in_a].mean(axis=0).tolist()
    mean_y = adata.X[~in_a].mean(axis=0).tolist()
    return mean_x, mean_y


class TestStoredLogTransformation:
    """The comparison reads dataset.log_transformation instead of assuming unlogged values."""

    @pytest.mark.parametrize("stored, _base, _label", LOGGED_DATASETS)
    # "stored" is what the page sends once it locks the option to "As stored"
    @pytest.mark.parametrize("requested", ["2", "10", "stored"])
    def test_logged_dataset_is_not_logged_again(self, stored, _base, _label, requested):
        """Regression for #1385: means of an already-logged dataset are plotted as stored, whatever log base the page asks for."""
        body = compare(db=db_with_log_transformation(stored), log_transformation=requested)
        assert body["success"] == 1, body

        mean_x, mean_y = condition_means()
        # Negative values are valid on a log scale, so G12 is kept instead of dropped
        assert len(body["gene_ids"]) == N_GENES
        assert body["x"] == pytest.approx(mean_x, rel=1e-5)
        assert body["y"] == pytest.approx(mean_y, rel=1e-5)

    @pytest.mark.parametrize("stored, base, _label", LOGGED_DATASETS)
    def test_logged_fold_change_uses_difference_of_means(self, stored, base, _label):
        """Regression for #1385: fold change of logged data is base ** |mean_x - mean_y|, not a ratio of logged means."""
        body = compare(db=db_with_log_transformation(stored))
        assert body["success"] == 1, body

        mean_x, mean_y = condition_means()
        expected = [base ** abs(x - y) for x, y in zip(mean_x, mean_y)]
        assert body["fold_changes"] == pytest.approx(expected, rel=1e-4)

    @pytest.mark.parametrize("stored, _base, label", LOGGED_DATASETS + [
        (None, None, None),
        ("No Transformation", None, None),
    ])
    def test_response_reports_stored_log_base(self, stored, _base, label):
        """Regression for #1385: the response names the stored log base ("e", "2", "10") so the page can label the axes."""
        body = compare(db=db_with_log_transformation(stored))
        assert body["success"] == 1, body
        assert "data_log_base" in body, "response has no data_log_base key"
        assert body["data_log_base"] == label

    @pytest.mark.parametrize("stored", [None, "No Transformation"])
    def test_unlogged_or_unknown_keeps_current_behavior(self, stored):
        """Regression for #1385: NULL (unknown) and "No Transformation" still log the means on request and use a ratio fold change."""
        body = compare(db=db_with_log_transformation(stored), log_transformation="2")
        assert body["success"] == 1, body

        mean_x, mean_y = condition_means()
        # G12 is negative, so its log is undefined and it is dropped
        kept = list(range(N_GENES - 1))
        assert body["x"] == pytest.approx([math.log2(mean_x[i]) for i in kept], rel=1e-5)
        assert body["y"] == pytest.approx([math.log2(mean_y[i]) for i in kept], rel=1e-5)
        expected_fc = [max(mean_x[i], mean_y[i]) / min(mean_x[i], mean_y[i]) for i in kept]
        assert body["fold_changes"] == pytest.approx(expected_fc, rel=1e-4)


# ---------------------------------------------------------------- expression scale (#1406)

class TestIssue1406ExpressionScale:
    """The comparison reports the scale of the plotted means, so the page labels the axes from it."""

    @pytest.mark.parametrize("stored, log_base, label", [
        ("natural log transformation", "e", "natural log"),
        ("log2 transformation", "2", "log2"),
        ("log10 transformation", "10", "log10"),
    ])
    def test_logged_dataset_reports_stored_scale(self, stored, log_base, label):
        """Regression for #1406: an already-logged dataset reports its stored scale, whatever log the page asks for."""
        body = compare(db=db_with_log_transformation(stored), log_transformation="10" if log_base == "2" else "2")
        assert body["success"] == 1, body
        assert body["expression_scale"] == {"log_base": log_base, "label": label, "source": "stored"}

    @pytest.mark.parametrize("stored", [None, "No Transformation"])
    @pytest.mark.parametrize("requested, label", [("2", "log2"), ("10", "log10")])
    def test_requested_log_reports_applied_scale(self, stored, requested, label):
        """Regression for #1406: unlogged or unknown data logged on request report the applied scale."""
        body = compare(db=db_with_log_transformation(stored), log_transformation=requested)
        assert body["success"] == 1, body
        assert body["expression_scale"] == {"log_base": requested, "label": label, "source": "applied"}

    @pytest.mark.parametrize("stored", [None, "No Transformation"])
    def test_raw_output_reports_no_scale(self, stored):
        """Regression for #1406: raw output of unlogged or unknown data has no scale."""
        body = compare(db=db_with_log_transformation(stored), log_transformation="raw")
        assert body["success"] == 1, body
        assert body["expression_scale"] is None
