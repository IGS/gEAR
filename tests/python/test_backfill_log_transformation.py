"""bin/backfill_log_transformation.py: fill in dataset.log_transformation for datasets uploaded before #390 (#1385)."""

import importlib.util
from pathlib import Path

import numpy as np
import pytest
import scipy.sparse

# Only covers a bin/ script, so CI skips it (see pytest.ini)
pytestmark = pytest.mark.bin_script

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "backfill_log_transformation.py"

NONE = "No Transformation"
LN = "natural log transformation"
LOG2 = "log2 transformation"
LOG10 = "log10 transformation"
SPATIAL_METHOD = "Total-count normalization to the median cell total (scanpy normalize_total)"


@pytest.fixture(scope="module")
def backfill():
    spec = importlib.util.spec_from_file_location("backfill_log_transformation", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def counts(n_cells=40, n_genes=200, seed=1):
    """A raw count matrix (cells x genes) in which every cell has some counts."""
    rng = np.random.default_rng(seed)
    X = rng.poisson(rng.uniform(0.2, 5.0, size=n_genes), size=(n_cells, n_genes)).astype(np.float32)
    X[:, 0] += 1
    return X


def normalized(X, target_sum=1e4):
    """Each cell scaled to the same total, like scanpy's normalize_total or Seurat's NormalizeData."""
    return (X / X.sum(axis=1, keepdims=True) * target_sum).astype(np.float32)


# ---------------------------------------------------------------- the expression values

@pytest.mark.parametrize("make, expected", [
    (lambda: counts(), NONE),
    (lambda: normalized(counts()), NONE),
    (lambda: np.log1p(normalized(counts())), LN),
    (lambda: np.log2(normalized(counts()) + 1), LOG2),
    (lambda: np.log10(normalized(counts()) + 1), LOG10),
], ids=["raw counts", "normalized", "ln", "log2", "log10"])
@pytest.mark.parametrize("sparse", [False, True], ids=["dense", "sparse"])
def test_values_identify_the_transformation(backfill, make, expected, sparse):
    X = make()
    if sparse:
        X = scipy.sparse.csr_matrix(X)
    guess = backfill.infer_from_values(X)
    assert guess.value == expected, guess.reason


def test_large_non_integer_values_are_not_logged(backfill):
    """Values far above any log scale (here TPM-like values up to the thousands) are unlogged."""
    rng = np.random.default_rng(2)
    X = rng.uniform(0, 5000, size=(4, 50)).astype(np.float32)
    guess = backfill.infer_from_values(X)
    assert guess.value == NONE, guess.reason


def test_same_values_in_every_cell_cannot_tell_the_base(backfill):
    """Quantile-normalized data (like microarray RMA) has the same values in every sample, so every base fits."""
    rng = np.random.default_rng(3)
    values = rng.uniform(2, 14, size=60)
    X = np.vstack([rng.permutation(values) for _ in range(6)]).astype(np.float32)
    guess = backfill.infer_from_values(X)
    assert guess.value is None
    assert guess.looks_logged


def test_negative_values_need_review(backfill):
    """Negative values mean logged without a pseudocount, or scaled data: the values alone can't say which."""
    X = np.log1p(normalized(counts()))
    X = (X - X.mean(axis=0)) / (X.std(axis=0) + 1e-6)
    guess = backfill.infer_from_values(X)
    assert guess.value is None
    assert not guess.looks_logged
    assert "negative" in guess.reason


def test_too_few_cells_to_compare_totals(backfill):
    """With fewer than three cells, matching totals prove nothing, so small logged values are left for review."""
    X = np.log2(normalized(counts(n_cells=2)) + 1)
    guess = backfill.infer_from_values(X)
    assert guess.value is None
    assert guess.looks_logged


# ---------------------------------------------------------------- the title and description

@pytest.mark.parametrize("text, expected", [
    ("Expression values are log2-transformed TPM", LOG2),
    ("log 2 (counts + 1)", LOG2),
    ("Normalized with RMA", LOG2),
    ("Data were normalized with Seurat's LogNormalize", LN),
    ("ln(CPM + 1)", LN),
    ("log1p of normalized counts", LN),
    ("Values shown as log10(FPKM+1)", LOG10),
    ("Raw UMI counts from Cell Ranger", NONE),
    ("Single-cell atlas of the mouse cochlea", None),
    # A fold change is not the scale of the expression values
    ("Genes with log2 fold change above 1 are highlighted", None),
    ("log2FC values from DESeq2", None),
    # Two different bases: leave it to a curator
    ("log2 TPM, shown as log10 in the figures", None),
])
def test_text_names_the_transformation(backfill, text, expected):
    value, _matches = backfill.infer_from_text(text)
    assert value == expected


def test_text_handles_missing_fields(backfill):
    assert backfill.infer_from_text(None, "") == (None, [])


# ---------------------------------------------------------------- combining the evidence

def guess(backfill, value=None, looks_logged=False):
    return backfill.DataGuess(value=value, looks_logged=looks_logged, reason="test")


def test_values_alone_are_enough(backfill):
    value, _reason = backfill.decide(guess(backfill, LN), text_value=None, listed=False)
    assert value == LN


def test_text_agreeing_with_values_is_applied(backfill):
    value, _reason = backfill.decide(guess(backfill, LOG2), text_value=LOG2, listed=False)
    assert value == LOG2


@pytest.mark.parametrize("data_value, text_value, listed", [
    (LN, LOG2, False),        # values and text disagree
    (NONE, None, True),       # the log10 list disagrees with integer counts
    (None, LOG2, True),       # text and list disagree
])
def test_disagreement_needs_review(backfill, data_value, text_value, listed):
    value, reason = backfill.decide(guess(backfill, data_value, looks_logged=data_value is None),
                                    text_value=text_value, listed=listed)
    assert value is None
    assert "disagree" in reason


@pytest.mark.parametrize("text_value, listed, expected", [
    (LOG2, False, LOG2),
    (None, True, LOG10),
    (LOG10, True, LOG10),
])
def test_text_or_list_with_logged_looking_values_is_applied(backfill, text_value, listed, expected):
    value, _reason = backfill.decide(guess(backfill, None, looks_logged=True), text_value=text_value, listed=listed)
    assert value == expected


@pytest.mark.parametrize("text_value, listed", [(LOG2, False), (None, True)])
def test_text_or_list_without_logged_looking_values_needs_review(backfill, text_value, listed):
    """Negative or otherwise unclear values aren't confirmed by a name in the text or the list alone."""
    value, _reason = backfill.decide(guess(backfill, None, looks_logged=False), text_value=text_value, listed=listed)
    assert value is None


# dataset.math_default held the transformation before #390. Uploads always wrote 'raw', so 'log2' or
#  'log10' there was set on purpose.

def test_math_default_is_applied_even_if_values_are_unclear(backfill):
    """Negative values (log2 without a pseudocount) don't stop a deliberately set math_default."""
    value, reason = backfill.decide(guess(backfill, None, looks_logged=False), text_value=None, listed=False,
                                    math_default=LOG2)
    assert value == LOG2
    assert "math_default" in reason


def test_math_default_agreeing_with_values_is_applied(backfill):
    value, _reason = backfill.decide(guess(backfill, LOG10), text_value=None, listed=True, math_default=LOG10)
    assert value == LOG10


@pytest.mark.parametrize("data_value, text_value, listed", [
    (NONE, None, False),      # whole-number counts
    (None, LOG10, False),     # the text names another base
    (None, None, True),       # the old log10 list
])
def test_math_default_disagreeing_with_other_evidence_needs_review(backfill, data_value, text_value, listed):
    value, reason = backfill.decide(guess(backfill, data_value), text_value=text_value, listed=listed,
                                    math_default=LOG2)
    assert value is None
    assert "disagree" in reason


@pytest.mark.parametrize("math_default, expected", [
    ("log2", LOG2), ("LOG10", LOG10), (" log10 ", LOG10),
    # 'raw' was written for every upload, so it says nothing
    ("raw", None), (None, None), ("", None),
])
def test_math_default_values(backfill, math_default, expected):
    assert backfill.from_math_default(math_default) == expected


def test_no_evidence_needs_review(backfill):
    value, reason = backfill.decide(guess(backfill, None), text_value=None, listed=False)
    assert value is None
    assert reason


# ---------------------------------------------------------------- planning and applying

class FakeCursor:
    """Answers the datasets-without-a-log-transformation query with fixed rows and records every statement."""

    def __init__(self, rows):
        self.rows = rows
        self.executed = []

    def execute(self, query, params=None):
        self.executed.append((" ".join(query.split()), tuple(params or ())))

    def fetchall(self):
        return list(self.rows)

    def updates(self):
        return [(query, params) for query, params in self.executed if query.startswith("UPDATE")]


LISTED_ID = "320ca057-0119-4f32-8397-7761ea084ed1"

# (id, title, ldesc, dtype, math_default)
ROWS = [
    ("D1", "Cochlea atlas", "Seurat LogNormalize output", "single-cell-rnaseq", "raw"),
    ("D2", "Raw counts", None, "single-cell-rnaseq", "raw"),
    ("D3", "Microarray study", "Normalized with RMA", "microarray", "raw"),
    ("D4", "Scaled data", "log2 values", "bulk-rnaseq", "raw"),
    ("D5", "Epigenome tracks", None, "gosling", "raw"),
    ("D6", "Spatial study", None, "spatial", "raw"),
    ("D9", "Spatial study with a UMAP", None, "spatial", "raw"),
    ("D7", "Missing file", None, "single-cell-rnaseq", "raw"),
    (LISTED_ID, "Listed dataset", None, "bulk-rnaseq", "raw"),
    ("D8", "Bulk study", None, "bulk-rnaseq", "log2"),
]


def fake_samples():
    rng = np.random.default_rng(4)
    rma = rng.uniform(2, 14, size=60)
    scaled = rng.normal(size=(5, 40))
    return {
        "D1": np.log1p(normalized(counts())),
        # Spatial upload logged by gEAR: normalize_total to the median cell total, then log1p
        "D6": np.log1p(normalized(counts(), target_sum=np.median(counts().sum(axis=1)))),
        # Spatial upload that came with a UMAP, which gEAR left as raw counts
        "D9": counts(),
        "D2": counts(),
        "D3": np.vstack([rng.permutation(rma) for _ in range(6)]),
        "D4": scaled,
        # log2 without a pseudocount: values below 1 become negative
        "D8": np.log2(rng.uniform(0.1, 1000, size=(5, 40))),
        LISTED_ID: np.vstack([rng.permutation(rma) for _ in range(3)]) / 3,
    }


def test_plan(backfill):
    samples = fake_samples()
    rows = {row.dataset_id: row for row in backfill.plan(FakeCursor(ROWS), sample_of=samples.get)}
    assert (rows["D1"].action, rows["D1"].log_transformation) == ("apply", LN)
    assert (rows["D2"].action, rows["D2"].log_transformation) == ("apply", NONE)
    # Every base fits the values, and the text names log2 (RMA)
    assert (rows["D3"].action, rows["D3"].log_transformation) == ("apply", LOG2)
    # Negative values: the text says log2, but the values may have been scaled since
    assert rows["D4"].action == "review"
    assert rows["D5"].action == "skip" and "epigenome" in rows["D5"].reason.lower()
    # Regression for #1407: spatial datasets are checked like the others
    assert (rows["D6"].action, rows["D6"].log_transformation) == ("apply", LN)
    assert (rows["D9"].action, rows["D9"].log_transformation) == ("apply", NONE)
    # Only the spatial dataset gEAR normalized gets gEAR's normalization method
    assert rows["D6"].normalization_method == SPATIAL_METHOD
    assert rows["D9"].normalization_method is None and rows["D1"].normalization_method is None
    assert rows["D7"].action == "skip" and "file" in rows["D7"].reason.lower()
    assert (rows[LISTED_ID].action, rows[LISTED_ID].log_transformation) == ("apply", LOG10)
    # Negative values alone would need review, but math_default was set to log2 on purpose
    assert (rows["D8"].action, rows["D8"].log_transformation) == ("apply", LOG2)


def test_plan_only_reads_datasets_without_a_value(backfill):
    cursor = FakeCursor([])
    backfill.plan(cursor, sample_of={}.get)
    (query, _params) = cursor.executed[0]
    assert "log_transformation IS NULL" in query
    assert "marked_for_removal" in query


def test_dry_run_writes_nothing(backfill):
    cursor = FakeCursor(ROWS)
    backfill.backfill(cursor, apply=False, sample_of=fake_samples().get)
    assert cursor.updates() == []


def test_apply_updates_only_confident_rows_that_are_still_empty(backfill):
    cursor = FakeCursor(ROWS)
    rows = backfill.backfill(cursor, apply=True, sample_of=fake_samples().get)
    applied = {row.dataset_id: row.log_transformation for row in rows if row.action == "apply"}
    updates = cursor.updates()
    assert {params[-1]: params[0] for _query, params in updates} == applied
    for query, _params in updates:
        # Never overwrite a value set in the meantime, and keep any existing metadata source
        assert "log_transformation IS NULL" in query
        assert "COALESCE(metadata_source" in query


def test_apply_fills_only_an_empty_normalization_method(backfill):
    """Regression for #1407: a spatial dataset gEAR normalized gets its normalization method only where it is empty."""
    cursor = FakeCursor(ROWS)
    backfill.backfill(cursor, apply=True, sample_of=fake_samples().get)
    with_method = [(query, params) for query, params in cursor.updates() if "normalization_method" in query]
    assert [params for _query, params in with_method] == [(LN, SPATIAL_METHOD, "D6")]
    (query, _params) = with_method[0]
    assert "normalization_method = COALESCE(NULLIF(normalization_method, ''), %s)" in query
    assert "log_transformation IS NULL" in query


def test_report_lists_every_dataset(backfill, tmp_path):
    rows = backfill.plan(FakeCursor(ROWS), sample_of=fake_samples().get)
    path = tmp_path / "report.csv"
    backfill.write_report(rows, path)
    import csv
    with open(path, newline="") as fh:
        report = list(csv.DictReader(fh))
    assert [r["dataset_id"] for r in report] == [row.dataset_id for row in rows]
    assert {"dataset_id", "title", "dtype", "action", "log_transformation", "normalization_method",
            "reason"} <= set(report[0])


@pytest.mark.parametrize("sparse", [False, True], ids=["dense", "sparse"])
def test_read_sample_reads_evenly_spaced_cells(backfill, tmp_path, monkeypatch, sparse):
    import anndata
    X = np.log1p(normalized(counts(n_cells=30)))
    adata = anndata.AnnData(X=scipy.sparse.csr_matrix(X) if sparse else X)
    adata.write_h5ad(tmp_path / "DS1.h5ad")
    monkeypatch.setattr(backfill, "DATASETS_DIR", tmp_path)

    sample = backfill.read_sample("DS1", n_cells=10)
    assert sample.shape == (10, X.shape[1])
    assert scipy.sparse.issparse(sample) == sparse
    assert backfill.infer_from_values(sample).value == LN
    assert backfill.read_sample("MISSING") is None


@pytest.mark.parametrize("sparse", [False, True], ids=["dense", "sparse"])
def test_read_sample_reads_a_spatial_table(backfill, tmp_path, monkeypatch, sparse):
    """Regression for #1407: a spatial dataset's values are read from the table in its .zarr store."""
    import anndata
    X = np.log1p(normalized(counts(n_cells=30)))
    adata = anndata.AnnData(X=scipy.sparse.csr_matrix(X) if sparse else X)
    adata.write_zarr(tmp_path / "spatial" / "SP1.zarr" / "tables" / "table")
    monkeypatch.setattr(backfill, "DATASETS_DIR", tmp_path)

    sample = backfill.read_sample("SP1", n_cells=10)
    assert sample.shape == (10, X.shape[1])
    assert scipy.sparse.issparse(sample) == sparse
    assert backfill.infer_from_values(sample).value == LN


def test_spatial_dataset_without_a_store_is_skipped(backfill, tmp_path, monkeypatch):
    """Regression for #1407: a spatial dataset whose .zarr store is missing is skipped, not an error."""
    monkeypatch.setattr(backfill, "DATASETS_DIR", tmp_path)
    (row,) = backfill.plan(FakeCursor([("SP2", "Spatial study", None, "spatial", "raw")]))
    assert row.action == "skip" and "file" in row.reason.lower()
