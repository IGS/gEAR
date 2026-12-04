#!/opt/bin/python3

"""
backfill_log_transformation.py - Fill in the log transformation of datasets uploaded before
gEAR asked for it (#390, #1385), and for spatial datasets also the normalization method (#1407).

The comparison tool and the multigene plots read dataset.log_transformation so they don't log a
dataset's values a second time. Datasets uploaded before #390 have NULL there. This script works
out the value for each of them from four kinds of evidence:

  1. The expression values, from a sample of cells read from the dataset's .h5ad file:
       - whole numbers are raw counts (No Transformation)
       - values above any realistic log scale (over 64) are unlogged
       - if undoing one log base (base ** x - 1) gives every cell the same total, the data was
         normalized to that total and then logged in that base, as scanpy's normalize_total +
         log1p and Seurat's NormalizeData do
  2. Words in the title and description, such as "log2", "LogNormalize" or "RMA"
  3. The old hardcoded list of log10 datasets (gear.legacy_log10_datasets)
  4. dataset.math_default, which held the transformation before #390. Uploads always wrote 'raw'
     there, so 'log2' or 'log10' was set on purpose and is taken at its word.

A value is filled in only when the evidence agrees: the values alone are decisive, math_default
names a log base, or the text or the list names a log base and the values look logged (small,
positive and not whole numbers).
Everything else is left for a curator, with the reason, in a CSV report. Epigenome (Gosling)
datasets are skipped, since they aren't an expression matrix.

Spatial datasets are read from the table in their .zarr store (www/datasets/spatial/<id>.zarr).
Until #1407, every spatial upload without a UMAP was normalized and natural-logged by gEAR, and the
platform files hold raw counts, so a spatial dataset found to be natural-logged was normalized by
gEAR. Those also get gEAR's normalization method, where normalization_method is empty.

Without --apply it only writes the report (a dry run). With --apply it also updates the datasets
it is confident about, in one transaction, setting metadata_source to 'backfill' where it is empty.

Usage (from the bin/ directory, so gear.ini and lib/ are found):
    ./backfill_log_transformation.py                       # dry run, writes the report
    ./backfill_log_transformation.py --apply
    ./backfill_log_transformation.py --report /tmp/log_backfill.csv --cells 1000
"""

import argparse
import csv
import re
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import scipy.sparse

sys.path.append(str(Path(__file__).resolve().parents[1] / "lib"))
import geardb  # noqa: E402
from gear import metadata_fields as mf  # noqa: E402
from gear.legacy_log10_datasets import LOG10_TRANSFORMED_DATASETS  # noqa: E402

DATASETS_DIR = Path(__file__).resolve().parents[1] / "www" / "datasets"

# The stored values, in the order of gear.metadata_fields.LOG_TRANSFORMATIONS
NONE, LN, LOG2, LOG10 = mf.LOG_TRANSFORMATIONS

# How many cells to read from each dataset
DEFAULT_CELLS = 500
# Values above this can't be on a log scale (2 ** 64 is about 1.8e19)
MAX_LOGGED_VALUE = 64
# Logged expression rarely goes above this; larger values with no other evidence need a curator
MAX_TYPICAL_LOGGED_VALUE = 25
# Cell totals matching to within this coefficient of variation count as the same total
TOTALS_MATCH_CV = 1e-3
# Fewer cells than this can't show that their totals match
MIN_CELLS = 3

# How to undo each transformation, to compare the cell totals
UNDO = {
    NONE: lambda values: values,
    LN: np.expm1,
    LOG2: lambda values: np.exp2(values) - 1,
    LOG10: lambda values: np.power(10.0, values) - 1,
}

# Words in a title or description that name a transformation (matched case-insensitively)
TEXT_PATTERNS = {
    LN: r"\bln\b|natural[\s-]*log|\blog1p\b|lognormali[sz]",
    LOG2: r"\blog[\s_-]*2(?!\d)|\blog₂|\bRMA\b",
    LOG10: r"\blog[\s_-]*10(?!\d)|\blog₁₀",
    NONE: r"\braw\s+(?:umi\s+)?counts?\b|\bunnormali[sz]ed\b",
}
# Fold changes ("log2 fold change", "log2FC", "logFC") say nothing about the expression values
FOLD_CHANGE_PATTERN = r"\blog[\s_-]*(?:2|10|e)?[\s_-]*(?:fold[\s-]*changes?|fc)\b"

# dataset.math_default values that name a transformation. 'raw' was written for every upload, so it says nothing.
MATH_DEFAULTS = {"log2": LOG2, "log10": LOG10}

# Dataset types that aren't an expression matrix
NOT_EXPRESSION_TYPES = {"gosling", "epiviz"}


@dataclass
class DataGuess:
    """What the expression values say. value is a stored log_transformation, or None if they don't decide it."""
    value: str | None
    # True if the values are small, positive and not whole numbers, as logged values are
    looks_logged: bool
    reason: str


@dataclass
class PlanRow:
    """One dataset in the report. action is 'apply', 'review' or 'skip'."""
    dataset_id: str
    title: str | None
    dtype: str | None
    action: str
    log_transformation: str | None
    reason: str
    # Set only for spatial datasets gEAR normalized; written only where normalization_method is empty
    normalization_method: str | None = None


def infer_from_values(X) -> DataGuess:
    """Work out the transformation from a sample of expression values (cells x genes, dense or sparse)."""
    X = scipy.sparse.csr_matrix(X, dtype=np.float64)
    values = X.data
    if values.size == 0:
        return DataGuess(None, False, "the sampled cells have no expression")

    max_value = values.max()
    if values.min() < 0:
        return DataGuess(None, False, "negative values: logged without a pseudocount, or scaled")
    if np.all(np.mod(values, 1) == 0):
        return DataGuess(NONE, False, "whole numbers (raw counts)")
    if max_value > MAX_LOGGED_VALUE:
        return DataGuess(NONE, False, f"values up to {max_value:.4g} are too large to be logged")

    looks_logged = max_value <= MAX_TYPICAL_LOGGED_VALUE
    if X.shape[0] < MIN_CELLS:
        return DataGuess(None, looks_logged, f"only {X.shape[0]} cells, too few to compare their totals")

    matches = []
    for value, undo in UNDO.items():
        undone = X.copy()
        with np.errstate(over="ignore", invalid="ignore"):
            undone.data = undo(undone.data)
        totals = np.asarray(undone.sum(axis=1)).ravel()
        totals = totals[totals > 0]
        if len(totals) < MIN_CELLS or not np.all(np.isfinite(totals)):
            continue
        if totals.std() / totals.mean() < TOTALS_MATCH_CV:
            matches.append(value)

    if len(matches) == 1:
        return DataGuess(matches[0], False, f"every cell has the same total after undoing it ({matches[0]})")
    if matches:
        # Typically quantile-normalized data (microarray RMA), with the same values in every sample
        return DataGuess(None, looks_logged, "every cell has the same values, so any base fits")
    return DataGuess(None, looks_logged, f"cell totals don't match for any base (max value {max_value:.4g})")


def infer_from_text(*texts) -> tuple[str | None, list]:
    """
    Look for a transformation named in the given texts (title, description).

    Returns (value, matched words). value is None if nothing, or more than one transformation, is named.
    """
    text = " ".join(t for t in texts if t)
    text = re.sub(FOLD_CHANGE_PATTERN, " ", text, flags=re.IGNORECASE)
    found = {}
    for value, pattern in TEXT_PATTERNS.items():
        words = re.findall(pattern, text, flags=re.IGNORECASE)
        if words:
            found[value] = words
    matches = [word for words in found.values() for word in words]
    if len(found) == 1:
        return next(iter(found)), matches
    return None, matches


def from_math_default(math_default: str | None) -> str | None:
    """The transformation a dataset.math_default value names, or None ('raw' or empty)."""
    return MATH_DEFAULTS.get((math_default or "").strip().lower())


def decide(data: DataGuess, text_value: str | None, listed: bool,
           math_default: str | None = None) -> tuple[str | None, str]:
    """
    Combine the evidence. math_default is the transformation dataset.math_default names (see
    from_math_default). Returns (value, reason); value is None if a curator should decide.
    """
    claims = {}
    if data.value:
        claims["the values"] = data.value
    if math_default:
        claims["math_default"] = math_default
    if text_value:
        claims["the title/description"] = text_value
    if listed:
        claims["the old log10 list"] = LOG10

    if len(set(claims.values())) > 1:
        return None, "Sources disagree: " + "; ".join(f"{source} say {value}" for source, value in claims.items())

    if data.value:
        others = [source for source in claims if source != "the values"]
        confirmed = f", confirmed by {' and '.join(others)}" if others else ""
        return data.value, f"From the values: {data.reason}{confirmed}"

    if not claims:
        return None, f"No evidence: {data.reason}"

    # Set on purpose, so it needs no confirmation from the values (log2 without a pseudocount, for
    #  example, has negative values)
    if math_default:
        others = [source for source in claims if source != "math_default"]
        confirmed = f", confirmed by {' and '.join(others)}" if others else ""
        return math_default, f"math_default says {math_default}{confirmed} ({data.reason})"

    sources = " and ".join(claims)
    value = next(iter(claims.values()))
    if value != NONE and data.looks_logged:
        return value, f"{sources} say {value}, and the values look logged ({data.reason})"
    return None, f"{sources} say {value}, but the values don't confirm it ({data.reason})"


def sample_rows(n_obs: int, n_cells: int):
    """Indexes of up to n_cells evenly spaced cells out of n_obs."""
    return np.unique(np.linspace(0, n_obs - 1, min(n_cells, n_obs)).astype(int))


def read_sample(dataset_id: str, n_cells: int = DEFAULT_CELLS):
    """
    Evenly spaced cells from a dataset's expression values (keeping sparse data sparse), or None if
    there is no file. Reads the .h5ad file, or for spatial datasets the table in the .zarr store.
    """
    import anndata

    path = DATASETS_DIR / f"{dataset_id}.h5ad"
    if not path.exists():
        return read_spatial_sample(dataset_id, n_cells)
    adata = anndata.read_h5ad(path, backed="r")
    try:
        return adata.X[sample_rows(adata.n_obs, n_cells)]
    finally:
        adata.file.close()


def read_spatial_sample(dataset_id: str, n_cells: int = DEFAULT_CELLS):
    """
    Evenly spaced cells from the table of a spatial dataset's .zarr store, or None if there is none.
    Only the sampled rows of X are read, not the whole table.
    """
    import zarr
    from anndata.io import sparse_dataset

    path = DATASETS_DIR / "spatial" / f"{dataset_id}.zarr" / "tables" / "table"
    if not path.exists():
        return None
    X = zarr.open_group(path, mode="r")["X"]
    if isinstance(X, zarr.Group):
        # Sparse matrices are stored as a group (data, indices, indptr)
        X = sparse_dataset(X)
        return X[sample_rows(X.shape[0], n_cells)]
    return X.oindex[sample_rows(X.shape[0], n_cells), :]


def plan(cursor, sample_of=read_sample) -> list:
    """Work out the log transformation of every dataset that has none. Returns a PlanRow per dataset."""
    cursor.execute("""
        SELECT id, title, ldesc, dtype, math_default
          FROM dataset
         WHERE log_transformation IS NULL
           AND marked_for_removal = 0
         ORDER BY id
    """)
    rows = []
    for dataset_id, title, ldesc, dtype, math_default in cursor.fetchall():
        def row(action, value, reason):
            return PlanRow(dataset_id, title, dtype, action, value, reason)

        if dtype in NOT_EXPRESSION_TYPES:
            rows.append(row("skip", None, "Epigenome tracks aren't an expression matrix"))
            continue
        sample = sample_of(dataset_id)
        if sample is None:
            store = ".zarr store" if dtype == "spatial" else ".h5ad"
            rows.append(row("skip", None, f"No expression file ({store}) found"))
            continue

        text_value, _words = infer_from_text(title, ldesc)
        value, reason = decide(infer_from_values(sample), text_value, dataset_id in LOG10_TRANSFORMED_DATASETS,
                               from_math_default(math_default))
        planned = row("apply" if value else "review", value, reason)
        if dtype == "spatial" and value == LN:
            planned.normalization_method = mf.SPATIAL_NORMALIZATION_METHOD
        rows.append(planned)
    return rows


def backfill(cursor, apply: bool = False, sample_of=read_sample) -> list:
    """
    Plan, and with apply=True fill in the confident values. A dataset that got a value in the
    meantime is left as it is, and so is a normalization method someone already entered. The caller
    commits.
    """
    rows = plan(cursor, sample_of)
    if apply:
        for row in rows:
            if row.action != "apply":
                continue
            if row.normalization_method:
                cursor.execute("""
                    UPDATE dataset
                       SET log_transformation = %s,
                           normalization_method = COALESCE(NULLIF(normalization_method, ''), %s),
                           metadata_source = COALESCE(metadata_source, 'backfill')
                     WHERE log_transformation IS NULL AND id = %s
                """, (row.log_transformation, row.normalization_method, row.dataset_id))
            else:
                cursor.execute("""
                    UPDATE dataset
                       SET log_transformation = %s, metadata_source = COALESCE(metadata_source, 'backfill')
                     WHERE log_transformation IS NULL AND id = %s
                """, (row.log_transformation, row.dataset_id))
    return rows


def write_report(rows: list, path) -> None:
    """Write every planned dataset, with its action and reason, to a CSV file for curators."""
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["dataset_id", "title", "dtype", "action", "log_transformation", "normalization_method",
                         "reason"])
        for row in rows:
            writer.writerow([row.dataset_id, row.title, row.dtype, row.action, row.log_transformation,
                             row.normalization_method, row.reason])


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0].strip())
    parser.add_argument("--apply", action="store_true", help="Update the datasets (default: dry run, report only)")
    parser.add_argument("--report", default="log_transformation_backfill.csv", help="CSV report to write")
    parser.add_argument("--cells", type=int, default=DEFAULT_CELLS, help="Cells to read from each dataset")
    args = parser.parse_args()

    cnx = geardb.Connection()
    cursor = cnx.get_cursor()
    try:
        rows = backfill(cursor, apply=args.apply, sample_of=lambda dataset_id: read_sample(dataset_id, args.cells))
        if args.apply:
            cnx.commit()
    finally:
        cursor.close()
        cnx.close()

    if not rows:
        print("Every dataset already has a log transformation. Nothing to do.")
        return

    write_report(rows, args.report)

    counts = {}
    for row in rows:
        key = (row.action, row.log_transformation)
        counts[key] = counts.get(key, 0) + 1
    verb = "Set" if args.apply else "Would set"
    for (action, value), count in sorted(counts.items(), key=lambda item: (item[0][0], str(item[0][1]))):
        if action == "apply":
            print(f"{verb} '{value}' on {count} dataset(s)")
    normalized = sum(1 for row in rows if row.action == "apply" and row.normalization_method)
    if normalized:
        print(f"{verb} gEAR's normalization method on {normalized} spatial dataset(s), where it is empty")
    for action, label in (("review", "Left for a curator to review"), ("skip", "Skipped")):
        total = sum(count for (a, _v), count in counts.items() if a == action)
        if total:
            print(f"{label}: {total} dataset(s)")

    print(f"\nReport, with the reason for each dataset: {args.report}")
    if not args.apply:
        print("Dry run only. Run again with --apply to update the database.")


if __name__ == "__main__":
    main()
