#!/opt/bin/python3

"""
check_rds_gene_order.py - Check a Seurat upload's H5AD against its original RDS file.

Reports two problems found in datasets uploaded as Seurat RDS files:
  - Gene symbols on the wrong expression columns (#1421). The number of cells expressing each gene
    in the RDS is compared with the number under the same symbol in the H5AD. With the right labels
    close to 100% of genes match; with the wrong ones, only a few percent.
  - Damaged expression values: positive, but far too small to be real expression (below 1e-100).
    An H5AD converted on 2026-07-01 had them for most of its cells, which then look as if they
    express nothing. The cause is not known. Relabelling the genes doesn't fix them.

If bin/relabel_seurat_gene_order.py has rewritten the dataset, its backup is checked too, to confirm
that the relabelling was right. This script only reads. It needs the RDS file kept as
www/datasets/<dataset_id>.rds, and Rscript with SeuratObject installed, as for the uploader.

Usage (from the bin/ directory):
    ./check_rds_gene_order.py <dataset_id> [<dataset_id> ...]
"""

import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

import anndata
import numpy as np
import pandas as pd

GEAR_ROOT = Path(__file__).resolve().parents[1]
RELABEL_BACKUP_SUFFIX = ".pre1421.bak"
SMALLEST_REAL_VALUE = 1e-100
CELLS_PER_CHUNK = 2000

# Writes each gene and how many cells express it, from the layer gEAR uses for expression values
R_COUNT_CELLS = """
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages({library(SeuratObject); library(Matrix)})
data <- LayerData(readRDS(args[1]), layer = "data")
write.table(data.frame(rownames(data), Matrix::rowSums(data > 0)), args[2],
            sep = "\\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
"""


class CheckError(Exception):
    """The dataset can't be checked."""


def count_cells_in_rds(rds_path: Path) -> pd.Series:
    """Return how many cells express each gene in the RDS, indexed by gene symbol."""
    with tempfile.TemporaryDirectory() as tmp:
        counts_path = Path(tmp) / "cells.tsv"
        try:
            subprocess.run(["Rscript", "-e", R_COUNT_CELLS, str(rds_path), str(counts_path)],
                           capture_output=True, text=True, check=True)
        except (OSError, subprocess.CalledProcessError) as e:
            stderr = getattr(e, "stderr", "") or ""
            raise CheckError(f"could not read the RDS with Rscript: {stderr.strip() or e}")
        # keep_default_na: a gene named "NA" or "nan" is not a missing value
        counts = pd.read_csv(counts_path, sep="\t", header=None, index_col=0, keep_default_na=False)
    return counts[1]


def check_h5ad(h5ad_path: Path, rds_counts: pd.Series) -> tuple[float, int, int]:
    """
    Compare an H5AD with the RDS counts, reading its matrix in chunks.

    Returns (percent of expressed genes whose cell count matches, expressed genes, damaged values).
    """
    with tempfile.TemporaryDirectory() as tmp:
        # A backup's name doesn't end in .h5ad, which anndata needs in order to open it without loading it
        link = Path(tmp) / "dataset.h5ad"
        link.symlink_to(h5ad_path.resolve())
        adata = anndata.read_h5ad(link, backed="r")
        try:
            symbols = adata.var["gene_symbol"].astype(str)
            cells = np.zeros(adata.n_vars, dtype=int)
            damaged = 0
            for start in range(0, adata.n_obs, CELLS_PER_CHUNK):
                chunk = adata.X[start:start + CELLS_PER_CHUNK]
                cells += np.asarray((chunk > 0).sum(axis=0)).ravel()
                values = chunk if isinstance(chunk, np.ndarray) else chunk.data
                damaged += int(((values > 0) & (values < SMALLEST_REAL_VALUE)).sum())
        finally:
            adata.file.close()

    expressed = cells > 0
    if not expressed.any():
        raise CheckError(f"{h5ad_path.name} has no expressed genes")
    matches = cells == rds_counts.reindex(symbols).to_numpy()
    return 100 * matches[expressed].mean(), int(expressed.sum()), damaged


def check_dataset(dataset_id: str, gear_root: Path) -> None:
    """Print the check of a dataset's H5AD and, if it was relabelled, of the backup from before that."""
    datasets_dir = gear_root / "www" / "datasets"
    h5ad_path = datasets_dir / f"{dataset_id}.h5ad"
    rds_path = datasets_dir / f"{dataset_id}.rds"
    for path in (h5ad_path, rds_path):
        if not path.is_file():
            raise CheckError(f"{path} not found")

    rds_counts = count_cells_in_rds(rds_path)
    if not rds_counts.index.is_unique:
        raise CheckError("the RDS has repeated gene symbols")

    to_check = [("Current file", h5ad_path)]
    backup_path = h5ad_path.with_name(h5ad_path.name + RELABEL_BACKUP_SUFFIX)
    if backup_path.exists():
        to_check.append(("Before relabelling", backup_path))
    for label, path in to_check:
        percent, expressed, damaged = check_h5ad(path, rds_counts)
        print(f"  {label}: {percent:.1f}% of {expressed} expressed genes match the RDS, {damaged} damaged values")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0].strip())
    parser.add_argument("dataset_ids", nargs="+", help="IDs of datasets uploaded as Seurat RDS files")
    args = parser.parse_args()

    failures = 0
    for dataset_id in args.dataset_ids:
        print(f"=== {dataset_id}")
        try:
            check_dataset(dataset_id, GEAR_ROOT)
        except CheckError as e:
            print(f"  SKIPPED: {e}")
            failures += 1
    if failures:
        sys.exit(f"{failures} dataset(s) skipped")


if __name__ == "__main__":
    main()
