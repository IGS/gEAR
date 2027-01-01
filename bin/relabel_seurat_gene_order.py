#!/usr/bin/env python3

"""
One-off fix for #1421: relabels the genes of datasets uploaded as Seurat RDS files before
the fix, without re-uploading them.

The uploader's gene mapping (gear.seuratuploader.genes_to_ensembl) rebuilt var with the
genes MyGene could map first and the unmapped ("Fake#") genes appended at the end, while the
expression matrix kept its original column order. So every gene after the first unmapped one
labels another gene's values. The values themselves are right, and each Ensembl/Fake ID still
belongs to its gene symbol; only the order of the (ID, symbol) pairs is wrong.

The original RDS file is kept as www/datasets/<dataset_id>.rds, and its row names are the
matrix's true column order. This script reads them with Rscript (SeuratObject must be
installed, as it is for the uploader), puts the (ID, symbol) pairs back in that order and
rewrites only the var table of www/datasets/<dataset_id>.h5ad. Other var columns are left
where they are, since anything computed after upload follows the matrix columns.

By default nothing is changed: it reports how many genes would be relabelled, with a few
examples. With --apply it also:
  - backs up the h5ad to <dataset_id>.h5ad.pre1421.bak (and refuses to run if that exists)
  - deletes <dataset_id>.dups_removed.h5ad and the dataset's cached projections
    (www/projections/by_dataset/<dataset_id>/ and their job_status files), which were made
    with the wrong labels
Saved Single Cell Workbench analyses are separate h5ad copies owned by users; they are listed
but not changed.

Usage (from the bin/ directory):

./relabel_seurat_gene_order.py <dataset_id> [<dataset_id> ...]            # dry run
./relabel_seurat_gene_order.py <dataset_id> [<dataset_id> ...] --apply
./relabel_seurat_gene_order.py <dataset_id> --rownames_file rownames.txt  # row names already exported
"""

import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

import h5py
import pandas as pd

try:
    from anndata.io import read_elem, write_elem
except ImportError:  # anndata < 0.11
    from anndata.experimental import read_elem, write_elem

DEFAULT_GEAR_ROOT = Path(__file__).resolve().parents[1]
DATASET_ID_PATTERN = re.compile(r"[0-9a-fA-F-]{36}")
BACKUP_SUFFIX = ".pre1421.bak"
EXAMPLES_SHOWN = 5

# Prints the Seurat object's row names (the default assay's features), one per line
R_ROWNAMES = (
    "args <- commandArgs(trailingOnly = TRUE); "
    "suppressPackageStartupMessages(library(SeuratObject)); "
    "writeLines(rownames(readRDS(args[1])))"
)


class RelabelError(Exception):
    """The dataset can't be relabelled safely; nothing is changed."""


def main():
    parser = argparse.ArgumentParser(
        description="Put the genes of RDS-uploaded datasets back in their RDS row order (#1421).")
    parser.add_argument("dataset_ids", nargs="+", help="Dataset IDs to check (and fix, with --apply)")
    parser.add_argument("--apply", action="store_true",
                        help="Back up and rewrite the h5ad and clear its caches; the default is a dry run")
    parser.add_argument("--rownames_file", type=Path,
                        help="File with the RDS row names, one per line, instead of reading the RDS with Rscript "
                             "(only with a single dataset ID)")
    parser.add_argument("--gear_root", type=Path, default=DEFAULT_GEAR_ROOT,
                        help="gEAR checkout to work in (default: the one this script is in)")
    args = parser.parse_args()

    if args.rownames_file and len(args.dataset_ids) > 1:
        parser.error("--rownames_file can only be used with one dataset ID")

    failures = 0
    for dataset_id in args.dataset_ids:
        print("=== {0}".format(dataset_id))
        try:
            relabel_dataset(dataset_id, args.gear_root, args.apply, args.rownames_file)
        except RelabelError as e:
            print("  SKIPPED: {0}".format(e))
            failures += 1

    if not args.apply:
        print("\nDry run: nothing was changed. Rerun with --apply to fix the datasets above.")
    if failures:
        sys.exit("{0} dataset(s) skipped".format(failures))


def relabel_dataset(dataset_id, gear_root, apply, rownames_file=None):
    if not DATASET_ID_PATTERN.fullmatch(dataset_id):
        raise RelabelError("not a dataset ID")

    datasets_dir = gear_root / "www" / "datasets"
    h5ad_path = datasets_dir / "{0}.h5ad".format(dataset_id)
    rds_path = datasets_dir / "{0}.rds".format(dataset_id)
    if not h5ad_path.is_file():
        raise RelabelError("{0} not found".format(h5ad_path))

    if rownames_file:
        rownames = rownames_file.read_text().splitlines()
    elif rds_path.is_file():
        rownames = read_rds_rownames(rds_path)
    else:
        raise RelabelError("{0} not found, so the original gene order is unknown".format(rds_path))

    with h5py.File(h5ad_path, "r") as h5:
        var = read_elem(h5["var"])

    new_var, changed = relabel_var(var, rownames)
    if not changed:
        print("  Genes are already in the RDS order; nothing to do.")
        return

    print("  {0} of {1} genes would be relabelled, e.g.:".format(len(changed), len(var)))
    old_symbols = var["gene_symbol"].astype(str).tolist()
    for position in changed[:EXAMPLES_SHOWN]:
        print("    column {0}: {1} ({2}) -> {3} ({4})".format(
            position, old_symbols[position], var.index[position],
            new_var["gene_symbol"].iloc[position], new_var.index[position]))

    if apply:
        write_var(h5ad_path, new_var)
        print("  Relabelled. Backup: {0}".format(h5ad_path.name + BACKUP_SUFFIX))
        clear_caches(dataset_id, gear_root)

    for analysis_dir in saved_analysis_dirs(dataset_id, gear_root):
        print("  Saved analysis (not changed, has the same problem): {0}".format(analysis_dir))


def read_rds_rownames(rds_path):
    try:
        result = subprocess.run(["Rscript", "-e", R_ROWNAMES, str(rds_path)],
                                capture_output=True, text=True, check=True)
    except (OSError, subprocess.CalledProcessError) as e:
        stderr = getattr(e, "stderr", "") or ""
        raise RelabelError("could not read the RDS row names with Rscript: {0} {1}".format(e, stderr.strip()))
    return result.stdout.splitlines()


def relabel_var(var, rownames):
    """
    Returns (new var, positions whose label changes). The new var has the (ID, gene_symbol)
    pairs of var in the order of rownames; its other columns are unchanged.
    Raises RelabelError if rownames don't hold exactly var's gene symbols.
    """
    if "gene_symbol" not in var.columns:
        raise RelabelError("var has no gene_symbol column")

    symbols = var["gene_symbol"].astype(str).tolist()
    if len(rownames) != len(symbols):
        raise RelabelError("the RDS has {0} genes and the h5ad {1}".format(len(rownames), len(symbols)))
    if len(set(symbols)) != len(symbols):
        raise RelabelError("the h5ad's gene symbols are not unique")
    if set(rownames) != set(symbols):
        only_rds = sorted(set(rownames) - set(symbols))[:EXAMPLES_SHOWN]
        only_h5ad = sorted(set(symbols) - set(rownames))[:EXAMPLES_SHOWN]
        raise RelabelError("the RDS and h5ad gene names differ (only in RDS, e.g. {0}; only in h5ad, e.g. {1})".format(
            only_rds, only_h5ad))

    id_by_symbol = dict(zip(symbols, var.index))
    new_var = var.copy()
    new_var.index = pd.Index([id_by_symbol[symbol] for symbol in rownames], name=var.index.name)
    new_var["gene_symbol"] = rownames

    changed = [position for position, (old, new) in enumerate(zip(symbols, rownames)) if old != new]
    return new_var, changed


def write_var(h5ad_path, new_var):
    """Back up the h5ad, then replace its var table through a copy, so a failure leaves the file as it was."""
    backup_path = h5ad_path.with_name(h5ad_path.name + BACKUP_SUFFIX)
    if backup_path.exists():
        raise RelabelError("{0} already exists; has this dataset been relabelled already?".format(backup_path))
    shutil.copy2(h5ad_path, backup_path)

    temp_path = h5ad_path.with_name(h5ad_path.name + ".relabel.tmp")
    shutil.copy2(h5ad_path, temp_path)
    try:
        with h5py.File(temp_path, "r+") as h5:
            del h5["var"]
            write_elem(h5, "var", new_var)
        temp_path.replace(h5ad_path)
    finally:
        temp_path.unlink(missing_ok=True)


def clear_caches(dataset_id, gear_root):
    dedup_copy = gear_root / "www" / "datasets" / "{0}.dups_removed.h5ad".format(dataset_id)
    if dedup_copy.exists():
        dedup_copy.unlink()
        print("  Deleted {0}".format(dedup_copy.name))

    projections_dir = gear_root / "www" / "projections" / "by_dataset" / dataset_id
    if projections_dir.is_dir():
        # A projection's job status says "complete" and would be reused without its CSV, so it goes too
        job_status_dir = gear_root / "www" / "projections" / "job_status"
        projection_ids = {csv.stem.removesuffix("_pval") for csv in projections_dir.glob("*.csv")}
        for projection_id in projection_ids:
            (job_status_dir / "job_{0}.json".format(projection_id)).unlink(missing_ok=True)
        shutil.rmtree(projections_dir)
        print("  Deleted {0} cached projection(s)".format(len(projection_ids)))


def saved_analysis_dirs(dataset_id, gear_root):
    analyses_dir = gear_root / "www" / "analyses"
    by_dataset = analyses_dir.glob("by_dataset/{0}/*/".format(dataset_id))
    by_user = analyses_dir.glob("by_user/*/{0}/*/".format(dataset_id))
    return sorted(set(by_dataset) | set(by_user))


if __name__ == "__main__":
    main()
