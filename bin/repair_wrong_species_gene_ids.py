#!/opt/bin/python3

"""
repair_wrong_species_gene_ids.py - Replace other species' Ensembl IDs given to a dataset by MyGene (#1437).

Use it on datasets listed by find_wrong_species_gene_ids.py with mygene_possible "yes". Each gene
with another species' ID is looked up in MyGene again by its gene symbol, now keeping only IDs of
the dataset's species, and only those genes' IDs are replaced. Gene symbols, gene order,
expression values and all other gene IDs stay as they are.

A gene is marked as unmapped ("UNMAPPED_<symbol>") when MyGene has no ID of the right species for
it, or when that ID already belongs to another gene in the dataset.

By default nothing is changed: it reports what would be replaced, with a few examples. With
--apply it also:
  - backs up the h5ad to <dataset_id>.h5ad.pre1437.bak (and refuses to run if that exists)
  - deletes <dataset_id>.dups_removed.h5ad and the dataset's cached projections, which were made
    with the wrong IDs
Saved Single Cell Workbench analyses are separate copies owned by users; they are listed but not
changed.

Talk to the dataset's owner before using --apply.

Usage (from the bin/ directory, which must also hold find_wrong_species_gene_ids.py and
relabel_seurat_gene_order.py):
    ./repair_wrong_species_gene_ids.py <dataset_id> [<dataset_id> ...]            # dry run
    ./repair_wrong_species_gene_ids.py <dataset_id> [<dataset_id> ...] --apply
"""

import argparse
import shutil
import sys
from pathlib import Path

import h5py
import pandas as pd
from anndata.io import read_elem, write_elem

sys.path.insert(0, str(Path(__file__).resolve().parent))
from find_wrong_species_gene_ids import (  # noqa: E402
    GEAR_ROOT,
    GENE_ID_PATTERN,
    could_use_mygene,
    get_datasets,
)
from gear.utils.gene_mapping import ENSEMBL_GENE_PREFIXES, map_gene_symbols_via_mygene  # noqa: E402
from relabel_seurat_gene_order import clear_caches, saved_analysis_dirs  # noqa: E402

BACKUP_SUFFIX = ".pre1437.bak"
UNMAPPED_PREFIX = "UNMAPPED_"
EXAMPLES_SHOWN = 5


class RepairError(Exception):
    """The dataset can't be repaired safely; nothing is changed."""


def is_other_species_id(gene_id: str, taxon_id) -> bool:
    match = GENE_ID_PATTERN.fullmatch(gene_id)
    return bool(match) and match[1] != ENSEMBL_GENE_PREFIXES[str(taxon_id)]


def repair_gene_ids(var: pd.DataFrame, taxon_id, lookup=map_gene_symbols_via_mygene) -> tuple[pd.DataFrame, list[int]]:
    """
    Return (new var, positions whose ID changes). Only other species' IDs are replaced.

    lookup takes (gene symbols, taxon ID) and returns the Ensembl IDs it found, by symbol.
    """
    if "gene_symbol" not in var.columns:
        raise RepairError("var has no gene_symbol column")

    gene_ids = var.index.astype(str).tolist()
    symbols = var["gene_symbol"].astype(str).tolist()
    wrong = [position for position, gene_id in enumerate(gene_ids) if is_other_species_id(gene_id, taxon_id)]
    if not wrong:
        return var, []

    try:
        found = lookup([symbols[position] for position in wrong], taxon_id)
    except Exception as e:
        raise RepairError(f"the MyGene lookup failed: {e}")

    wrong_positions = set(wrong)
    used_ids = {gene_id for position, gene_id in enumerate(gene_ids) if position not in wrong_positions}
    for position in wrong:
        new_id = found.get(symbols[position])
        if not new_id or new_id in used_ids:
            new_id = UNMAPPED_PREFIX + symbols[position]
        gene_ids[position] = new_id
        used_ids.add(new_id)

    new_var = var.copy()
    new_var.index = pd.Index(gene_ids, name=var.index.name)
    return new_var, wrong


def write_var(h5ad_path: Path, new_var: pd.DataFrame) -> None:
    """Back up the h5ad, then replace its var table through a copy, so a failure leaves the file as it was."""
    backup_path = h5ad_path.with_name(h5ad_path.name + BACKUP_SUFFIX)
    if backup_path.exists():
        raise RepairError(f"{backup_path} already exists; has this dataset been repaired already?")
    shutil.copy2(h5ad_path, backup_path)

    temp_path = h5ad_path.with_name(h5ad_path.name + ".repair.tmp")
    shutil.copy2(h5ad_path, temp_path)
    try:
        with h5py.File(temp_path, "r+") as h5:
            del h5["var"]
            write_elem(h5, "var", new_var)
        temp_path.replace(h5ad_path)
    finally:
        temp_path.unlink(missing_ok=True)


def repair_dataset(dataset: dict, gear_root: Path, apply: bool, lookup=map_gene_symbols_via_mygene) -> None:
    """Report the gene IDs to replace in a dataset and, with apply, replace them and clear its caches."""
    dataset_id, taxon_id = dataset["id"], dataset["taxon_id"]
    h5ad_path = gear_root / "www" / "datasets" / f"{dataset_id}.h5ad"
    if not h5ad_path.is_file():
        raise RepairError(f"{h5ad_path} not found")
    if str(taxon_id) not in ENSEMBL_GENE_PREFIXES:
        raise RepairError(f"no known Ensembl prefix for {dataset['organism']}")
    if not could_use_mygene(dataset, gear_root):
        raise RepairError("its gene IDs can't be from MyGene, so they may be right (e.g. a mixed reference)")

    with h5py.File(h5ad_path, "r") as h5:
        # The upload leaves the raw matrix's own gene table as it was in the file, so it should be fine
        if "raw" in h5:
            raw_ids = read_elem(h5["raw/var"]).index.astype(str)
            if any(is_other_species_id(gene_id, taxon_id) for gene_id in raw_ids):
                raise RepairError("the raw matrix also has other species' gene IDs, which this script doesn't repair")
        var = read_elem(h5["var"])

    new_var, changed = repair_gene_ids(var, taxon_id, lookup)
    if not changed:
        print("  No other species' gene IDs; nothing to do.")
        return

    unmapped = sum(new_var.index[position].startswith(UNMAPPED_PREFIX) for position in changed)
    print(f"  {len(changed)} of {len(var)} genes have another species' ID: "
          f"{len(changed) - unmapped} get a {dataset['organism']} ID, {unmapped} become unmapped. For example:")
    for position in changed[:EXAMPLES_SHOWN]:
        print(f"    {var['gene_symbol'].iloc[position]}: {var.index[position]} -> {new_var.index[position]}")

    if apply:
        write_var(h5ad_path, new_var)
        print(f"  Repaired. Backup: {h5ad_path.name}{BACKUP_SUFFIX}")
        clear_caches(dataset_id, gear_root)

    for analysis_dir in saved_analysis_dirs(dataset_id, gear_root):
        print(f"  Saved analysis (not changed, has the same problem): {analysis_dir}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0].strip())
    parser.add_argument("dataset_ids", nargs="+", help="Dataset IDs to check (and repair, with --apply)")
    parser.add_argument("--apply", action="store_true",
                        help="Back up and rewrite the h5ad and clear its caches; the default is a dry run")
    args = parser.parse_args()

    datasets = {dataset["id"]: dataset for dataset in get_datasets(args.dataset_ids)}
    failures = 0
    for dataset_id in args.dataset_ids:
        print(f"=== {dataset_id}")
        try:
            if dataset_id not in datasets:
                raise RepairError("not in the database")
            repair_dataset(datasets[dataset_id], GEAR_ROOT, args.apply)
        except RepairError as e:
            print(f"  SKIPPED: {e}")
            failures += 1

    if not args.apply:
        print("\nDry run: nothing was changed. Rerun with --apply to repair the datasets above.")
    if failures:
        sys.exit(f"{failures} dataset(s) skipped")


if __name__ == "__main__":
    main()
