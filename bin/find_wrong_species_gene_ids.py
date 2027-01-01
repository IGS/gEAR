#!/opt/bin/python3

"""
find_wrong_species_gene_ids.py - List datasets whose genes have another species' Ensembl IDs.

Until the hotfix in #1437, genes mapped through MyGene could be given another species' ID, since
MyGene lists several species' IDs under one gene (mouse Xkr4 was given a flycatcher ID). This hit
Seurat (RDS) uploads most, where MyGene mapped every gene, but also H5AD uploads indexed on gene
symbols, where it mapped the genes missing from gEAR's gene table.

Each dataset's gene IDs are compared with the Ensembl prefix of its organism
(gear.utils.gene_mapping.ENSEMBL_GENE_PREFIXES). Datasets of other organisms can't be checked and
are counted at the end.

By default only datasets that could have been mapped through MyGene are checked: those added since
gEAR began using it (2026-05-21), from an RDS or H5AD file. A kept archive or Excel file means the
dataset was uploaded in another format, which never uses MyGene. Spatial datasets (Zarr stores)
never do either. Use --all, or give dataset IDs, to check other H5AD datasets too.

This script only reads: it changes no files and no database rows. The affected datasets are
printed as a tab-separated table, possible MyGene cases first, and a summary goes to stderr.
Columns that need explaining:
    mygene_possible "no" for a dataset that is only checked because of --all or its ID was given.
                    Its IDs are from somewhere else, such as a mixed human and mouse reference,
                    and may be right as they are.
    percent         share of all the dataset's genes that have another species' ID
    prefixes        those IDs by prefix, e.g. ENSMPUG:1550. Several unrelated species point to
                    MyGene. A single species suggests a mixed reference or, when it covers nearly
                    every gene, a dataset registered under the wrong organism.
    rds             whether the dataset's Seurat file is kept in www/datasets
    fixed_1421      whether bin/relabel_seurat_gene_order.py has rewritten the dataset
    saved_analyses  Single Cell Workbench analyses, which are copies with the same gene IDs

Usage (from the bin/ directory, so gear.ini and lib/ are found):
    ./find_wrong_species_gene_ids.py > affected.tsv         # datasets that could be affected
    ./find_wrong_species_gene_ids.py --all > affected.tsv   # every H5AD dataset
    ./find_wrong_species_gene_ids.py <dataset_id> [<dataset_id> ...]
"""

import argparse
import csv
import datetime
import re
import sys
import warnings
from collections import Counter
from pathlib import Path

GEAR_ROOT = Path(__file__).resolve().parents[1]
sys.path.append(str(GEAR_ROOT / "lib"))
import geardb  # noqa: E402
from gear.utils.gene_mapping import ENSEMBL_GENE_PREFIXES  # noqa: E402

# A gene ID as Ensembl lists it, with or without a version suffix. Flies and worms keep the IDs of
# FlyBase (FBgn) and WormBase (WBGene). Gene symbols and placeholders ("Fake0") don't match.
GENE_ID_PATTERN = re.compile(r"(ENS[A-Z]*G|FBgn|WBGene)\d+(\.\d+)?")

# The day the Seurat uploader, the first code to use MyGene, was added
MYGENE_FIRST_USED = datetime.date(2026, 5, 21)

# Original files kept for uploads in formats that are never mapped through MyGene
OTHER_FORMAT_EXTENSIONS = ("tar.gz", "tar", "zip", "xlsx")

DATASET_QUERY = """
    SELECT d.id, d.title, d.date_added, o.label AS organism, o.taxon_id, u.user_name, u.email,
           d.marked_for_removal
      FROM dataset d
      JOIN organism o ON o.id = d.organism_id
      JOIN guser u ON u.id = d.owner_id
     ORDER BY d.id
"""

COLUMNS = ["dataset_id", "title", "owner", "owner_email", "date_added", "organism", "genes", "wrong_ids",
           "percent", "prefixes", "mygene_possible", "rds", "fixed_1421", "saved_analyses"]


def could_use_mygene(dataset: dict, gear_root: Path) -> bool:
    """True unless the dataset is older than gEAR's use of MyGene or was uploaded in a format that never uses it."""
    date_added = dataset["date_added"]
    if date_added and date_added.date() < MYGENE_FIRST_USED:
        return False
    datasets_dir = gear_root / "www" / "datasets"
    return not any((datasets_dir / f"{dataset['id']}.{extension}").exists() for extension in OTHER_FORMAT_EXTENSIONS)


def count_other_species_ids(gene_ids, taxon_id) -> Counter:
    """Count the gene IDs that belong to another species than taxon_id, by ID prefix."""
    expected_prefix = ENSEMBL_GENE_PREFIXES[str(taxon_id)]
    matches = (GENE_ID_PATTERN.fullmatch(str(gene_id)) for gene_id in gene_ids)
    prefixes = Counter(match[1] for match in matches if match)
    del prefixes[expected_prefix]
    return prefixes


def read_gene_ids(h5ad_path: Path) -> list[str]:
    """Read a dataset's gene IDs without loading its expression matrix."""
    import anndata

    adata = anndata.read_h5ad(h5ad_path, backed="r")
    try:
        return adata.var_names.astype(str).tolist()
    finally:
        adata.file.close()


def count_saved_analyses(dataset_id: str, gear_root: Path) -> int:
    analyses_dir = gear_root / "www" / "analyses"
    return len([*analyses_dir.glob(f"by_dataset/{dataset_id}/*/"), *analyses_dir.glob(f"by_user/*/{dataset_id}/*/")])


def check_dataset(dataset: dict, gear_root: Path) -> dict | None:
    """Return the report row for a dataset, or None when it has no other species' IDs."""
    h5ad_path = gear_root / "www" / "datasets" / f"{dataset['id']}.h5ad"
    gene_ids = read_gene_ids(h5ad_path)
    prefixes = count_other_species_ids(gene_ids, dataset["taxon_id"])
    if not prefixes:
        return None

    wrong_ids = prefixes.total()
    return {
        "dataset_id": dataset["id"],
        "title": dataset["title"],
        "owner": dataset["user_name"],
        "owner_email": dataset["email"],
        "date_added": dataset["date_added"],
        "organism": dataset["organism"],
        "genes": len(gene_ids),
        "wrong_ids": wrong_ids,
        "percent": round(100 * wrong_ids / len(gene_ids), 1),
        "prefixes": ", ".join(f"{prefix}:{count}" for prefix, count in prefixes.most_common()),
        "mygene_possible": "yes" if could_use_mygene(dataset, gear_root) else "no",
        "rds": "yes" if h5ad_path.with_suffix(".rds").exists() else "no",
        "fixed_1421": "yes" if h5ad_path.with_name(h5ad_path.name + ".pre1421.bak").exists() else "no",
        "saved_analyses": count_saved_analyses(dataset["id"], gear_root),
    }


def find_affected(datasets: list[dict], gear_root: Path) -> tuple[list[dict], int, Counter, list[tuple[str, str]]]:
    """
    Check every dataset that has an H5AD file.

    Returns (affected, checked, unchecked, unreadable): the report rows (possible MyGene cases
    first, then by percent), how many datasets were checked, how many weren't for each organism with
    no known prefix, and the (dataset ID, error) of files that could not be read.
    """
    affected, unreadable = [], []
    unchecked = Counter()
    checked = 0
    for dataset in datasets:
        if not (gear_root / "www" / "datasets" / f"{dataset['id']}.h5ad").is_file():
            continue
        if str(dataset["taxon_id"]) not in ENSEMBL_GENE_PREFIXES:
            unchecked[dataset["organism"]] += 1
            continue
        try:
            row = check_dataset(dataset, gear_root)
        except Exception as e:
            unreadable.append((dataset["id"], str(e).splitlines()[0] if str(e) else type(e).__name__))
            continue
        checked += 1
        if row:
            affected.append(row)
    affected.sort(key=lambda row: (row["mygene_possible"] == "yes", row["percent"]), reverse=True)
    return affected, checked, unchecked, unreadable


def get_datasets(dataset_ids: list[str]) -> list[dict]:
    """Datasets to check: the given ones, or all that aren't marked for removal."""
    cnx = geardb.Connection()
    cursor = cnx.get_cursor(use_dict=True)
    try:
        cursor.execute(DATASET_QUERY)
        datasets = cursor.fetchall()
    finally:
        cursor.close()
        cnx.close()

    if dataset_ids:
        return [dataset for dataset in datasets if dataset["id"] in dataset_ids]
    return [dataset for dataset in datasets if not dataset["marked_for_removal"]]


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0].strip())
    parser.add_argument("dataset_ids", nargs="*",
                        help="Dataset IDs to check (default: every dataset that could have been mapped through MyGene)")
    parser.add_argument("--all", action="store_true", help="Check every H5AD dataset")
    args = parser.parse_args()

    # Old H5AD files set off format warnings that would bury the summary
    warnings.filterwarnings("ignore")

    datasets = get_datasets(args.dataset_ids)
    if not args.all and not args.dataset_ids:
        datasets = [dataset for dataset in datasets if could_use_mygene(dataset, GEAR_ROOT)]
    affected, checked, unchecked, unreadable = find_affected(datasets, GEAR_ROOT)

    writer = csv.DictWriter(sys.stdout, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(affected)

    possible = sum(row["mygene_possible"] == "yes" for row in affected)
    print(f"\n{checked} dataset(s) checked, {len(affected)} with another species' gene IDs; "
          f"{possible} of them could be from MyGene.", file=sys.stderr)
    for organism, count in unchecked.most_common():
        print(f"Not checked: {count} {organism} dataset(s), no known Ensembl prefix.", file=sys.stderr)
    for dataset_id, error in unreadable:
        print(f"Could not read {dataset_id}: {error}", file=sys.stderr)

    found_ids = {dataset["id"] for dataset in datasets}
    for dataset_id in args.dataset_ids:
        if dataset_id not in found_ids:
            print(f"Not in the database: {dataset_id}", file=sys.stderr)
        elif not (GEAR_ROOT / "www" / "datasets" / f"{dataset_id}.h5ad").is_file():
            print(f"No H5AD file: {dataset_id}", file=sys.stderr)


if __name__ == "__main__":
    main()
