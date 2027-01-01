#!/opt/bin/python3

"""
backfill_dataset_assay.py - Fill in the assay of datasets saved before gEAR filled it in (#390).

New uploads get their assay term from the dataset type, or for spatial data from the platform
(see gear.metadata_fields.default_assay). This script does the same for existing datasets with no
assay. The platform of a spatial dataset is read from its Zarr store, where the spatial handler
saves it. Datasets with no single assay term (epigenome track hubs, older dataset types, spatial
stores without a platform) are listed and left alone.

Without --apply it only reports what would change (a dry run). With --apply it updates the
datasets in one transaction.

Usage (from the bin/ directory, so gear.ini and lib/ are found):
    ./backfill_dataset_assay.py            # dry run
    ./backfill_dataset_assay.py --apply
"""

import argparse
import sys
from pathlib import Path

sys.path.append(str(Path(__file__).resolve().parents[1] / "lib"))
import geardb  # noqa: E402
from gear import metadata_fields as mf  # noqa: E402

SPATIAL_DATASETS_DIR = Path(__file__).resolve().parents[1] / "www" / "datasets" / "spatial"

NO_ASSAY = "assay IS NULL OR assay = ''"


def read_spatial_platform(store: Path) -> str | None:
    """The platform (e.g. "xenium") saved in a spatial dataset's Zarr store, or None if there isn't one."""
    # Imported here: zarr comes with the spatial requirements, and only spatial datasets need it
    import zarr

    try:
        # The table's own group, which every store has even when its root has no group metadata
        platform = zarr.open_group(str(store / "tables" / "table"), mode="r")["uns/platform"][()]
    except Exception:
        return None
    platform = str(platform).strip()
    return platform or None


def spatial_platform_of(dataset_id: str) -> str | None:
    return read_spatial_platform(SPATIAL_DATASETS_DIR / f"{dataset_id}.zarr")


def plan(cursor, platform_of=spatial_platform_of) -> tuple[list, list]:
    """
    Work out the assay for each dataset that has none.

    Returns (updates, skipped): updates are (dataset id, dtype, assay term), skipped are
    (dataset id, dtype, reason).
    """
    cursor.execute(f"SELECT id, dtype FROM dataset WHERE ({NO_ASSAY}) ORDER BY id")
    updates, skipped = [], []
    for dataset_id, dtype in cursor.fetchall():
        platform = platform_of(dataset_id) if dtype == "spatial" else None
        assay = mf.default_assay(dtype, platform)
        if assay:
            updates.append((dataset_id, dtype, assay))
        elif dtype == "spatial":
            skipped.append((dataset_id, dtype, "spatial platform not found in the Zarr store"))
        else:
            skipped.append((dataset_id, dtype, "no single assay term for this dataset type"))
    return updates, skipped


def backfill(cursor, apply: bool = False, platform_of=spatial_platform_of) -> tuple[list, list]:
    """
    Fill in the assays from plan(). Nothing is written unless apply is True. A dataset that got an
    assay in the meantime is left as it is. The caller commits.
    """
    updates, skipped = plan(cursor, platform_of)
    if apply:
        for dataset_id, _dtype, assay in updates:
            cursor.execute(f"UPDATE dataset SET assay = %s WHERE id = %s AND ({NO_ASSAY})", (assay, dataset_id))
    return updates, skipped


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0].strip())
    parser.add_argument("--apply", action="store_true", help="Update the datasets (default: dry run, report only)")
    args = parser.parse_args()

    cnx = geardb.Connection()
    cursor = cnx.get_cursor()
    try:
        updates, skipped = backfill(cursor, apply=args.apply)
        if args.apply:
            cnx.commit()
    finally:
        cursor.close()
        cnx.close()

    if not updates and not skipped:
        print("Every dataset already has an assay. Nothing to do.")
        return

    counts = {}
    for _dataset_id, dtype, assay in updates:
        counts[(dtype, assay)] = counts.get((dtype, assay), 0) + 1
    verb = "Set" if args.apply else "Would set"
    for (dtype, assay), count in sorted(counts.items()):
        print(f"{verb} assay {assay} on {count} {dtype} dataset(s)")

    if skipped:
        print(f"\nLeft {len(skipped)} dataset(s) without an assay:")
        for dataset_id, dtype, reason in skipped:
            print(f"  {dataset_id} ({dtype}): {reason}")

    if not args.apply:
        print("\nDry run only. Run again with --apply to update the database.")


if __name__ == "__main__":
    main()
