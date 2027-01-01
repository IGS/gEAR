#!/opt/bin/python3

"""
migrate_legacy_plot_types.py - Rename legacy plot types in dataset_display to their current names (#1380).

Older displays were saved with plot type names that have since been renamed, such as "tsne" (now
"tsne_static") and "tsne_dynamic" (now "tsne/umap_dynamic"). The plot-type registry
(www/plot_types.json) lists these as aliases, and the code still accepts them. This script rewrites
the stored values, so the database only holds current names.

Without --apply it only reports what would change (a dry run). With --apply it updates every
matching row in one transaction.

Usage (from the bin/ directory, so gear.ini and lib/ are found):
    ./migrate_legacy_plot_types.py            # dry run
    ./migrate_legacy_plot_types.py --apply
"""

import argparse
import sys
from pathlib import Path

sys.path.append(str(Path(__file__).resolve().parents[1] / "lib"))
import geardb  # noqa: E402
from gear import plot_types  # noqa: E402


def count_legacy_plot_types(cursor) -> dict[str, int]:
    """Return {legacy plot type: number of displays} for every alias found in dataset_display."""
    legacy = list(plot_types.aliases())
    placeholders = ", ".join(["%s"] * len(legacy))
    cursor.execute(
        f"SELECT plot_type, COUNT(*) FROM dataset_display WHERE plot_type IN ({placeholders}) GROUP BY plot_type",
        legacy,
    )
    return {plot_type: count for plot_type, count in cursor.fetchall()}


def migrate(cursor, apply: bool = False) -> list[tuple[str, str, int]]:
    """Rename legacy plot types. Returns (old name, new name, number of displays) for each one found.

    Nothing is written unless apply is True. The caller commits.
    """
    changes = []
    for legacy, count in sorted(count_legacy_plot_types(cursor).items()):
        current = plot_types.normalize(legacy)
        changes.append((legacy, current, count))
        if apply:
            cursor.execute("UPDATE dataset_display SET plot_type = %s WHERE plot_type = %s", (current, legacy))
    return changes


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0].strip())
    parser.add_argument("--apply", action="store_true", help="Update the rows (default: dry run, report only)")
    args = parser.parse_args()

    cnx = geardb.Connection()
    cursor = cnx.get_cursor()
    try:
        changes = migrate(cursor, apply=args.apply)
        if args.apply:
            cnx.commit()
    finally:
        cursor.close()
        cnx.close()

    if not changes:
        print("No displays use a legacy plot type. Nothing to do.")
        return
    verb = "Renamed" if args.apply else "Would rename"
    for legacy, current, count in changes:
        print(f"{verb} {count} display(s): '{legacy}' -> '{current}'")
    if not args.apply:
        print("Dry run only. Run again with --apply to update the database.")


if __name__ == "__main__":
    main()
