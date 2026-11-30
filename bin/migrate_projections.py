#!/usr/bin/env python3
"""
migrate_projections.py - Move saved projections to www/cache/projections and clean them up (#1143).

Run once on each server, with the projectR consumers stopped, after pulling the code that reads
from www/cache/projections:

    sudo systemctl stop gear-consumers.target
    python3 bin/migrate_projections.py --dry-run     # report only; changes nothing
    python3 bin/migrate_projections.py
    sudo systemctl start gear-consumers.target

It is safe to run again: each step skips what is already done.

1. Move: each folder in www/projections (by_dataset, job_status, chunk_outputs, ...) moves into
   www/cache/projections. www/projections is then replaced by a symlink to cache/projections,
   so old absolute paths still work. Nothing is moved if a folder already exists in the new
   place with something in it.
2. by_genecart: nothing reads it, so it is saved to by_genecart-backup-<date>.tar.gz in the new
   folder (as symlinks, not copies of the CSVs) and deleted.
3. Clean each by_dataset/<dataset_id>/projections.json:
   - "cart.<id>" keys merge into "<id>"; "is_pca" becomes "algorithm"; a missing "zscore" becomes false.
   - Each gene list, algorithm and z-score choice keeps one entry. Among entries whose CSV exists,
     it keeps the one with the ID the Projection Tool derives today, else the newest CSV.
     Entries with no CSV are dropped: those runs failed or their output was deleted.
   - CSVs (and _pval.csv files) that no kept entry points to are deleted. A projection can be
     rerun to make them again.
   A registry that can't be read is reported and left alone, with its CSVs.
"""

import argparse
import shutil
import sys
import tarfile
from collections import Counter, defaultdict
from contextlib import nullcontext
from datetime import date
from pathlib import Path

LIB_PATH = Path(__file__).resolve().parents[1] / "lib"
sys.path.insert(0, str(LIB_PATH))

from gear.projection_registry import (  # noqa: E402
    LEGACY_KEY_PREFIX,
    PROJECTIONS_SUBDIR,
    REGISTRY_NAME,
    locked_registry,
    normalize_config,
    projection_id,
    read_registry,
    write_registry,
)

DEFAULT_WWW = Path(__file__).resolve().parents[1] / "www"

# Leftovers in www/projections that are not projections and don't need moving
IGNORED_NAMES = {".gitignore", ".DS_Store"}


class Report:
    """Counts of what was (or, in a dry run, would be) changed, plus a line per change."""

    def __init__(self, dry_run):
        self.dry_run = dry_run
        self.counts = Counter()
        self.lines = []

    def add(self, count_name, line=None, amount=1):
        self.counts[count_name] += amount
        if line:
            self.lines.append(line)


def is_empty_dir(path):
    return path.is_dir() and not any(path.iterdir())


# ---------------------------------------------------------------- 1. move

def move_to_cache(www, report):
    """
    Move www/projections into www/cache/projections and leave a symlink behind.
    Returns the folder holding the projections now (the old one in a dry run).
    """
    old = www / "projections"
    new = www / PROJECTIONS_SUBDIR

    if old.is_symlink() or not old.exists():
        return new

    to_move = [child for child in sorted(old.iterdir()) if child.name not in IGNORED_NAMES]
    conflicts = [child.name for child in to_move
                 if (new / child.name).exists() and not is_empty_dir(new / child.name)]
    if conflicts:
        sys.exit(f"Not moving anything: {', '.join(conflicts)} already exist in {new} with files in them. "
                 "Merge or remove them by hand, then run this again.")

    for child in to_move:
        report.add("folders moved", f"MOVE      {child} -> {new / child.name}")
    report.add("compatibility symlinks", f"SYMLINK   {old} -> cache/projections")
    if report.dry_run:
        return old

    new.mkdir(parents=True, exist_ok=True)
    for child in to_move:
        target = new / child.name
        if is_empty_dir(target):
            target.rmdir()
        child.rename(target)

    for leftover in old.iterdir():
        leftover.unlink()
    old.rmdir()
    old.symlink_to(Path("cache", "projections"))
    new.chmod(0o777)
    return new


# ---------------------------------------------------------------- 2. by_genecart

def remove_by_genecart(root, report):
    by_genecart = root / "by_genecart"
    if not by_genecart.is_dir():
        return

    links = sum(1 for path in by_genecart.rglob("*") if path.is_symlink())
    backup = root / f"by_genecart-backup-{date.today():%Y%m%d}.tar.gz"
    report.add("by_genecart folders removed", f"BACKUP    {by_genecart} ({links} symlinks) -> {backup}")
    if report.dry_run:
        return

    # tarfile stores symlinks as links, so the backup stays small
    with tarfile.open(backup, "w:gz") as tar:
        tar.add(by_genecart, arcname="by_genecart")
    shutil.rmtree(by_genecart)


# ---------------------------------------------------------------- 3. registries

def keep_one(dataset_dir, dataset_id, cart_id, algorithm, zscore, entries):
    """The entry to keep from entries with the same options, or None if none has a CSV."""
    with_csv = [entry for entry in entries
                if entry.get("uuid") and (dataset_dir / f"{entry['uuid']}.csv").is_file()]
    if not with_csv:
        return None
    expected = projection_id(dataset_id, cart_id, algorithm, zscore)
    for entry in with_csv:
        if entry["uuid"] == expected:
            return entry
    return max(with_csv, key=lambda entry: (dataset_dir / f"{entry['uuid']}.csv").stat().st_mtime)


def clean_registry(content, dataset_dir, report):
    """Return the cleaned registry for one dataset, and the projection IDs it keeps."""
    dataset_id = dataset_dir.name

    # Group every entry by its options, with legacy keys under the current one
    groups = defaultdict(list)
    for key, configs in content.items():
        cart_id = key[len(LEGACY_KEY_PREFIX):] if key.startswith(LEGACY_KEY_PREFIX) else key
        if key != cart_id:
            report.add("legacy keys merged", f"KEY       {dataset_id}: {key} -> {cart_id}")
        for config in configs:
            if "is_pca" in config or "zscore" not in config:
                report.add("old-format entries updated")
            config = normalize_config(dict(config))
            config.pop("is_pca", None)
            groups[(cart_id, config.get("algorithm"), config["zscore"])].append(config)

    cleaned = defaultdict(list)
    kept_ids = set()
    for (cart_id, algorithm, zscore), entries in groups.items():
        keep = keep_one(dataset_dir, dataset_id, cart_id, algorithm, zscore, entries)
        dropped = [entry for entry in entries if entry is not keep]
        if keep is None:
            report.add("entries without a CSV dropped",
                       f"NO CSV    {dataset_id} / {cart_id} / {algorithm} / zscore={zscore}: "
                       f"{', '.join(str(entry.get('uuid')) for entry in entries)}", amount=len(entries))
            continue
        if dropped:
            report.add("duplicate entries dropped",
                       f"DUPLICATE {dataset_id} / {cart_id} / {algorithm} / zscore={zscore}: keep {keep['uuid']}, "
                       f"drop {', '.join(str(entry.get('uuid')) for entry in dropped)}", amount=len(dropped))
        cleaned[cart_id].append(keep)
        kept_ids.add(keep["uuid"])

    return dict(cleaned), kept_ids


def unused_csvs(dataset_dir, kept_ids):
    """CSVs (and _pval.csv files) in the dataset's folder that no kept entry points to."""
    for path in sorted(dataset_dir.glob("*.csv")):
        run_id = path.name[:-len("_pval.csv")] if path.name.endswith("_pval.csv") else path.stem
        if run_id not in kept_ids:
            yield path


def clean_registries(root, report):
    by_dataset = root / "by_dataset"
    if not by_dataset.is_dir():
        return

    for dataset_dir in sorted(path for path in by_dataset.iterdir() if path.is_dir()):
        registry_path = dataset_dir / REGISTRY_NAME
        if not registry_path.is_file():
            continue

        # A dry run only reads, so it doesn't create lock files either
        with nullcontext() if report.dry_run else locked_registry(registry_path):
            try:
                content = read_registry(registry_path)
            except ValueError as err:
                report.add("unreadable registries left alone", f"UNREADABLE {registry_path}: {err}")
                continue

            report.add("registries checked")
            cleaned, kept_ids = clean_registry(content, dataset_dir, report)
            if cleaned != content:
                report.add("registries rewritten")
                if not report.dry_run:
                    write_registry(cleaned, registry_path)

            for path in unused_csvs(dataset_dir, kept_ids):
                size = path.stat().st_size
                report.add("unused CSVs deleted", f"DELETE    {path} ({size} bytes)")
                report.add("_bytes", amount=size)
                if not report.dry_run:
                    path.unlink()


# ----------------------------------------------------------------

def migrate(www, dry_run=False):
    report = Report(dry_run)
    root = move_to_cache(Path(www), report)
    remove_by_genecart(root, report)
    clean_registries(root, report)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--www", type=Path, default=DEFAULT_WWW,
                        help=f"The gEAR web root (default: {DEFAULT_WWW})")
    parser.add_argument("--dry-run", action="store_true", help="Report what would change, and change nothing")
    parser.add_argument("--details", action="store_true", help="List each change, not just the counts")
    args = parser.parse_args()

    report = migrate(args.www, dry_run=args.dry_run)

    print(f"{'Dry run: nothing was changed' if args.dry_run else 'Done'} ({args.www})\n")
    if not report.counts:
        print("  Nothing to do.")
    for name in sorted(report.counts):
        if not name.startswith("_"):
            print(f"  {name}: {report.counts[name]}")
    if report.counts["_bytes"]:
        print(f"  space freed: {report.counts['_bytes'] / 1024 / 1024:.1f} MB")
    if args.details:
        print()
        for line in report.lines:
            print(f"  {line}")


if __name__ == "__main__":
    main()
