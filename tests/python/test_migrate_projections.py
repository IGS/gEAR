"""bin/migrate_projections.py: moving saved projections to www/cache/projections and cleaning them up (#1143)."""

import importlib.util
import json
import os
import stat
import tarfile
from pathlib import Path

import pytest
from gear.projection_registry import projection_id

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "migrate_projections.py"
spec = importlib.util.spec_from_file_location("migrate_projections", SCRIPT)
migrate_projections = importlib.util.module_from_spec(spec)
spec.loader.exec_module(migrate_projections)

DS = "DS1"
NEW_ID = projection_id(DS, "GC1", "nmf", False)    # the ID the Projection Tool derives today


def write_registry(dataset_dir, content):
    dataset_dir.mkdir(parents=True, exist_ok=True)
    (dataset_dir / "projections.json").write_text(json.dumps(content))


def touch_csv(dataset_dir, name, age=0):
    path = dataset_dir / name
    path.write_text("x")
    if age:
        old = path.stat().st_mtime - age
        os.utime(path, (old, old))
    return path


def snapshot(root):
    """Every path under root, with file contents and symlink targets."""
    result = {}
    for path in sorted(root.rglob("*")):
        rel = str(path.relative_to(root))
        if path.is_symlink():
            result[rel] = ("link", os.readlink(path))
        elif path.is_file():
            result[rel] = ("file", path.read_bytes())
        else:
            result[rel] = ("dir",)
    return result


@pytest.fixture
def www(tmp_path):
    """An old layout: www/projections with a dataset registry, by_genecart links and job folders."""
    www = tmp_path / "www"
    old = www / "projections"
    dataset_dir = old / "by_dataset" / DS
    write_registry(dataset_dir, {"GC1": [{"uuid": NEW_ID, "algorithm": "nmf", "zscore": False}]})
    touch_csv(dataset_dir, f"{NEW_ID}.csv")
    (old / "job_status").mkdir()
    (old / "job_status" / "job_x.json").write_text("{}")
    (old / "chunk_outputs").mkdir()
    (old / "by_genecart" / "GC1").mkdir(parents=True)
    (old / "by_genecart" / "GC1" / f"{NEW_ID}.csv").symlink_to(f"/var/www/projections/by_dataset/{DS}/{NEW_ID}.csv")
    (old / ".gitignore").write_text("*\n!.gitignore\n")
    # git pull has already created the new folder for its own .gitignore
    (www / "cache" / "projections").mkdir(parents=True)
    (www / "cache" / "projections" / ".gitignore").write_text("*\n!.gitignore\n")
    return www


def new_root(www):
    return www / "cache" / "projections"


class TestMove:
    def test_folders_move_and_a_symlink_is_left(self, www):
        migrate_projections.migrate(www)
        root = new_root(www)
        assert (www / "projections").is_symlink()
        assert os.readlink(www / "projections") == "cache/projections"
        assert sorted(p.name for p in root.iterdir() if not p.name.startswith("by_genecart-backup")) == [
            ".gitignore", "by_dataset", "chunk_outputs", "job_status"]
        assert (root / "job_status" / "job_x.json").read_text() == "{}"
        # Old absolute paths still resolve through the symlink
        assert (www / "projections" / "by_dataset" / DS / f"{NEW_ID}.csv").is_file()
        assert stat.S_IMODE(root.stat().st_mode) == 0o777

    def test_by_genecart_is_backed_up_then_removed(self, www):
        migrate_projections.migrate(www)
        root = new_root(www)
        assert not (root / "by_genecart").exists()
        [backup] = root.glob("by_genecart-backup-*.tar.gz")
        with tarfile.open(backup) as tar:
            member = tar.getmember(f"by_genecart/GC1/{NEW_ID}.csv")
            assert member.issym() and member.linkname.endswith(f"{DS}/{NEW_ID}.csv")

    def test_second_run_changes_nothing(self, www):
        migrate_projections.migrate(www)
        before = snapshot(www)
        report = migrate_projections.migrate(www)
        assert snapshot(www) == before
        assert report.counts["folders moved"] == 0 and report.counts["registries rewritten"] == 0

    def test_existing_files_in_the_new_place_stop_the_move(self, www):
        (new_root(www) / "by_dataset" / "DS9").mkdir(parents=True)
        before = snapshot(www)
        with pytest.raises(SystemExit, match="by_dataset already exist"):
            migrate_projections.migrate(www)
        assert snapshot(www) == before

    def test_site_without_projections_gets_no_symlink(self, tmp_path):
        www = tmp_path / "www"
        www.mkdir()
        report = migrate_projections.migrate(www)
        assert not (www / "projections").exists()
        assert not report.counts

    def test_dry_run_changes_nothing(self, www):
        dataset_dir = www / "projections" / "by_dataset" / DS
        touch_csv(dataset_dir, "stray.csv")
        before = snapshot(www)
        report = migrate_projections.migrate(www, dry_run=True)
        assert snapshot(www) == before
        assert report.counts["folders moved"] == 4
        assert report.counts["by_genecart folders removed"] == 1
        assert report.counts["unused CSVs deleted"] == 1


class TestCleanRegistries:
    def run(self, www, content, csvs):
        dataset_dir = www / "projections" / "by_dataset" / DS
        write_registry(dataset_dir, content)
        for name, age in csvs.items():
            touch_csv(dataset_dir, name, age)
        report = migrate_projections.migrate(www)
        dataset_dir = new_root(www) / "by_dataset" / DS
        return report, json.loads((dataset_dir / "projections.json").read_text()), dataset_dir

    def uuids(self, registry):
        return {cart: [entry["uuid"] for entry in entries] for cart, entries in registry.items()}

    def test_repeated_entry_is_dropped(self, www):
        entry = {"uuid": NEW_ID, "algorithm": "nmf", "zscore": False}
        report, registry, _ = self.run(www, {"GC1": [entry, entry, entry]}, {f"{NEW_ID}.csv": 0})
        assert self.uuids(registry) == {"GC1": [NEW_ID]}
        assert report.counts["duplicate entries dropped"] == 2

    def test_the_current_id_is_kept_over_a_newer_old_id(self, www):
        content = {"GC1": [{"uuid": "OLD", "algorithm": "nmf", "zscore": False},
                           {"uuid": NEW_ID, "algorithm": "nmf", "zscore": False}]}
        _, registry, dataset_dir = self.run(www, content, {"OLD.csv": 0, f"{NEW_ID}.csv": 100, "OLD_pval.csv": 0})
        assert self.uuids(registry) == {"GC1": [NEW_ID]}
        assert sorted(p.name for p in dataset_dir.glob("*.csv")) == [f"{NEW_ID}.csv"]

    def test_without_the_current_id_the_newest_csv_is_kept(self, www):
        content = {"GC2": [{"uuid": "A", "algorithm": "pca", "zscore": True},
                           {"uuid": "B", "algorithm": "pca", "zscore": True}]}
        _, registry, dataset_dir = self.run(www, content, {"A.csv": 0, "B.csv": 500})
        assert self.uuids(registry) == {"GC2": ["A"]}
        assert not (dataset_dir / "B.csv").exists()

    def test_entry_without_a_csv_is_dropped(self, www):
        content = {"GC1": [{"uuid": NEW_ID, "algorithm": "nmf", "zscore": False}],
                   "GC3": [{"uuid": "GONE", "algorithm": "nmf", "zscore": False}]}
        report, registry, _ = self.run(www, content, {f"{NEW_ID}.csv": 0})
        assert self.uuids(registry) == {"GC1": [NEW_ID]}
        assert report.counts["entries without a CSV dropped"] == 1

    def test_old_formats_are_updated(self, www):
        content = {"GC1": [{"uuid": NEW_ID, "algorithm": "nmf", "zscore": False}],
                   "cart.GC4": [{"uuid": "P", "is_pca": 1}]}
        _, registry, _ = self.run(www, content, {f"{NEW_ID}.csv": 0, "P.csv": 0})
        assert registry["GC4"] == [{"uuid": "P", "algorithm": "pca", "zscore": False}]
        assert "cart.GC4" not in registry

    def test_kept_runs_keep_their_pval_files(self, www):
        content = {"GC1": [{"uuid": NEW_ID, "algorithm": "nmf", "zscore": False}]}
        _, _, dataset_dir = self.run(www, content, {f"{NEW_ID}.csv": 0, f"{NEW_ID}_pval.csv": 0, "stray.csv": 0})
        assert sorted(p.name for p in dataset_dir.glob("*.csv")) == [f"{NEW_ID}.csv", f"{NEW_ID}_pval.csv"]

    def test_unreadable_registry_and_its_csvs_are_left_alone(self, www):
        dataset_dir = www / "projections" / "by_dataset" / "DS2"
        dataset_dir.mkdir(parents=True)
        (dataset_dir / "projections.json").write_text('{"GC1": [')
        touch_csv(dataset_dir, "P.csv")
        report = migrate_projections.migrate(www)
        moved = new_root(www) / "by_dataset" / "DS2"
        assert (moved / "projections.json").read_text() == '{"GC1": ['
        assert (moved / "P.csv").is_file()
        assert report.counts["unreadable registries left alone"] == 1
