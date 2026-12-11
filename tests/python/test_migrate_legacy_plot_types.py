"""bin/migrate_legacy_plot_types.py: rename legacy plot types in dataset_display (#1380)."""

import importlib.util
from pathlib import Path

import pytest
from gear import plot_types

# Only covers a bin/ script, so CI skips it (see pytest.ini)
pytestmark = pytest.mark.bin_script

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "migrate_legacy_plot_types.py"


@pytest.fixture(scope="module")
def migration():
    spec = importlib.util.spec_from_file_location("migrate_legacy_plot_types", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class FakeCursor:
    """Answers the legacy-plot-type count query with fixed counts and records every statement."""

    def __init__(self, counts):
        self.counts = counts
        self.executed = []

    def execute(self, query, params=None):
        self.executed.append((" ".join(query.split()), tuple(params or ())))

    def fetchall(self):
        return list(self.counts.items())

    def updates(self):
        return [params for query, params in self.executed if query.startswith("UPDATE")]


def test_counts_every_registry_alias(migration):
    cursor = FakeCursor({})
    migration.count_legacy_plot_types(cursor)
    ((query, params),) = cursor.executed
    assert query.startswith("SELECT plot_type, COUNT(*) FROM dataset_display WHERE plot_type IN")
    assert set(params) == set(plot_types.aliases()) == {"tsne", "tsne_dynamic", "tsne_dyna"}


def test_dry_run_reports_but_does_not_write(migration):
    cursor = FakeCursor({"tsne": 3, "tsne_dynamic": 2})
    changes = migration.migrate(cursor)
    assert changes == [("tsne", "tsne_static", 3), ("tsne_dynamic", "tsne/umap_dynamic", 2)]
    assert cursor.updates() == []


def test_apply_renames_each_legacy_plot_type(migration):
    cursor = FakeCursor({"tsne": 3, "tsne_dynamic": 2})
    migration.migrate(cursor, apply=True)
    assert cursor.updates() == [("tsne_static", "tsne"), ("tsne/umap_dynamic", "tsne_dynamic")]
    for query, _params in cursor.executed[1:]:
        assert query == "UPDATE dataset_display SET plot_type = %s WHERE plot_type = %s"


def test_nothing_to_migrate(migration):
    cursor = FakeCursor({})
    assert migration.migrate(cursor, apply=True) == []
    assert cursor.updates() == []
