"""bin/backfill_dataset_assay.py: fill in the assay of datasets saved before gEAR filled it in (#390)."""

import importlib.util
from pathlib import Path

import anndata
import pytest

# Only covers a bin/ script, so CI skips it (see pytest.ini)
pytestmark = pytest.mark.bin_script

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "backfill_dataset_assay.py"


@pytest.fixture(scope="module")
def backfill():
    spec = importlib.util.spec_from_file_location("backfill_dataset_assay", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class FakeCursor:
    """Answers the datasets-without-an-assay query with fixed rows and records every statement."""

    def __init__(self, rows):
        self.rows = rows
        self.executed = []

    def execute(self, query, params=None):
        self.executed.append((" ".join(query.split()), tuple(params or ())))

    def fetchall(self):
        return list(self.rows)

    def updates(self):
        return [(query, params) for query, params in self.executed if query.startswith("UPDATE")]


ROWS = [
    ("D1", "single-cell-rnaseq"),
    ("D2", "bulk-rnaseq"),
    ("D3", "spatial"),
    ("D4", "spatial"),
    ("D5", "gosling"),
    ("D6", "svg-expression"),
]
PLATFORMS = {"D3": "xenium", "D4": None}


def test_plan_fills_in_assay_from_dataset_type_and_spatial_platform(backfill):
    updates, skipped = backfill.plan(FakeCursor(ROWS), platform_of=PLATFORMS.get)
    assert updates == [("D1", "single-cell-rnaseq", "OBI:0002631"),
                       ("D2", "bulk-rnaseq", "OBI:0003090"),
                       ("D3", "spatial", "EFO:0920126")]
    # Datasets with no single assay term are reported, not guessed at
    assert [(dataset_id, dtype) for dataset_id, dtype, _reason in skipped] == [
        ("D4", "spatial"), ("D5", "gosling"), ("D6", "svg-expression")]


def test_only_datasets_without_an_assay_are_selected(backfill):
    cursor = FakeCursor([])
    backfill.plan(cursor, platform_of=PLATFORMS.get)
    ((query, _params),) = cursor.executed
    assert "assay IS NULL OR assay = ''" in query


def test_dry_run_writes_nothing(backfill):
    cursor = FakeCursor(ROWS)
    backfill.backfill(cursor, apply=False, platform_of=PLATFORMS.get)
    assert cursor.updates() == []


def test_apply_updates_each_dataset_unless_an_assay_was_saved_meanwhile(backfill):
    cursor = FakeCursor(ROWS)
    backfill.backfill(cursor, apply=True, platform_of=PLATFORMS.get)
    updates = cursor.updates()
    assert [params for _query, params in updates] == [
        ("OBI:0002631", "D1"), ("OBI:0003090", "D2"), ("EFO:0920126", "D3")]
    assert all("assay IS NULL OR assay = ''" in query for query, _params in updates)


def test_spatial_platform_is_read_from_the_zarr_store(backfill, tmp_path):
    """The spatial handler saves the platform in the table's uns when it writes the Zarr store."""
    store = tmp_path / "D3.zarr"
    anndata.AnnData(uns={"platform": "xenium"}).write_zarr(store / "tables" / "table")
    assert backfill.read_spatial_platform(store) == "xenium"


@pytest.mark.parametrize("make_store", [
    lambda path: None,                                                            # no store
    lambda path: anndata.AnnData().write_zarr(path / "tables" / "table"),         # no platform saved
    lambda path: anndata.AnnData(uns={"platform": ""}).write_zarr(path / "tables" / "table"),
])
def test_unknown_spatial_platform_is_none(backfill, tmp_path, make_store):
    store = tmp_path / "D4.zarr"
    make_store(store)
    assert backfill.read_spatial_platform(store) is None
