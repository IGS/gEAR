"""bin/repair_wrong_species_gene_ids.py: replace other species' gene IDs given to a dataset by MyGene (#1437)."""

import datetime
import importlib.util
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import pytest

# Only covers a bin/ script, so CI skips it (see pytest.ini)
pytestmark = pytest.mark.bin_script

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "repair_wrong_species_gene_ids.py"

# Symbol, ID in the dataset, ID after the repair
GENES = [
    ("Sox17", "ENSMUSG00000025902", "ENSMUSG00000025902"),     # right already
    ("Xkr4", "ENSFALG00000027258", "ENSMUSG00000051951"),      # flycatcher
    ("Gm1992", "Fake0", "Fake0"),                              # placeholder from the upload
    ("Rp1", "ENSMPUG00000010497", "UNMAPPED_Rp1"),             # ferret, and MyGene has no mouse ID
    ("Sox17-alias", "ENSMSIG00000023511", "UNMAPPED_Sox17-alias"),  # its mouse ID is Sox17's
]
MYGENE = {"Xkr4": "ENSMUSG00000051951", "Sox17-alias": "ENSMUSG00000025902"}


def fake_lookup(symbols, taxon_id):
    return {symbol: MYGENE[symbol] for symbol in symbols if symbol in MYGENE}


@pytest.fixture(scope="module")
def repair():
    spec = importlib.util.spec_from_file_location("repair_wrong_species_gene_ids", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def gear_root(tmp_path):
    """A gEAR tree with one affected dataset, a de-duplicated copy and a cached projection."""
    datasets = tmp_path / "www" / "datasets"
    datasets.mkdir(parents=True)
    var = pd.DataFrame({"gene_symbol": [gene[0] for gene in GENES], "highly_variable": [True, False, True, False, True]},
                       index=[gene[1] for gene in GENES])
    X = np.arange(10, dtype=np.float32).reshape(2, 5)
    anndata.AnnData(X=X, var=var, layers={"counts": X * 2}).write_h5ad(datasets / "DS1.h5ad")
    (datasets / "DS1.dups_removed.h5ad").write_bytes(b"stale copy")
    projections = tmp_path / "www" / "projections" / "by_dataset" / "DS1"
    projections.mkdir(parents=True)
    (projections / "P1.csv").write_text("x")
    return tmp_path


@pytest.fixture
def dataset():
    return {"id": "DS1", "organism": "Mouse", "taxon_id": 10090, "date_added": datetime.datetime(2026, 12, 10)}


def test_only_other_species_ids_are_replaced(repair, gear_root, dataset):
    """Wrong IDs are replaced or marked unmapped; other IDs, symbols, order, columns and values don't change."""
    path = gear_root / "www" / "datasets" / "DS1.h5ad"
    before = anndata.read_h5ad(path)
    repair.repair_dataset(dataset, gear_root, apply=True, lookup=fake_lookup)
    after = anndata.read_h5ad(path)

    assert after.var_names.tolist() == [gene[2] for gene in GENES]
    pd.testing.assert_frame_equal(after.var.reset_index(drop=True), before.var.reset_index(drop=True))
    assert (after.X == before.X).all() and (after.layers["counts"] == before.layers["counts"]).all()


def test_apply_backs_up_and_clears_caches(repair, gear_root, dataset):
    """--apply keeps the original file, removes what was made with the wrong IDs, and refuses a second backup."""
    datasets = gear_root / "www" / "datasets"
    original = (datasets / "DS1.h5ad").read_bytes()
    repair.repair_dataset(dataset, gear_root, apply=True, lookup=fake_lookup)

    assert (datasets / "DS1.h5ad.pre1437.bak").read_bytes() == original
    assert not (datasets / "DS1.dups_removed.h5ad").exists()
    assert not (gear_root / "www" / "projections" / "by_dataset" / "DS1").exists()
    assert not list(datasets.glob("*.tmp"))

    (datasets / "DS1.h5ad").write_bytes(original)
    with pytest.raises(repair.RepairError, match="already exists"):
        repair.repair_dataset(dataset, gear_root, apply=True, lookup=fake_lookup)


def test_dry_run_changes_nothing(repair, gear_root, dataset, capsys):
    """Without --apply it reports the counts and leaves every file alone."""
    files = {path: path.read_bytes() for path in gear_root.rglob("*") if path.is_file()}
    repair.repair_dataset(dataset, gear_root, apply=False, lookup=fake_lookup)

    assert {path: path.read_bytes() for path in gear_root.rglob("*") if path.is_file()} == files
    assert "3 of 5 genes have another species' ID: 1 get a Mouse ID, 2 become unmapped" in capsys.readouterr().out


def test_failed_lookup_changes_nothing(repair, gear_root, dataset):
    """If MyGene can't be reached the dataset is skipped, not marked as unmapped."""
    def failing_lookup(symbols, taxon_id):
        raise ConnectionError("503 Service Unavailable")

    path = gear_root / "www" / "datasets" / "DS1.h5ad"
    original = path.read_bytes()
    with pytest.raises(repair.RepairError, match="MyGene lookup failed"):
        repair.repair_dataset(dataset, gear_root, apply=True, lookup=failing_lookup)
    assert path.read_bytes() == original


@pytest.mark.parametrize("raw_ids, repaired", [
    ([gene[0] for gene in GENES], True),    # symbols, as in the uploaded file
    ([gene[1] for gene in GENES], False),   # the same wrong IDs
])
def test_raw_matrix_is_kept_unless_it_has_wrong_ids_too(repair, gear_root, dataset, raw_ids, repaired):
    """H5AD uploads often have a raw matrix. It is left as it is; the dataset is only refused if raw needs repairing too."""
    path = gear_root / "www" / "datasets" / "DS1.h5ad"
    adata = anndata.read_h5ad(path)
    adata.raw = anndata.AnnData(X=adata.X * 3, var=pd.DataFrame(index=raw_ids))
    adata.write_h5ad(path)

    if not repaired:
        with pytest.raises(repair.RepairError, match="raw matrix"):
            repair.repair_dataset(dataset, gear_root, apply=True, lookup=fake_lookup)
        return
    repair.repair_dataset(dataset, gear_root, apply=True, lookup=fake_lookup)
    after = anndata.read_h5ad(path)
    assert after.var_names.tolist() == [gene[2] for gene in GENES]
    assert after.raw.var_names.tolist() == raw_ids and (after.raw.X == adata.X * 3).all()


def test_dataset_older_than_mygene_is_refused(repair, gear_root, dataset):
    """Other species' IDs that can't be from MyGene may be right, such as a mixed reference, so they are kept."""
    dataset["date_added"] = datetime.datetime(2021, 3, 27)
    with pytest.raises(repair.RepairError, match="can't be from MyGene"):
        repair.repair_dataset(dataset, gear_root, apply=True, lookup=fake_lookup)
