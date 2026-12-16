"""bin/find_wrong_species_gene_ids.py: list datasets whose genes have another species' Ensembl IDs (#1437)."""

import datetime
import importlib.util
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import pytest

# Only covers a bin/ script, so CI skips it (see pytest.ini)
pytestmark = pytest.mark.bin_script

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "find_wrong_species_gene_ids.py"

MOUSE_IDS = ["ENSMUSG00000025902", "ENSMUSG00000025900.3"]
PLACEHOLDERS = ["Fake0", "UNMAPPED_Gm1992", "Xkr4"]


@pytest.fixture(scope="module")
def script():
    spec = importlib.util.spec_from_file_location("find_wrong_species_gene_ids", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def add_dataset(tmp_path):
    """Return a function that writes a dataset's H5AD file and returns its database row."""
    datasets_dir = tmp_path / "www" / "datasets"
    datasets_dir.mkdir(parents=True)

    def _add(dataset_id, gene_ids, taxon_id=10090, organism="Mouse", added=datetime.datetime(2026, 9, 1)):
        adata = anndata.AnnData(X=np.ones((1, len(gene_ids)), dtype=np.float32), var=pd.DataFrame(index=gene_ids))
        adata.write_h5ad(datasets_dir / f"{dataset_id}.h5ad")
        return {"id": dataset_id, "title": "A dataset", "date_added": added, "organism": organism,
                "taxon_id": taxon_id, "user_name": "Sally", "email": "sally@example.org", "marked_for_removal": 0}

    return _add


def test_other_species_ids_are_counted_by_prefix(script, add_dataset, tmp_path):
    """Only other species' IDs count: not the dataset's own, with or without a version, nor symbols and placeholders."""
    gene_ids = [*MOUSE_IDS, *PLACEHOLDERS, "ENSMPUG00000010497", "ENSMPUG00000016612", "FBgn0266711"]
    (row,), checked, _, _ = script.find_affected([add_dataset("DS1", gene_ids)], tmp_path)
    assert checked == 1
    assert (row["genes"], row["wrong_ids"], row["percent"]) == (8, 3, 37.5)
    assert row["prefixes"] == "ENSMPUG:2, FBgn:1"


def test_clean_dataset_is_not_listed(script, add_dataset, tmp_path):
    """A dataset with only its own species' IDs and placeholders is checked but not listed."""
    affected, checked, _, _ = script.find_affected([add_dataset("DS1", MOUSE_IDS + PLACEHOLDERS)], tmp_path)
    assert (affected, checked) == ([], 1)


def test_mouse_ids_are_wrong_in_a_human_dataset(script, add_dataset, tmp_path):
    """Human's prefix (ENSG) is not mistaken for the start of mouse's (ENSMUSG)."""
    dataset = add_dataset("DS1", ["ENSG00000075624", "ENSMUSG00000025902"], taxon_id=9606, organism="Human")
    (row,), _, _, _ = script.find_affected([dataset], tmp_path)
    assert row["prefixes"] == "ENSMUSG:1"


def test_datasets_older_than_mygene_are_listed_last(script, add_dataset, tmp_path):
    """A dataset added before gEAR used MyGene is still listed, but after the possible MyGene cases."""
    datasets = [
        add_dataset("OLD", ["ENSG00000075624"], added=datetime.datetime(2021, 3, 27)),
        add_dataset("NEW", [*MOUSE_IDS, "ENSMPUG00000010497"]),
    ]
    affected, _, _, _ = script.find_affected(datasets, tmp_path)
    assert [(row["dataset_id"], row["mygene_possible"]) for row in affected] == [("NEW", "yes"), ("OLD", "no")]


@pytest.mark.parametrize("kept_file, expected", [
    (None, True), ("DS1.rds", True), ("DS1.tar.gz", False), ("DS1.tar", False), ("DS1.zip", False), ("DS1.xlsx", False),
])
def test_archive_and_excel_uploads_never_use_mygene(script, add_dataset, tmp_path, kept_file, expected):
    """Only RDS and H5AD uploads could be mapped through MyGene; a kept archive or Excel file rules a dataset out."""
    dataset = add_dataset("DS1", MOUSE_IDS)
    if kept_file:
        (tmp_path / "www" / "datasets" / kept_file).write_bytes(b"")
    assert script.could_use_mygene(dataset, tmp_path) is expected


@pytest.mark.parametrize("added, expected", [
    (datetime.datetime(2026, 5, 20, 23, 59), False), (datetime.datetime(2026, 5, 21), True), (None, True),
])
def test_datasets_older_than_mygene_are_ruled_out(script, add_dataset, tmp_path, added, expected):
    """Datasets added before gEAR used MyGene are ruled out; one with no date is still checked."""
    assert script.could_use_mygene(add_dataset("DS1", MOUSE_IDS, added=added), tmp_path) is expected


def test_kept_files_and_saved_analyses_are_reported(script, add_dataset, tmp_path):
    """The kept RDS, the #1421 backup and saved analyses are reported with the dataset."""
    dataset = add_dataset("DS1", ["ENSMPUG00000010497"])
    for name in ("DS1.rds", "DS1.h5ad.pre1421.bak"):
        (tmp_path / "www" / "datasets" / name).write_bytes(b"")
    (tmp_path / "www" / "analyses" / "by_user" / "7" / "DS1" / "AN1").mkdir(parents=True)
    (row,), _, _, _ = script.find_affected([dataset], tmp_path)
    assert (row["rds"], row["fixed_1421"], row["saved_analyses"]) == ("yes", "yes", 1)


def test_datasets_that_cannot_be_checked_are_reported(script, add_dataset, tmp_path):
    """Organisms with no known prefix and unreadable files are reported, not passed off as clean."""
    fly = add_dataset("FLY", ["FBgn0000042"], taxon_id=7227, organism="Fly")
    broken = add_dataset("BROKEN", MOUSE_IDS)
    (tmp_path / "www" / "datasets" / "BROKEN.h5ad").write_bytes(b"not an H5AD file")
    affected, checked, unchecked, unreadable = script.find_affected([fly, broken], tmp_path)
    assert (affected, checked, dict(unchecked)) == ([], 0, {"Fly": 1})
    assert [dataset_id for dataset_id, _ in unreadable] == ["BROKEN"]
