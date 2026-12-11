"""bin/relabel_seurat_gene_order.py: put RDS-uploaded datasets' genes back in their RDS row order (#1421)."""

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import pytest

# Only covers a bin/ script, so CI skips it (see pytest.ini)
pytestmark = pytest.mark.bin_script

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "relabel_seurat_gene_order.py"
DATASET_ID = "4536accb-b65c-45a6-b2f3-54fbe4ef5f6e"

# The RDS row order, i.e. the matrix's columns. X and Y had no Ensembl ID.
RDS_ROWNAMES = ["A", "X", "B", "Y", "C"]
VALUES = {"A": 1.0, "X": 10.0, "B": 2.0, "Y": 20.0, "C": 3.0}
IDS = {"A": "ENSMUSG01", "B": "ENSMUSG02", "C": "ENSMUSG03", "X": "Fake0", "Y": "Fake1"}
# What the uploader wrote: mapped genes first, then the unmapped ones
UPLOADED_ORDER = ["A", "B", "C", "X", "Y"]


@pytest.fixture(scope="module")
def relabel():
    spec = importlib.util.spec_from_file_location("relabel_seurat_gene_order", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def gear_root(tmp_path):
    """A gEAR tree with one dataset uploaded with the #1421 bug, its kept RDS and some caches."""
    datasets = tmp_path / "www" / "datasets"
    datasets.mkdir(parents=True)

    var = pd.DataFrame({"gene_symbol": UPLOADED_ORDER}, index=[IDS[s] for s in UPLOADED_ORDER])
    # Added after upload from the matrix columns, so it already follows RDS_ROWNAMES
    var["highly_variable"] = [True, False, True, False, False]
    X = np.array([[VALUES[s] for s in RDS_ROWNAMES]], dtype=np.float32)
    anndata.AnnData(X=X, var=var).write_h5ad(datasets / f"{DATASET_ID}.h5ad")
    (datasets / f"{DATASET_ID}.rds").write_bytes(b"read through Rscript, which the tests fake")
    (datasets / f"{DATASET_ID}.dups_removed.h5ad").write_bytes(b"stale copy")

    projections = tmp_path / "www" / "projections"
    (projections / "by_dataset" / DATASET_ID).mkdir(parents=True)
    (projections / "job_status").mkdir()
    for name in ("P1.csv", "P1_pval.csv"):
        (projections / "by_dataset" / DATASET_ID / name).write_text("x")
    (projections / "by_dataset" / DATASET_ID / "projections.json").write_text("{}")
    (projections / "job_status" / "job_P1.json").write_text(json.dumps({"status": "complete"}))
    (projections / "job_status" / "job_OTHER.json").write_text(json.dumps({"status": "complete"}))

    (tmp_path / "www" / "analyses" / "by_user" / "7" / DATASET_ID / "AN1").mkdir(parents=True)
    return tmp_path


@pytest.fixture
def rscript(relabel, monkeypatch):
    """Fake Rscript: prints RDS_ROWNAMES. Returns the commands it was given."""
    calls = []

    def fake_run(command, **kwargs):
        calls.append(command)
        return subprocess.CompletedProcess(command, 0, stdout="\n".join(RDS_ROWNAMES) + "\n", stderr="")

    monkeypatch.setattr(relabel.subprocess, "run", fake_run)
    return calls


def run(relabel, monkeypatch, gear_root, *args):
    monkeypatch.setattr(sys, "argv", ["relabel_seurat_gene_order.py", *args, "--gear_root", str(gear_root)])
    relabel.main()


def read_dataset(gear_root):
    return anndata.read_h5ad(gear_root / "www" / "datasets" / f"{DATASET_ID}.h5ad")


def test_dry_run_reports_and_changes_nothing(relabel, monkeypatch, gear_root, rscript, capsys):
    h5ad = gear_root / "www" / "datasets" / f"{DATASET_ID}.h5ad"
    before = h5ad.read_bytes()

    run(relabel, monkeypatch, gear_root, DATASET_ID)

    out = capsys.readouterr().out
    assert "4 of 5 genes would be relabelled" in out
    assert "column 1: B (ENSMUSG02) -> X (Fake0)" in out
    assert h5ad.read_bytes() == before
    assert not (gear_root / "www" / "datasets" / f"{DATASET_ID}.h5ad.pre1421.bak").exists()
    assert (gear_root / "www" / "projections" / "by_dataset" / DATASET_ID).is_dir()


def test_rds_row_names_are_read_with_rscript(relabel, monkeypatch, gear_root, rscript):
    run(relabel, monkeypatch, gear_root, DATASET_ID)

    assert rscript[0][0] == "Rscript"
    assert rscript[0][-1] == str(gear_root / "www" / "datasets" / f"{DATASET_ID}.rds")


def test_apply_puts_each_gene_on_its_own_values(relabel, monkeypatch, gear_root, rscript):
    run(relabel, monkeypatch, gear_root, DATASET_ID, "--apply")

    adata = read_dataset(gear_root)
    assert adata.var["gene_symbol"].tolist() == RDS_ROWNAMES
    assert dict(zip(adata.var["gene_symbol"], adata.X[0])) == VALUES
    assert dict(zip(adata.var["gene_symbol"], adata.var.index)) == IDS
    # Columns computed from the matrix after upload stay where they were
    assert adata.var["highly_variable"].tolist() == [True, False, True, False, False]


def test_apply_backs_up_and_clears_caches(relabel, monkeypatch, gear_root, rscript, capsys):
    datasets = gear_root / "www" / "datasets"
    original = (datasets / f"{DATASET_ID}.h5ad").read_bytes()

    run(relabel, monkeypatch, gear_root, DATASET_ID, "--apply")

    assert (datasets / f"{DATASET_ID}.h5ad.pre1421.bak").read_bytes() == original
    assert not (datasets / f"{DATASET_ID}.dups_removed.h5ad").exists()
    assert not (gear_root / "www" / "projections" / "by_dataset" / DATASET_ID).exists()
    assert not (gear_root / "www" / "projections" / "job_status" / "job_P1.json").exists()
    assert (gear_root / "www" / "projections" / "job_status" / "job_OTHER.json").exists()
    assert "Saved analysis (not changed" in capsys.readouterr().out


def test_second_apply_finds_nothing_to_do(relabel, monkeypatch, gear_root, rscript, capsys):
    run(relabel, monkeypatch, gear_root, DATASET_ID, "--apply")
    capsys.readouterr()

    run(relabel, monkeypatch, gear_root, DATASET_ID, "--apply")

    assert "already in the RDS order" in capsys.readouterr().out


def test_existing_backup_is_not_overwritten(relabel, monkeypatch, gear_root, rscript):
    backup = gear_root / "www" / "datasets" / f"{DATASET_ID}.h5ad.pre1421.bak"
    backup.write_bytes(b"earlier backup")

    with pytest.raises(SystemExit, match="1 dataset"):
        run(relabel, monkeypatch, gear_root, DATASET_ID, "--apply")

    assert backup.read_bytes() == b"earlier backup"
    assert read_dataset(gear_root).var["gene_symbol"].tolist() == UPLOADED_ORDER


def test_different_gene_names_are_skipped(relabel, monkeypatch, gear_root, tmp_path, capsys):
    rownames_file = tmp_path / "rownames.txt"
    rownames_file.write_text("A\nX\nB\nY\nD\n")

    with pytest.raises(SystemExit, match="1 dataset"):
        run(relabel, monkeypatch, gear_root, DATASET_ID, "--apply", "--rownames_file", str(rownames_file))

    assert "gene names differ" in capsys.readouterr().out
    assert read_dataset(gear_root).var["gene_symbol"].tolist() == UPLOADED_ORDER


def test_rownames_file_is_used_instead_of_rscript(relabel, monkeypatch, gear_root, tmp_path):
    rownames_file = tmp_path / "rownames.txt"
    rownames_file.write_text("\n".join(RDS_ROWNAMES) + "\n")
    monkeypatch.setattr(relabel.subprocess, "run", lambda *a, **k: pytest.fail("Rscript should not run"))

    run(relabel, monkeypatch, gear_root, DATASET_ID, "--apply", "--rownames_file", str(rownames_file))

    assert read_dataset(gear_root).var["gene_symbol"].tolist() == RDS_ROWNAMES


def test_unsafe_dataset_id_is_skipped(relabel, monkeypatch, gear_root, rscript, capsys):
    with pytest.raises(SystemExit):
        run(relabel, monkeypatch, gear_root, "../../etc/passwd")

    assert "not a dataset ID" in capsys.readouterr().out
