"""bin/check_rds_gene_order.py: check a Seurat upload's H5AD against its original RDS file (#1421)."""

import importlib.util
import subprocess
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

# Only covers a bin/ script, so CI skips it (see pytest.ini)
pytestmark = pytest.mark.bin_script

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "check_rds_gene_order.py"

# Three cells by four genes, in the RDS order. Each gene is expressed in a different number of cells.
RDS_GENES = ["A", "X", "B", "C"]
VALUES = np.array([[1.0, 2.0, 3.0, 0.0], [0.0, 2.0, 3.0, 0.0], [0.0, 0.0, 3.0, 0.0]])
CELLS = {"A": 1, "X": 2, "B": 3, "C": 0}


@pytest.fixture(scope="module")
def script():
    spec = importlib.util.spec_from_file_location("check_rds_gene_order", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def rscript(script, monkeypatch):
    """Fake Rscript: writes the cell counts of RDS_GENES to the output file it is given."""
    def fake_run(command, **kwargs):
        Path(command[-1]).write_text("".join(f"{gene}\t{cells}\n" for gene, cells in CELLS.items()))
        return subprocess.CompletedProcess(command, 0, stdout="", stderr="")

    monkeypatch.setattr(script.subprocess, "run", fake_run)


@pytest.fixture
def write_h5ad(tmp_path):
    """Return a function that writes an H5AD with VALUES under the given gene symbols."""
    datasets = tmp_path / "www" / "datasets"
    datasets.mkdir(parents=True)
    (datasets / "DS1.rds").write_bytes(b"read through Rscript, which the tests fake")

    def _write(symbols, name="DS1.h5ad", values=VALUES, sparse=True):
        var = pd.DataFrame({"gene_symbol": symbols}, index=[f"ID{i}" for i in range(len(symbols))])
        path = datasets / "written.h5ad"
        anndata.AnnData(X=sp.csr_matrix(values) if sparse else values, var=var).write_h5ad(path)
        path.rename(datasets / name)

    return _write


@pytest.mark.parametrize("sparse", [True, False])
def test_right_labels_match_the_rds(script, rscript, write_h5ad, tmp_path, capsys, sparse):
    """With each symbol on its own column every expressed gene matches, in a sparse or a dense matrix."""
    write_h5ad(RDS_GENES, sparse=sparse)
    script.check_dataset("DS1", tmp_path)
    assert "Current file: 100.0% of 3 expressed genes match the RDS, 0 damaged values" in capsys.readouterr().out


def test_relabelled_dataset_is_compared_with_its_backup(script, rscript, write_h5ad, tmp_path, capsys):
    """The #1421 order (unmapped X moved to the end) matches poorly, the relabelled file fully."""
    write_h5ad(["A", "B", "C", "X"], name="DS1.h5ad.pre1421.bak")
    write_h5ad(RDS_GENES)
    script.check_dataset("DS1", tmp_path)
    out = capsys.readouterr().out
    assert "Current file: 100.0%" in out
    assert "Before relabelling: 33.3%" in out


def test_damaged_values_are_counted(script, rscript, write_h5ad, tmp_path, capsys, monkeypatch):
    """Values too small to be real are counted, in every chunk, though the gene order still matches."""
    damaged = VALUES.copy()
    damaged[1:, 2] = 6.7e-304
    monkeypatch.setattr(script, "CELLS_PER_CHUNK", 2)
    write_h5ad(RDS_GENES, values=damaged)
    script.check_dataset("DS1", tmp_path)
    assert "100.0% of 3 expressed genes match the RDS, 2 damaged values" in capsys.readouterr().out


def test_dataset_without_an_rds_is_refused(script, write_h5ad, tmp_path):
    """A dataset with no kept RDS can't be checked, and says so."""
    write_h5ad(RDS_GENES)
    (tmp_path / "www" / "datasets" / "DS1.rds").unlink()
    with pytest.raises(script.CheckError, match="DS1.rds not found"):
        script.check_dataset("DS1", tmp_path)
