"""bin/add_ensembl_id_to_h5ad_missing_release.py: re-index an H5AD's genes on Ensembl IDs (#1414).

This script replaces add_ensembl_id_to_h5ad_missing_release__file_based.py, so it also
covers that script's --use_ensembl_column option.
"""

import importlib.util
import sys
from pathlib import Path

import anndata as ad
import geardb
import numpy as np
import pandas as pd
import pytest

# Only covers a bin/ script, so CI skips it (see pytest.ini)
pytestmark = pytest.mark.bin_script

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "add_ensembl_id_to_h5ad_missing_release.py"

RAT = 6
SYMBOLS = ["Kpna5", "Atoh1", "Lrrc75b"]

# Rat release 116 in the gene table; Lrrc75b is left out so it stays unmapped
RELEASE_116 = [("ENSRNOG00001160001", "Kpna5"), ("ENSRNOG00001160002", "Atoh1")]


@pytest.fixture(scope="module")
def script():
    spec = importlib.util.spec_from_file_location("add_ensembl_id_to_h5ad_missing_release", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class FakeCursor:
    """Answers gear.utils.gene_mapping's release-list and per-release gene queries for rat release 116."""

    def __init__(self):
        self.column_names = ()
        self.rows = []

    def execute(self, query, params):
        if "DISTINCT ensembl_release" in query:
            self.column_names = ("ensembl_release",)
            self.rows = [(116,)] if params[0] == RAT else []
        else:
            self.column_names = ("ensembl_id", "gene_symbol")
            self.rows = RELEASE_116 if tuple(params) == (RAT, 116) else []

    def fetchall(self):
        return list(self.rows)

    def close(self):
        pass


@pytest.fixture
def connections(monkeypatch):
    """Back geardb.Connection with FakeCursor; the returned list counts the connections made."""
    made = []

    class FakeConnection:
        def __init__(self):
            made.append(self)

        def get_cursor(self, use_dict=False):
            return FakeCursor()

        def close(self):
            pass

    monkeypatch.setattr(geardb, "Connection", FakeConnection)
    return made


def write_h5ad(path, var=None):
    """Two cells by three genes, indexed by gene symbol, with a categorical obs column."""
    adata = ad.AnnData(
        X=np.arange(6, dtype=np.float32).reshape(2, 3),
        obs=pd.DataFrame({"cell_type": pd.Categorical(["hair", "support"])}, index=["c1", "c2"]),
        var=var if var is not None else pd.DataFrame(index=pd.Index(SYMBOLS)),
    )
    adata.write_h5ad(path)
    return adata


def run_main(script, monkeypatch, *args):
    monkeypatch.setattr(sys, "argv", [SCRIPT.name, *args])
    script.main()


class TestMapFromGeneTable:
    def test_maps_symbols_and_keeps_unmapped_genes(self, script, monkeypatch, connections, tmp_path):
        """Symbols are mapped with the gene table's releases; unmatched genes keep the prefix; X and obs are kept."""
        source = write_h5ad(tmp_path / "in.h5ad")

        run_main(script, monkeypatch, "-i", str(tmp_path / "in.h5ad"), "-o", str(tmp_path / "out.h5ad"),
                 "-org", str(RAT), "-idp", "UNMAPPED_")

        result = ad.read_h5ad(tmp_path / "out.h5ad")
        assert list(result.var.index) == ["ENSRNOG00001160001", "ENSRNOG00001160002", "UNMAPPED_Lrrc75b"]
        assert list(result.var["gene_symbol"]) == SYMBOLS
        np.testing.assert_array_equal(np.asarray(result.X), np.asarray(source.X))
        assert list(result.obs["cell_type"].cat.categories) == ["hair", "support"]

    def test_read_only_writes_nothing(self, script, monkeypatch, connections, tmp_path):
        """-r is a flag. It used to take a value parsed with type=bool, so even `-r False` meant read-only."""
        write_h5ad(tmp_path / "in.h5ad")

        run_main(script, monkeypatch, "-i", str(tmp_path / "in.h5ad"), "-o", str(tmp_path / "out.h5ad"),
                 "-org", str(RAT), "-idp", "UNMAPPED_", "-r")

        assert not (tmp_path / "out.h5ad").exists()


class TestUseEnsemblColumn:
    def test_reindexes_on_existing_column_without_the_database(self, script, monkeypatch, connections, tmp_path):
        """--use_ensembl_column (from the merged __file_based script) re-indexes on a column the file already has.

        No gene-table lookup is made, and the old symbol index is kept as gene_symbol.
        """
        ensembl_ids = ["ENSRNOG00000030109", "ENSRNOG00000012345", "ENSRNOG00000067890"]
        var = pd.DataFrame({"ensembl": ensembl_ids}, index=pd.Index(SYMBOLS))
        source = write_h5ad(tmp_path / "in.h5ad", var=var)

        run_main(script, monkeypatch, "-i", str(tmp_path / "in.h5ad"), "-o", str(tmp_path / "out.h5ad"),
                 "-org", str(RAT), "-idp", "UNMAPPED_", "--use_ensembl_column", "ensembl")

        result = ad.read_h5ad(tmp_path / "out.h5ad")
        assert list(result.var.index) == ensembl_ids
        assert list(result.var["gene_symbol"]) == SYMBOLS
        np.testing.assert_array_equal(np.asarray(result.X), np.asarray(source.X))
        assert connections == []

    def test_missing_column_is_an_error(self, script, monkeypatch, connections, tmp_path):
        write_h5ad(tmp_path / "in.h5ad")

        with pytest.raises(SystemExit, match="ensembl"):
            run_main(script, monkeypatch, "-i", str(tmp_path / "in.h5ad"), "-o", str(tmp_path / "out.h5ad"),
                     "-org", str(RAT), "-idp", "UNMAPPED_", "--use_ensembl_column", "ensembl")

        assert not (tmp_path / "out.h5ad").exists()
