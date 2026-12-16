"""Tests for gear.utils.gene_mapping: mapping uploaded gene symbols to Ensembl IDs (#1414).

The mapping tries each Ensembl release loaded in the `gene` table for the
dataset's organism and keeps the release whose symbols match the most genes.
These tests cover which releases are tried and which release wins a tie.
Both public functions share that logic, so each test runs against both.
"""

import anndata as ad
import geardb
import numpy as np
import pandas as pd
import pytest
from gear.utils import gene_mapping

RAT = 6
MOUSE = 1

# (organism_id, ensembl_release) -> [(ensembl_id, gene_symbol), ...]
# Each release gives the same symbols different IDs, so a test can tell from
# the output IDs which release was chosen.
GENE_TABLE = {
    (RAT, 93): [("ENSRNOG00000930001", "Kpna5"), ("ENSRNOG00000930002", "Atoh1")],
    (RAT, 94): [("ENSRNOG00000940001", "Kpna5"), ("ENSRNOG00000940002", "Atoh1")],
    (RAT, 116): [
        ("ENSRNOG00001160001", "Kpna5"),
        ("ENSRNOG00001160002", "Atoh1"),
        # Only annotated in the newest release.
        ("ENSRNOG00001160003", "Lrrc75b"),
    ],
    # NCBI Gene IDs stored under a positive release, as chicken release 104 is in gEAR's gene table.
    # It matches the most symbols (Myo7a is only here).
    (RAT, 104): [("100912345", "Kpna5"), ("100912346", "Atoh1"), ("100912347", "Lrrc75b"), ("100912348", "Myo7a")],
    # GenBank-loaded rows: bin/load_genbank_gbk_annotations.py stores NCBI GeneIDs in the
    # ensembl_id column with a negative release (-1 when no release number applies).
    (RAT, -1): [("100912345", "Kpna5"), ("100912346", "Atoh1"), ("100912347", "Lrrc75b")],
}


class FakeCursor:
    """Answers the two `gene` table queries gene_mapping makes, from GENE_TABLE.

    `loaded` is the set of (organism_id, release) pairs present in the table,
    so a test can choose which releases exist without editing GENE_TABLE.
    """

    def __init__(self, loaded):
        self.loaded = loaded
        self.column_names = ()
        self.rows = []

    def execute(self, query, params):
        organism_id = params[0]
        if "DISTINCT ensembl_release" in query:
            self.column_names = ("ensembl_release",)
            self.rows = sorted((release,) for (org, release) in self.loaded if org == organism_id)
        else:
            release = params[1]
            self.column_names = ("ensembl_id", "gene_symbol")
            self.rows = GENE_TABLE.get((organism_id, release), []) if (organism_id, release) in self.loaded else []

    def fetchall(self):
        return list(self.rows)

    def close(self):
        pass


@pytest.fixture
def gene_table(monkeypatch):
    """Point geardb.Connection at a FakeCursor; call the fixture with the loaded (organism, release) pairs."""

    def load(*pairs):
        cursor = FakeCursor(set(pairs))

        class FakeConnection:
            def get_cursor(self, use_dict=False):
                return cursor

            def close(self):
                pass

        monkeypatch.setattr(geardb, "Connection", FakeConnection)
        return cursor

    return load


def map_with_var(symbols, organism_id):
    """Map through update_var_with_ensembl_ids; return {gene_symbol: new index}."""
    var = pd.DataFrame(index=pd.Index(symbols))
    result = gene_mapping.update_var_with_ensembl_ids(var, organism_id, "UNMAPPED_")
    return dict(zip(result["gene_symbol"], result.index))


def map_with_adata(symbols, organism_id):
    """Map through update_adata_with_ensembl_ids; return {gene_symbol: new index}."""
    adata = ad.AnnData(
        X=np.zeros((2, len(symbols)), dtype=np.float32),
        var=pd.DataFrame(index=pd.Index(symbols)),
    )
    result = gene_mapping.update_adata_with_ensembl_ids(adata, organism_id, "UNMAPPED_")
    return dict(zip(result.var["gene_symbol"], result.var.index))


MAPPERS = pytest.mark.parametrize("map_symbols", [map_with_var, map_with_adata], ids=["var", "adata"])


@MAPPERS
class TestReleasesComeFromGeneTable:
    def test_newly_loaded_release_is_tried(self, gene_table, map_symbols):
        """A release loaded after the code was written (rat 116) is tried and wins when it matches more genes.

        The old hardcoded list stopped at 94, so 116 was never queried and Lrrc75b stayed unmapped.
        """
        gene_table((RAT, 94), (RAT, 116))

        mapped = map_symbols(["Kpna5", "Atoh1", "Lrrc75b"], RAT)

        assert mapped == {
            "Kpna5": "ENSRNOG00001160001",
            "Atoh1": "ENSRNOG00001160002",
            "Lrrc75b": "ENSRNOG00001160003",
        }

    def test_releases_are_read_for_the_dataset_organism(self, gene_table, map_symbols):
        """The release list query is filtered by the organism being mapped."""
        cursor = gene_table((RAT, 94), (RAT, 116))
        queries = []
        original_execute = cursor.execute

        def recording_execute(query, params):
            queries.append((" ".join(query.split()), tuple(params)))
            original_execute(query, params)

        cursor.execute = recording_execute

        map_symbols(["Kpna5", "Atoh1"], RAT)

        release_queries = [params for (query, params) in queries if "DISTINCT ensembl_release" in query]
        assert release_queries == [(RAT,)]
        # Only releases loaded for rat are queried for genes.
        assert sorted(params[1] for (query, params) in queries if "DISTINCT" not in query) == [94, 116]

    def test_non_ensembl_release_rows_are_not_tried(self, gene_table, map_symbols):
        """Rows loaded with a release below 1 (GenBank loads use -1) are never used, even when they match more genes.

        Those rows hold NCBI GeneIDs, which must not be put in the index as Ensembl IDs.
        """
        gene_table((RAT, -1), (RAT, 94))

        mapped = map_symbols(["Kpna5", "Atoh1", "Lrrc75b"], RAT)

        assert mapped == {
            "Kpna5": "ENSRNOG00000940001",
            "Atoh1": "ENSRNOG00000940002",
            "Lrrc75b": "UNMAPPED_Lrrc75b",
        }

    def test_release_of_non_ensembl_ids_is_not_chosen(self, gene_table, map_symbols):
        """A positive release whose IDs aren't Ensembl IDs (chicken 104 holds NCBI Gene IDs) is skipped, even when it matches the most genes (#1420)."""
        gene_table((RAT, 104), (RAT, 116))

        mapped = map_symbols(["Kpna5", "Atoh1", "Lrrc75b", "Myo7a"], RAT)

        assert mapped == {
            "Kpna5": "ENSRNOG00001160001",
            "Atoh1": "ENSRNOG00001160002",
            "Lrrc75b": "ENSRNOG00001160003",
            "Myo7a": "UNMAPPED_Myo7a",
        }

    def test_organism_with_no_releases_raises(self, gene_table, map_symbols):
        """An organism with no gene rows raises a clear error instead of mapping nothing."""
        gene_table((RAT, 94))

        with pytest.raises(ValueError):
            map_symbols(["Kpna5"], MOUSE)


@MAPPERS
class TestNewestReleaseWinsTies:
    def test_tie_goes_to_newest_release(self, gene_table, map_symbols):
        """When two releases match the same number of genes, the newer release's IDs are used.

        Both 93 and 94 were in the old hardcoded list; the old `>` comparison kept the first (oldest).
        """
        gene_table((RAT, 93), (RAT, 94))

        mapped = map_symbols(["Kpna5", "Atoh1"], RAT)

        assert mapped == {"Kpna5": "ENSRNOG00000940001", "Atoh1": "ENSRNOG00000940002"}


class TestVarIsIndexedOnGeneSymbols:
    """Older datasets can keep their symbols as the var index, beside a gene_symbol column."""

    @pytest.mark.parametrize("index, symbols, expected", [
        pytest.param(["POU4F3", "ATOH1"], ["POU4F3", "ATOH1"], True, id="symbol index"),
        pytest.param(["Pou4f3", "ATOH1"], ["POU4F3", "Atoh1"], True, id="symbol index, other case"),
        pytest.param(["ENSG01", "ENSG02"], ["POU4F3", "ATOH1"], False, id="ID index"),
        pytest.param(["395707", "396255"], ["ATP2A3", "CALB2"], False, id="NCBI Gene ID index"),
        pytest.param(["POU4F3", "ENSG02", "ENSG03"], ["POU4F3", "ATOH1", "OTOF"], False, id="mostly IDs"),
    ])
    def test_index_compared_with_gene_symbol_column(self, index, symbols, expected):
        var = pd.DataFrame({"gene_symbol": symbols}, index=index)
        assert gene_mapping.var_is_indexed_on_gene_symbols(var) is expected

    def test_var_without_gene_symbol_column(self):
        var = pd.DataFrame(index=["POU4F3", "ATOH1"])
        assert gene_mapping.var_is_indexed_on_gene_symbols(var) is False

    def test_empty_var(self):
        var = pd.DataFrame({"gene_symbol": []}, index=pd.Index([], dtype=str))
        assert gene_mapping.var_is_indexed_on_gene_symbols(var) is False
