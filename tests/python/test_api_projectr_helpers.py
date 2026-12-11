"""Helpers in resources.projectr: path guards, chunking, projection IDs and cached results."""

import hashlib
import importlib
import json
import sys
import types
import uuid

import pandas as pd
import pytest
from werkzeug.exceptions import BadRequest


def _sliced(seq, n):
    return (seq[i:i + n] for i in range(0, len(seq), n))


# Production-only dependencies of resources.projectr, stubbed only if they aren't installed here
OPTIONAL_DEPS = {
    "aiohttp": {},
    "aiohttp_retry": {"ExponentialRetry": object, "RetryClient": object},
    "google": {},
    "google.auth": {},
    "google.auth.transport": {},
    "google.auth.transport.requests": {"Request": object},
    "google.oauth2": {},
    "google.oauth2.id_token": {"fetch_id_token": lambda *a, **k: "token"},
    "more_itertools": {"sliced": _sliced},
}


@pytest.fixture(scope="module")
def projectr_module():
    """Import resources.projectr, with stubs for missing optional dependencies while this module's tests run."""
    with pytest.MonkeyPatch.context() as mp:
        for name, attrs in OPTIONAL_DEPS.items():
            try:
                importlib.import_module(name)
            except ImportError:
                stub = types.ModuleType(name)
                stub.__dict__.update(attrs)
                mp.setitem(sys.modules, name, stub)
                parent, _, child = name.rpartition(".")
                if parent:
                    mp.setattr(sys.modules[parent], child, stub, raising=False)
        mp.delitem(sys.modules, "resources.projectr", raising=False)
        module = importlib.import_module("resources.projectr")
        mp.setitem(sys.modules, "resources.projectr", module)
        yield module


@pytest.fixture
def mod(projectr_module, monkeypatch, tmp_path):
    """resources.projectr with its projection and gene list directories under tmp_path."""
    monkeypatch.setattr(projectr_module, "PROJECTIONS_BASE_DIR", tmp_path / "projections")
    monkeypatch.setattr(projectr_module, "CARTS_BASE_DIR", tmp_path / "carts")
    (tmp_path / "carts").mkdir()
    return projectr_module


BAD_IDS = ["..", "../x", "a/b", "/etc/passwd", "a\\b", ""]


# build_projection_csv_path

@pytest.mark.parametrize(
    "scope, expected",
    [
        ("dataset", "by_dataset/DS1/P1.csv"),
        ("genecart", "by_genecart/DS1/P1.csv"),
        ("pval", "by_dataset/DS1/P1_pval.csv"),
    ],
)
def test_csv_path_for_valid_ids(mod, tmp_path, scope, expected):
    assert mod.build_projection_csv_path("DS1", "P1", scope) == tmp_path / "projections" / expected


@pytest.mark.parametrize("bad", BAD_IDS)
@pytest.mark.parametrize("position", [0, 1, 2])
def test_csv_path_rejects_unsafe_components(mod, bad, position):
    args = ["DS1", "P1", "dataset"]
    args[position] = bad
    with pytest.raises(BadRequest):
        mod.build_projection_csv_path(*args)


# build_projection_json_path

@pytest.mark.parametrize("scope", ["dataset", "genecart"])
def test_json_path_for_valid_id(mod, tmp_path, scope):
    expected = (tmp_path / "projections" / f"by_{scope}" / "DS1" / "projections.json").resolve()
    assert mod.build_projection_json_path("DS1", scope) == expected


@pytest.mark.parametrize("bad", BAD_IDS)
def test_json_path_rejects_unsafe_ids(mod, bad):
    with pytest.raises(ValueError):
        mod.build_projection_json_path(bad, "dataset")


# calculate_chunk_size

@pytest.mark.parametrize(
    "num_genes, num_samples, expected",
    [(20000, 5000, 50), (1000, 10, 1000), (3, 7, 333333), (1_000_000, 4, 1)],
)
def test_chunk_size_keeps_payload_under_limit(mod, num_genes, num_samples, expected):
    size = mod.calculate_chunk_size(num_genes, num_samples)
    assert size == expected
    assert size * num_genes <= 1_000_000


@pytest.mark.parametrize("num_genes", [1_000_001, 2_500_000, 50_000_000])
def test_chunk_size_is_at_least_one_for_huge_gene_counts(mod, num_genes):
    assert mod.calculate_chunk_size(num_genes, 10) == 1


@pytest.mark.parametrize(
    "num_genes, num_samples, match",
    [(0, 10, "no genes"), (-1, 10, "no genes"), (0, 0, "no genes"), (10, 0, "no samples")],
)
def test_chunk_size_rejects_empty_dimensions(mod, num_genes, num_samples, match):
    with pytest.raises(ValueError, match=match):
        mod.calculate_chunk_size(num_genes, num_samples)


# create_new_uuid

def test_uuid_is_deterministic(mod):
    first = mod.create_new_uuid("DS1", "cart1", "nmf", False)
    assert isinstance(first, uuid.UUID)
    assert first == mod.create_new_uuid("DS1", "cart1", "nmf", False)


def test_uuid_matches_ids_already_on_disk(mod):
    # Projection IDs written by earlier runs must keep resolving to the same files
    expected = uuid.UUID(hashlib.md5(b"DS1-cart1-nmf-False").hexdigest())
    assert mod.create_new_uuid("DS1", "cart1", "nmf", False) == expected


@pytest.mark.parametrize(
    "other",
    [("DS2", "cart1", "nmf", False), ("DS1", "cart2", "nmf", False),
     ("DS1", "cart1", "pca", False), ("DS1", "cart1", "nmf", True)],
)
def test_uuid_differs_for_different_inputs(mod, other):
    assert mod.create_new_uuid("DS1", "cart1", "nmf", False) != mod.create_new_uuid(*other)


# chunk_dataframe

def test_chunk_dataframe_splits_columns(mod):
    df = pd.DataFrame([[1, 2, 3, 4, 5], [6, 7, 8, 9, 10]], columns=[f"c{i}" for i in range(5)])
    chunks = list(mod.chunk_dataframe(df, 2))
    assert [idx for idx, _ in chunks] == [0, 1, 2]
    assert [list(chunk.columns) for _, chunk in chunks] == [["c0", "c1"], ["c2", "c3"], ["c4"]]
    pd.testing.assert_frame_equal(pd.concat([chunk for _, chunk in chunks], axis=1), df)


def test_chunk_dataframe_larger_than_frame(mod):
    df = pd.DataFrame({"a": [1], "b": [2]})
    chunks = list(mod.chunk_dataframe(df, 10))
    assert len(chunks) == 1
    pd.testing.assert_frame_equal(chunks[0][1], df)


# get_existing_projection_result

def write_dataset_projections(tmp_path, content):
    path = tmp_path / "projections" / "by_dataset" / "DS1" / "projections.json"
    path.parent.mkdir(parents=True)
    path.write_text(content if isinstance(content, str) else json.dumps(content))


BASE_RESULT = {"success": 1, "message": "", "projection_id": "P1"}
CONFIG = {"algorithm": "nmf", "zscore": False, "num_common_genes": 5,
          "num_genecart_genes": 8, "num_dataset_genes": 100}


def test_existing_result_without_projections_file(mod):
    assert mod.get_existing_projection_result("DS1", "cart1", "nmf", False, "P1") == BASE_RESULT


def test_existing_result_with_corrupt_projections_file(mod, tmp_path):
    write_dataset_projections(tmp_path, "{not json")
    assert mod.get_existing_projection_result("DS1", "cart1", "nmf", False, "P1") == BASE_RESULT


def test_existing_result_reports_gene_counts(mod, tmp_path):
    write_dataset_projections(tmp_path, {"cart1": [{**CONFIG, "algorithm": "pca"}, CONFIG]})
    result = mod.get_existing_projection_result("DS1", "cart1", "nmf", False, "P1")
    assert result["num_common_genes"] == 5
    assert result["num_genecart_genes"] == 8
    assert result["num_dataset_genes"] == 100
    assert result["message"] == ("Found 5 common genes between the target dataset (100 genes) "
                                 "and the pattern (8 genes).")


def test_existing_result_treats_missing_zscore_as_false(mod, tmp_path):
    config = {k: v for k, v in CONFIG.items() if k != "zscore"}
    write_dataset_projections(tmp_path, {"cart1": [config]})
    assert mod.get_existing_projection_result("DS1", "cart1", "nmf", False, "P1")["num_common_genes"] == 5
    assert mod.get_existing_projection_result("DS1", "cart1", "nmf", True, "P1") == BASE_RESULT


@pytest.mark.parametrize("genecart_id, algorithm", [("cart2", "nmf"), ("cart1", "fixednmf")])
def test_existing_result_without_matching_config(mod, tmp_path, genecart_id, algorithm):
    write_dataset_projections(tmp_path, {"cart1": [CONFIG]})
    assert mod.get_existing_projection_result("DS1", genecart_id, algorithm, False, "P1") == BASE_RESULT


def test_existing_result_with_no_common_genes_has_no_message(mod, tmp_path):
    write_dataset_projections(tmp_path, {"cart1": [{**CONFIG, "num_common_genes": 0}]})
    result = mod.get_existing_projection_result("DS1", "cart1", "nmf", False, "P1")
    assert result["num_common_genes"] == 0
    assert result["message"] == ""


# init_job_status

def test_init_job_status(mod):
    assert mod.init_job_status("P1") == {"status": "pending", "result": {"projection_id": "P1"}, "error": None}


# create_weighted_loading_df

def test_weighted_loading_df_reads_cart_file(mod, tmp_path):
    (tmp_path / "carts" / "cart.abc123.tab").write_text("gene_id\tgene_sym\tP1\nENSG1\tA\t0.5\n")
    df = mod.create_weighted_loading_df("abc123")
    assert list(df.columns) == ["gene_id", "gene_sym", "P1"]
    assert df.iloc[0].tolist() == ["ENSG1", "A", 0.5]


def test_weighted_loading_df_missing_file(mod):
    with pytest.raises(FileNotFoundError, match="cart.nope.tab"):
        mod.create_weighted_loading_df("nope")


@pytest.mark.parametrize("bad", BAD_IDS + ["x/../../outside"])
def test_weighted_loading_df_rejects_unsafe_ids(mod, tmp_path, bad):
    # Make "x/../../outside" resolve to a real file outside the carts directory
    (tmp_path / "carts" / "cart.x").mkdir()
    (tmp_path / "outside.tab").write_text("gene_id\tgene_sym\tP1\nENSG1\tA\t1\n")
    with pytest.raises(ValueError, match="Invalid gene list identifier"):
        mod.create_weighted_loading_df(bad)


# projectr_callback

def test_callback_fails_cleanly_for_dataset_without_samples(mod, monkeypatch, tmp_path):
    """A dataset with no samples fails the job and releases the lock instead of raising in chunking."""
    anndata = pytest.importorskip("anndata")
    import numpy as np

    job_status_dir = tmp_path / "projections" / "job_status"
    job_status_dir.mkdir(parents=True)
    (tmp_path / "projections" / "by_dataset" / "DS1").mkdir(parents=True)
    monkeypatch.setattr(mod, "JOB_STATUS_DIR", job_status_dir)
    (tmp_path / "carts" / "cart.GC1.tab").write_text("gene_id\tgene_sym\tP1\nENSG1\tA\t0.5\nENSG2\tB\t0.1\n")

    genecart = types.SimpleNamespace(num_genes=2, organism_id=1, get_gene_counts=lambda: None)
    dataset = types.SimpleNamespace(organism_id=1, dtype="single-cell-rnaseq")
    empty_adata = anndata.AnnData(X=np.zeros((0, 2)), var=pd.DataFrame(index=["ENSG1", "ENSG2"]))
    analysis = types.SimpleNamespace(dataset_path=tmp_path / "DS1.h5ad", get_adata=lambda **kwargs: empty_adata)
    monkeypatch.setattr(mod.geardb, "get_gene_cart_by_share_id", lambda share_id: genecart)
    monkeypatch.setattr(mod.geardb, "get_dataset_by_id", lambda dataset_id: dataset)
    monkeypatch.setattr(mod, "get_analysis", lambda *args, **kwargs: analysis)
    monkeypatch.setattr(mod, "calculate_chunk_size", lambda *args: pytest.fail("chunking should not be reached"))

    status = mod.projectr_callback("DS1", "GC1", "P1", "session", "weighted-list", "nmf", False, False)

    assert status["status"] == "failed"
    assert "no samples" in status["error"]
    assert status["result"]["num_common_genes"] == 2
    assert not (tmp_path / "projections" / "by_dataset" / "DS1" / "P1.csv.lock").exists()
    assert json.loads((job_status_dir / "job_P1.json").read_text())["status"] == "failed"


# exception text kept out of job status (follow-up to code-scanning alert 422)

SERVER_PATH = "/var/www/carts/cart.GC1.tab"


def server_path_error(*args, **kwargs):
    raise OSError(f"Permission denied: '{SERVER_PATH}'")


def start_callback(mod, monkeypatch, tmp_path, genecart_organism=1, dataset_organism=1):
    """Set up projectr_callback to reach the gene list and ortholog steps; returns a function that runs it."""
    job_status_dir = tmp_path / "projections" / "job_status"
    job_status_dir.mkdir(parents=True)
    (tmp_path / "projections" / "by_dataset" / "DS1").mkdir(parents=True)
    monkeypatch.setattr(mod, "JOB_STATUS_DIR", job_status_dir)
    (tmp_path / "carts" / "cart.GC1.tab").write_text("gene_id\tgene_sym\tP1\nENSG1\tA\t0.5\nENSG2\tB\t0.1\n")

    genecart = types.SimpleNamespace(num_genes=2, organism_id=genecart_organism, get_gene_counts=lambda: None)
    dataset = types.SimpleNamespace(organism_id=dataset_organism, dtype="single-cell-rnaseq")
    monkeypatch.setattr(mod.geardb, "get_gene_cart_by_share_id", lambda share_id: genecart)
    monkeypatch.setattr(mod.geardb, "get_dataset_by_id", lambda dataset_id: dataset)
    monkeypatch.setattr(mod, "get_analysis", lambda *args, **kwargs: pytest.fail("the dataset should not be loaded"))
    return lambda: mod.projectr_callback("DS1", "GC1", "P1", "session", "weighted-list", "nmf", False, False)


def test_callback_gene_list_error_text_is_logged_not_returned(mod, monkeypatch, tmp_path, capsys):
    """Regression for code-scanning alert 422: an error reading the gene list fails the job with a fixed message; the exception goes to the server log only."""
    run = start_callback(mod, monkeypatch, tmp_path)
    monkeypatch.setattr(mod, "create_weighted_loading_df", server_path_error)
    status = run()
    assert status["status"] == "failed"
    assert SERVER_PATH not in json.dumps(status)
    assert SERVER_PATH in capsys.readouterr().err


def test_callback_ortholog_mapping_error_text_is_logged_not_returned(mod, monkeypatch, tmp_path, capsys):
    """Regression for code-scanning alert 422: an unexpected error mapping orthologs fails the job with a fixed message; the exception goes to the server log only."""
    run = start_callback(mod, monkeypatch, tmp_path, genecart_organism=1, dataset_organism=2)
    monkeypatch.setattr(mod, "get_ortholog_file", lambda *args: "orthologs.h5")
    monkeypatch.setattr(mod, "map_dataframe_genes", server_path_error)
    status = run()
    assert status["status"] == "failed"
    assert SERVER_PATH not in json.dumps(status)
    assert SERVER_PATH in capsys.readouterr().err


def test_callback_ortholog_messages_for_the_user_are_kept(mod, monkeypatch, tmp_path):
    """Regression for code-scanning alert 422: the messages the ortholog step writes for the user still reach the job status."""
    run = start_callback(mod, monkeypatch, tmp_path, genecart_organism=1, dataset_organism=2)
    monkeypatch.setattr(mod, "get_ortholog_file", lambda *args: None)
    status = run()
    assert status["status"] == "failed"
    assert status["error"] == "Could not find an orthologous mapping file between the gene list organism and the dataset organism."


@pytest.mark.parametrize("failing_step", ["connect", "publish"])
def test_queue_error_text_is_logged_not_returned(mod, monkeypatch, tmp_path, capsys, failing_step):
    """Regression for code-scanning alert 422: a RabbitMQ error fails the job with a fixed message; the exception goes to the server log only."""
    import configparser

    from flask import Flask
    from flask_restful import Api

    queue_error = f"Connection to '{SERVER_PATH}' refused"

    class FakeConnection:
        def __init__(self, **kwargs):
            if failing_step == "connect":
                raise OSError(queue_error)

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

        def open_channel(self):
            pass

        def publish(self, **kwargs):
            raise OSError(queue_error)

    monkeypatch.setitem(sys.modules, "gearqueue", types.SimpleNamespace(Connection=FakeConnection))
    config = configparser.ConfigParser()
    config.read_dict({"projectR_service": {"queue_enabled": "true", "queue_host": "localhost"}})
    monkeypatch.setattr(mod.this, "servercfg", config)
    monkeypatch.setattr(mod, "JOB_STATUS_DIR", tmp_path / "projections" / "job_status")
    monkeypatch.setattr(mod, "CHUNK_OUTPUTS_DIR", tmp_path / "projections" / "chunk_outputs")

    app = Flask(__name__)
    Api(app).add_resource(mod.ProjectR, "/projectr/<dataset_id>")
    resp = app.test_client().post("/projectr/DS1", json={
        "genecart_id": "GC1", "scope": "weighted-list", "algorithm": "nmf", "projection_id": "P1",
    })
    status = resp.get_json()
    assert status["status"] == "failed"
    assert SERVER_PATH not in resp.get_data(as_text=True)
    assert SERVER_PATH in capsys.readouterr().err


# #1416: gene lists matched to the IDs the dataset actually uses

MOUSE, CHICKEN, RAT = 1, 5, 6

GENE_COLUMNS = ["ensembl_id", "ensembl_release", "organism_id", "gene_symbol"]

# Rat genes from two Ensembl releases. Atoh1 and Myo7a changed ID in release 116; Pou4f3 did not.
RAT_GENES = [
    ("ENSRNOG00000000001", 94, RAT, "Atoh1"),
    ("ENSRNOG00000000101", 116, RAT, "Atoh1"),
    ("ENSRNOG00000000002", 94, RAT, "Pou4f3"),
    ("ENSRNOG00000000002", 116, RAT, "Pou4f3"),
    ("ENSRNOG00000000003", 94, RAT, "Myo7a"),
    ("ENSRNOG00000000103", 116, RAT, "Myo7a"),
]
RAT_SYMBOLS = ["Atoh1", "Pou4f3", "Myo7a"]
RAT_94_IDS = ["ENSRNOG00000000001", "ENSRNOG00000000002", "ENSRNOG00000000003"]
RAT_116_IDS = ["ENSRNOG00000000101", "ENSRNOG00000000002", "ENSRNOG00000000103"]

# Chicken genes loaded from GenBank (NCBI Gene IDs, stored under a positive release by the old
# loader) and from Ensembl 116
CHICKEN_GENES = [
    ("395707", 104, CHICKEN, "ATP2A3"),
    ("396255", 104, CHICKEN, "CALB2"),
    ("422007", 104, CHICKEN, "OTOF"),
    ("ENSGALG00010000001", 116, CHICKEN, "ATP2A3"),
    ("ENSGALG00010000002", 116, CHICKEN, "CALB2"),
    ("ENSGALG00010000003", 116, CHICKEN, "OTOF"),
]
CHICKEN_SYMBOLS = ["ATP2A3", "CALB2", "OTOF"]

MOUSE_GENES = [
    ("ENSMUSG00000000001", 116, MOUSE, "Atoh1"),
    ("ENSMUSG00000000002", 116, MOUSE, "Pou4f3"),
]


class FakeGeneDb:
    """
    The gene table in an in-memory SQLite database, standing in for MySQL so the test
    doesn't depend on how the code words its queries. Records every query it runs.
    """

    def __init__(self, rows):
        import sqlite3

        self.db = sqlite3.connect(":memory:")
        # gene_symbol compares case-insensitively, like MySQL's latin1 collation
        self.db.execute(
            "CREATE TABLE gene (id INTEGER PRIMARY KEY, ensembl_id TEXT, ensembl_version TEXT, ensembl_release INTEGER,"
            " genbank_acc TEXT, organism_id INTEGER, molecule TEXT, start INTEGER, stop INTEGER,"
            " gene_symbol TEXT COLLATE NOCASE, product TEXT, biotype TEXT)"
        )
        self.db.executemany(
            "INSERT INTO gene ({}) VALUES (?, ?, ?, ?)".format(", ".join(GENE_COLUMNS)), rows
        )
        self.queries = []

    def gene_table_queries(self):
        import re
        return [qry for qry in self.queries if re.search(r"\bFROM\s+gene\b(?!_)", qry, re.IGNORECASE)]

    def connection(self):
        fake_db = self

        class Cursor:
            def __init__(self, use_dict=False):
                self.cursor = fake_db.db.cursor()
                self.use_dict = use_dict

            def execute(self, qry, params=()):
                fake_db.queries.append(qry)
                self.cursor.execute(qry.replace("%s", "?"), tuple(params or ()))

            @property
            def column_names(self):
                return tuple(col[0] for col in self.cursor.description)

            def _row(self, row):
                if row is None or not self.use_dict:
                    return row
                return dict(zip([col[0] for col in self.cursor.description], row))

            def fetchall(self):
                return [self._row(row) for row in self.cursor.fetchall()]

            def fetchone(self):
                return self._row(self.cursor.fetchone())

            def __iter__(self):
                return iter(self.fetchall())

            def close(self):
                pass

        class Connection:
            def get_cursor(self, use_dict=False):
                return Cursor(use_dict)

            def commit(self):
                pass

            def close(self):
                pass

        return Connection()


def run_projection(mod, monkeypatch, tmp_path, *, gene_rows, dataset_ids, dataset_organism,
                   symbols=None, cart_organism=None, weighted_cart=None, orthomap_rows=None,
                   dataset_symbols=None):
    """
    Run projectr_callback against a dataset with no samples, so it stops right after matching
    the gene list to the dataset and reports the counts. Returns (status, fake gene table).

    dataset_symbols, if given, becomes the dataset's var gene_symbol column.
    """
    anndata = pytest.importorskip("anndata")
    import numpy as np
    from gear import orthology

    job_status_dir = tmp_path / "projections" / "job_status"
    job_status_dir.mkdir(parents=True)
    (tmp_path / "projections" / "by_dataset" / "DS1").mkdir(parents=True)
    monkeypatch.setattr(mod, "JOB_STATUS_DIR", job_status_dir)

    gene_db = FakeGeneDb(gene_rows)
    monkeypatch.setattr(mod.geardb, "Connection", gene_db.connection)

    cart_organism = cart_organism or dataset_organism
    genecart = types.SimpleNamespace(id=1, organism_id=cart_organism, genes=[], get_gene_counts=lambda: None)
    if weighted_cart is None:
        scope, algorithm = "unweighted-list", "pca"
        genecart.num_genes = len(symbols)
        genecart.get_genes = lambda: setattr(genecart, "genes", list(symbols))
    else:
        scope, algorithm = "weighted-list", "nmf"
        genecart.num_genes = weighted_cart.count("\n") - 1
        (tmp_path / "carts" / "cart.GC1.tab").write_text(weighted_cart)

    if orthomap_rows is not None:
        orthomap_df = pd.DataFrame(orthomap_rows, columns=["id1", "gs1", "id2", "gs2", "algorithms_match_count"])
        monkeypatch.setattr(mod, "get_ortholog_file", lambda *args: "orthomap.hdf5")
        monkeypatch.setattr(orthology, "create_orthology_df", lambda path: orthomap_df.copy())

    dataset = types.SimpleNamespace(organism_id=dataset_organism, dtype="single-cell-rnaseq")
    var = pd.DataFrame(index=dataset_ids)
    if dataset_symbols is not None:
        var["gene_symbol"] = dataset_symbols
    no_samples = anndata.AnnData(X=np.zeros((0, len(dataset_ids))), var=var)
    analysis = types.SimpleNamespace(dataset_path=tmp_path / "DS1.h5ad", get_adata=lambda **kwargs: no_samples)
    monkeypatch.setattr(mod.geardb, "get_gene_cart_by_share_id", lambda share_id: genecart)
    monkeypatch.setattr(mod.geardb, "get_dataset_by_id", lambda dataset_id: dataset)
    monkeypatch.setattr(mod, "get_analysis", lambda *args, **kwargs: analysis)

    status = mod.projectr_callback("DS1", "GC1", "P1", "session", scope, algorithm, False, False)
    return status, gene_db


@pytest.mark.parametrize("gene_rows, symbols, dataset_ids, organism", [
    pytest.param(RAT_GENES, RAT_SYMBOLS, RAT_94_IDS, RAT, id="rat dataset on release 94"),
    pytest.param(RAT_GENES, RAT_SYMBOLS, RAT_116_IDS, RAT, id="rat dataset on release 116"),
    pytest.param(CHICKEN_GENES, CHICKEN_SYMBOLS, ["395707", "396255", "422007"], CHICKEN,
                 id="chicken dataset indexed by NCBI Gene IDs"),
])
def test_unweighted_list_matches_ids_from_the_datasets_release(mod, monkeypatch, tmp_path, gene_rows, symbols, dataset_ids, organism):
    """Regression for #1416: an unweighted list's symbols match the IDs the dataset uses, whichever annotation release it was built on, not only the newest release."""
    status, _ = run_projection(mod, monkeypatch, tmp_path, gene_rows=gene_rows, symbols=symbols,
                               dataset_ids=dataset_ids, dataset_organism=organism)

    assert status["result"]["num_common_genes"] == 3
    assert status["result"]["num_genecart_genes"] == 3


def test_unweighted_symbol_with_ids_from_two_releases_counts_once(mod, monkeypatch, tmp_path):
    """Regression for #1416: when a dataset holds a symbol's IDs from two releases, the symbol still counts once."""
    status, _ = run_projection(mod, monkeypatch, tmp_path, gene_rows=RAT_GENES, symbols=RAT_SYMBOLS,
                               dataset_ids=RAT_94_IDS + ["ENSRNOG00000000101", "ENSRNOG00000000103"],
                               dataset_organism=RAT)

    assert status["result"]["num_common_genes"] == 3
    assert status["result"]["num_genecart_genes"] == 3


def test_unweighted_list_looks_up_genes_in_one_query(mod, monkeypatch, tmp_path):
    """Regression for #1416: the list's symbols are looked up in a single gene table query, not one per symbol or per release."""
    _, gene_db = run_projection(mod, monkeypatch, tmp_path, gene_rows=RAT_GENES, symbols=RAT_SYMBOLS,
                                dataset_ids=RAT_94_IDS, dataset_organism=RAT)

    assert len(gene_db.gene_table_queries()) == 1


# Mouse-to-rat orthology rows. The map holds both of Atoh1's rat IDs, the newer one first.
MOUSE_TO_RAT = [
    ("ENSMUSG00000000001", "Atoh1", "ENSRNOG00000000101", "Atoh1", 10),
    ("ENSMUSG00000000001", "Atoh1", "ENSRNOG00000000001", "Atoh1", 10),
    ("ENSMUSG00000000002", "Pou4f3", "ENSRNOG00000000002", "Pou4f3", 10),
]


def test_cross_species_unweighted_list_matches_ids_the_dataset_uses(mod, monkeypatch, tmp_path):
    """Regression for #1416: a mouse unweighted list projected onto a rat dataset matches whichever of a gene's rat IDs the dataset uses."""
    status, _ = run_projection(mod, monkeypatch, tmp_path, gene_rows=MOUSE_GENES, symbols=["Atoh1", "Pou4f3"],
                               cart_organism=MOUSE, dataset_ids=RAT_94_IDS, dataset_organism=RAT,
                               orthomap_rows=MOUSE_TO_RAT)

    assert status["result"]["num_common_genes"] == 2
    assert status["result"]["num_genecart_genes"] == 2


def test_cross_species_weighted_list_matches_ids_the_dataset_uses(mod, monkeypatch, tmp_path):
    """Regression for #1416: a mouse weighted list projected onto a rat dataset matches whichever of a gene's rat IDs the dataset uses."""
    cart = "gene_id\tgene_sym\tP1\nENSMUSG00000000001\tAtoh1\t0.5\nENSMUSG00000000002\tPou4f3\t0.1\n"
    status, _ = run_projection(mod, monkeypatch, tmp_path, gene_rows=MOUSE_GENES, weighted_cart=cart,
                               cart_organism=MOUSE, dataset_ids=RAT_94_IDS, dataset_organism=RAT,
                               orthomap_rows=MOUSE_TO_RAT)

    assert status["result"]["num_common_genes"] == 2
    assert status["result"]["num_genecart_genes"] == 2


def test_cross_species_gene_with_two_orthologs_in_dataset_counts_once(mod, monkeypatch, tmp_path):
    """Regression for #1416: a source gene whose orthologs are both in the dataset still counts once."""
    status, _ = run_projection(mod, monkeypatch, tmp_path, gene_rows=MOUSE_GENES, symbols=["Atoh1", "Pou4f3"],
                               cart_organism=MOUSE, dataset_ids=RAT_94_IDS + ["ENSRNOG00000000101"],
                               dataset_organism=RAT, orthomap_rows=MOUSE_TO_RAT)

    assert status["result"]["num_common_genes"] == 2
    assert status["result"]["num_genecart_genes"] == 2


# A rat symbol with two IDs in the same release (an alt-haplotype or patch copy)
RAT_TWO_IDS_ONE_RELEASE = [
    ("ENSRNOG00000000201", 116, RAT, "Tecta"),
    ("ENSRNOG00000000202", 116, RAT, "Tecta"),
]


@pytest.mark.parametrize("gene_rows", [
    pytest.param(RAT_TWO_IDS_ONE_RELEASE, id="lower ID stored first"),
    pytest.param(RAT_TWO_IDS_ONE_RELEASE[::-1], id="higher ID stored first"),
])
def test_unweighted_same_release_ids_are_ordered_by_id(mod, monkeypatch, gene_rows):
    """Regression for #1416: a symbol's IDs from the same release are ordered highest ID first, whatever order the database returns them in, so the same ID wins each run."""
    gene_db = FakeGeneDb(gene_rows)
    monkeypatch.setattr(mod.geardb, "Connection", gene_db.connection)
    genecart = types.SimpleNamespace(organism_id=RAT, genes=[])
    genecart.get_genes = lambda: setattr(genecart, "genes", ["Tecta"])

    loading_df = mod.create_unweighted_loading_df(genecart)

    assert loading_df["dataRowNames"].tolist() == ["ENSRNOG00000000202", "ENSRNOG00000000201"]


# Datasets indexed on gene symbols. Some older uploads (e.g. 2023 chicken datasets) kept their
# symbols as the var index, beside a gene_symbol column. The dataset files are left as they
# are; projections map the symbols to Ensembl IDs in memory.

CHICKEN_116_GENES = [
    ("ENSGALG00010000011", 116, CHICKEN, "ATOH1"),
    ("ENSGALG00010000012", 116, CHICKEN, "POU4F3"),
    ("ENSGALG00010000013", 116, CHICKEN, "OTOF"),
]
CHICKEN_SYMBOL_INDEX = ["ATOH1", "POU4F3", "OTOF", "NOVEL1"]

MOUSE_TO_CHICKEN = [
    ("ENSMUSG00000000001", "Atoh1", "ENSGALG00010000011", "ATOH1", 4),
    ("ENSMUSG00000000002", "Pou4f3", "ENSGALG00010000012", "POU4F3", 4),
]


def test_cross_species_list_matches_dataset_indexed_on_symbols(mod, monkeypatch, tmp_path):
    """A mouse unweighted list projected onto a chicken dataset indexed on gene symbols matches through the symbols' Ensembl IDs."""
    status, _ = run_projection(mod, monkeypatch, tmp_path, gene_rows=MOUSE_GENES + CHICKEN_116_GENES,
                               symbols=["Atoh1", "Pou4f3"], cart_organism=MOUSE,
                               dataset_ids=CHICKEN_SYMBOL_INDEX, dataset_symbols=CHICKEN_SYMBOL_INDEX,
                               dataset_organism=CHICKEN, orthomap_rows=MOUSE_TO_CHICKEN)

    assert status["result"]["num_common_genes"] == 2
    assert status["result"]["num_genecart_genes"] == 2
    assert status["result"]["num_dataset_genes"] == 4


def test_same_species_list_matches_dataset_indexed_on_symbols(mod, monkeypatch, tmp_path):
    """A chicken unweighted list projected onto a chicken dataset indexed on gene symbols matches through the symbols' Ensembl IDs."""
    status, _ = run_projection(mod, monkeypatch, tmp_path, gene_rows=CHICKEN_116_GENES,
                               symbols=["POU4F3", "OTOF"], dataset_ids=CHICKEN_SYMBOL_INDEX,
                               dataset_symbols=CHICKEN_SYMBOL_INDEX, dataset_organism=CHICKEN)

    assert status["result"]["num_common_genes"] == 2
    assert status["result"]["num_genecart_genes"] == 2


def test_dataset_indexed_on_ids_is_not_remapped(mod, monkeypatch, tmp_path):
    """A dataset indexed on Ensembl IDs, with a gene_symbol column, is matched on its own IDs: the only gene table query is the gene list's."""
    status, gene_db = run_projection(mod, monkeypatch, tmp_path, gene_rows=RAT_GENES, symbols=RAT_SYMBOLS,
                                     dataset_ids=RAT_94_IDS, dataset_symbols=RAT_SYMBOLS, dataset_organism=RAT)

    assert status["result"]["num_common_genes"] == 3
    assert len(gene_db.gene_table_queries()) == 1


def test_symbol_index_with_no_matching_release_still_reports_counts(mod, monkeypatch, tmp_path):
    """If none of a symbol-indexed dataset's symbols are in the gene table, the projection reports no common genes rather than failing."""
    status, _ = run_projection(mod, monkeypatch, tmp_path, gene_rows=CHICKEN_116_GENES,
                               symbols=["POU4F3"], dataset_ids=["NOVEL1", "NOVEL2"],
                               dataset_symbols=["NOVEL1", "NOVEL2"], dataset_organism=CHICKEN)

    assert status["result"]["num_common_genes"] == 0
    assert status["result"]["num_genecart_genes"] == 1


# Chicken's gene table holds NCBI Gene IDs under release 104 and older Ensembl IDs under
# releases 84-94. A 2023 dataset built on NCBI annotation matches release 104's symbols best,
# but the mouse-to-chicken orthology map uses release 116 IDs.
CHICKEN_MIXED_RELEASES = [
    ("ENSGALG00000000011", 94, CHICKEN, "ATOH1"),
    ("ENSGALG00000000012", 94, CHICKEN, "POU4F3"),
    ("396001", 104, CHICKEN, "ATOH1"),
    ("396002", 104, CHICKEN, "POU4F3"),
    ("396003", 104, CHICKEN, "OTOF"),
    ("396004", 104, CHICKEN, "CALB2"),
    ("ENSGALG00010000011", 116, CHICKEN, "ATOH1"),
    ("ENSGALG00010000012", 116, CHICKEN, "POU4F3"),
]
CHICKEN_NCBI_ERA_SYMBOLS = ["ATOH1", "POU4F3", "OTOF", "CALB2"]


def test_symbol_index_matches_the_ids_the_gene_list_uses(mod, monkeypatch, tmp_path):
    """A symbol-indexed chicken dataset whose symbols best match another release's IDs still matches the mouse list's release 116 orthologs."""
    status, _ = run_projection(mod, monkeypatch, tmp_path, gene_rows=MOUSE_GENES + CHICKEN_MIXED_RELEASES,
                               symbols=["Atoh1", "Pou4f3"], cart_organism=MOUSE,
                               dataset_ids=CHICKEN_NCBI_ERA_SYMBOLS, dataset_symbols=CHICKEN_NCBI_ERA_SYMBOLS,
                               dataset_organism=CHICKEN, orthomap_rows=MOUSE_TO_CHICKEN)

    assert status["result"]["num_common_genes"] == 2
    assert status["result"]["num_genecart_genes"] == 2


def test_symbol_index_matches_same_species_list_from_several_releases(mod, monkeypatch, tmp_path):
    """A chicken list whose symbols have IDs in several releases matches a symbol-indexed chicken dataset once per gene."""
    status, _ = run_projection(mod, monkeypatch, tmp_path, gene_rows=CHICKEN_MIXED_RELEASES,
                               symbols=["POU4F3", "OTOF"], dataset_ids=CHICKEN_NCBI_ERA_SYMBOLS,
                               dataset_symbols=CHICKEN_NCBI_ERA_SYMBOLS, dataset_organism=CHICKEN)

    assert status["result"]["num_common_genes"] == 2
    assert status["result"]["num_genecart_genes"] == 2


def test_symbol_index_matches_gene_list_symbols_in_another_case(mod, monkeypatch, tmp_path):
    """A symbol-indexed dataset whose symbols differ in case from the gene table's still matches."""
    dataset_symbols = ["Atoh1", "Pou4f3", "Otof"]
    status, _ = run_projection(mod, monkeypatch, tmp_path, gene_rows=MOUSE_GENES + CHICKEN_116_GENES,
                               symbols=["Atoh1", "Pou4f3"], cart_organism=MOUSE,
                               dataset_ids=dataset_symbols, dataset_symbols=dataset_symbols,
                               dataset_organism=CHICKEN, orthomap_rows=MOUSE_TO_CHICKEN)

    assert status["result"]["num_common_genes"] == 2
