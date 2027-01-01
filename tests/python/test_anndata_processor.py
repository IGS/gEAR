"""
In-process tests for gear.anndata_processor.AnndataProcessor on MEX and 3-tab archive uploads.

Each test uses tmp_path as the uploads base directory, with a staging area at
tmp_path/sess/SHARE holding the uploaded archive (saved as SHARE.<extension>, as
store_expression_dataset.cgi does) and a metadata.json.
"""

import gzip
import io
import json
import shutil
import sys
import tarfile
import zipfile
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import pytest

import gear.anndata_processor as ap

SHARE_UID = "SHARE"
MEX_FILES = ("matrix.mtx", "barcodes.tsv", "genes.tsv")


# ---------------------------------------------------------------------------
# Fixtures and helpers
# ---------------------------------------------------------------------------

@pytest.fixture
def staging(tmp_path, monkeypatch) -> Path:
    """A staging area (tmp_path/sess/SHARE) under a temporary uploads base directory."""
    monkeypatch.setattr(ap, "UPLOADS_BASE_DIR", tmp_path)
    path = tmp_path / "sess" / SHARE_UID
    path.mkdir(parents=True)
    (path / "metadata.json").write_text("{}")
    return path


@pytest.fixture(scope="module")
def mex_members() -> dict[str, bytes]:
    """The contents of the MEX example's matrix.mtx, barcodes.tsv and genes.tsv, keyed by name."""
    from conftest import USER_TEMPLATES

    with tarfile.open(USER_TEMPLATES / "example_mex.tar") as tf:
        return {name: tf.extractfile(name).read() for name in MEX_FILES}


def make_processor(staging: Path) -> ap.AnndataProcessor:
    return ap.AnndataProcessor("job-1", SHARE_UID, staging, staging / "status.json", "DS")


def run(staging: Path) -> dict:
    return make_processor(staging).process("mex_3tab")


def write_tar(path: Path, members: dict[str, bytes], gzipped: bool = False) -> Path:
    with tarfile.open(path, "w:gz" if gzipped else "w") as tf:
        for name, data in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tf.addfile(info, io.BytesIO(data))
    return path


def write_zip(path: Path, members: dict[str, bytes]) -> Path:
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for name, data in members.items():
            zf.writestr(name, data)
    return path


def read_h5ad(staging: Path) -> anndata.AnnData:
    return anndata.read_h5ad(staging / f"{SHARE_UID}.h5ad")


def assert_success(result: dict, staging: Path) -> None:
    assert result["success"] == 1, result
    assert not result.get("cancelled")
    status = json.loads((staging / "status.json").read_text())
    assert status["status"] == "complete"
    assert status["progress"] == 100
    metadata = json.loads((staging / "metadata.json").read_text())
    assert "questionable_obs_columns" in metadata
    assert "obs_dtype_reviewed" in metadata
    assert isinstance(metadata["primary_variable_candidates"], dict)


def assert_mex_example(adata: anndata.AnnData) -> None:
    assert adata.shape == (150, 27998)
    assert adata.var.index[0] == "ENSMUSG00000051951"
    assert "gene_symbol" in adata.var.columns
    assert adata.var["gene_symbol"].iloc[0] == "Xkr4"


def assert_cancelled(result: dict, staging: Path) -> None:
    assert result["success"] == 0, result
    assert result.get("cancelled") is True, result
    assert "deleted" in result["message"]
    assert not staging.exists(), "the deleted staging directory was recreated"


# ---------------------------------------------------------------------------
# MEX uploads
# ---------------------------------------------------------------------------

def test_mex_plain_tar(staging, example_mex_tar):
    shutil.copy(example_mex_tar, staging / "SHARE.tar")
    result = run(staging)
    assert_success(result, staging)
    assert_mex_example(read_h5ad(staging))


def test_mex_files_nested_in_folder(staging, mex_members):
    write_tar(
        staging / "SHARE.tar",
        {f"filtered_feature_bc_matrix/{name}": data for name, data in mex_members.items()},
    )
    result = run(staging)
    assert_success(result, staging)
    assert_mex_example(read_h5ad(staging))


def test_mex_cellranger_v3_gzipped_files(staging, mex_members):
    features = "".join(
        f"{line}\tGene Expression\n"
        for line in mex_members["genes.tsv"].decode().splitlines()
        if line
    ).encode()
    write_tar(
        staging / "SHARE.tar.gz",
        {
            "filtered_feature_bc_matrix/matrix.mtx.gz": gzip.compress(mex_members["matrix.mtx"]),
            "filtered_feature_bc_matrix/barcodes.tsv.gz": gzip.compress(mex_members["barcodes.tsv"]),
            "filtered_feature_bc_matrix/features.tsv.gz": gzip.compress(features),
        },
        gzipped=True,
    )
    result = run(staging)
    assert_success(result, staging)
    adata = read_h5ad(staging)
    assert_mex_example(adata)
    assert "feature_types" in adata.var.columns
    assert (adata.var["feature_types"] == "Gene Expression").all()


def test_mex_zip(staging, mex_members):
    write_zip(staging / "SHARE.zip", mex_members)
    result = run(staging)
    assert_success(result, staging)
    assert_mex_example(read_h5ad(staging))


def test_mex_gzipped_tar_named_tar(staging, mex_members):
    write_tar(staging / "SHARE.tar", mex_members, gzipped=True)
    with open(staging / "SHARE.tar", "rb") as fh:
        assert fh.read(2) == b"\x1f\x8b"  # really gzipped
    result = run(staging)
    assert_success(result, staging)
    assert_mex_example(read_h5ad(staging))


def test_mex_plain_tar_named_tar_gz(staging, example_mex_tar):
    shutil.copy(example_mex_tar, staging / "SHARE.tar.gz")
    result = run(staging)
    assert_success(result, staging)
    assert_mex_example(read_h5ad(staging))


# ---------------------------------------------------------------------------
# 3-tab uploads
# ---------------------------------------------------------------------------

def test_threetab_tar_gz(staging, example_3tab_tar_gz):
    shutil.copy(example_3tab_tar_gz, staging / "SHARE.tar.gz")
    result = run(staging)
    assert_success(result, staging)
    assert read_h5ad(staging).shape == (24, 31407)


def test_threetab_decompressed_plain_tar(staging, example_3tab_tar_gz):
    (staging / "SHARE.tar").write_bytes(gzip.decompress(example_3tab_tar_gz.read_bytes()))
    assert tarfile.is_tarfile(staging / "SHARE.tar")
    result = run(staging)
    assert_success(result, staging)
    assert read_h5ad(staging).shape == (24, 31407)


def test_threetab_ontology_names_added(staging, example_3tab_tar_gz, monkeypatch):
    """Ontology term IDs in the observations get a name column, and are listed in metadata.json (#422)."""
    from gear import ontology, ontology_terms
    monkeypatch.setattr(ontology_terms, "_read_cache", lambda term_ids: {})
    monkeypatch.setattr(ontology_terms, "_write_cache", lambda labels: None)
    monkeypatch.setattr(ontology_terms, "_fetch_from_ols", lambda term_ids: {"UBERON:0002227": "spiral organ of cochlea"})
    monkeypatch.setattr(ontology, "get_recommended_obs_columns", lambda: ["tissue_ontology", "age_value"])

    with tarfile.open(example_3tab_tar_gz) as tf:
        members = {m.name: tf.extractfile(m).read() for m in tf.getmembers() if m.isfile()}
    lines = members["observations.tab"].decode().splitlines()
    lines = [lines[0] + "\ttissue_ontology"] + [line + "\tUBERON:0002227" for line in lines[1:]]
    members["observations.tab"] = ("\n".join(lines) + "\n").encode()
    write_tar(staging / "SHARE.tar.gz", members, gzipped=True)

    assert_success(run(staging), staging)
    adata = read_h5ad(staging)
    assert set(adata.obs["tissue_ontology_name"]) == {"spiral organ of cochlea"}
    metadata = json.loads((staging / "metadata.json").read_text())
    assert metadata["ontology_terms"] == {"tissue_type": ["UBERON:0002227"]}
    assert len(metadata["sample_metadata_warnings"]) == 1 and "age_value" in metadata["sample_metadata_warnings"][0]


# ---------------------------------------------------------------------------
# Bad or missing archives
# ---------------------------------------------------------------------------

def test_not_an_archive(staging):
    (staging / "SHARE.tar").write_bytes(b"hello")
    result = run(staging)
    assert result["success"] == 0
    assert not result.get("cancelled")
    assert result["message"].startswith("The uploaded archive could not be read")
    assert "tar -tf" in result["message"]
    status = json.loads((staging / "status.json").read_text())
    assert status["status"] == "error"



def truncated(data: bytes, fraction: float) -> bytes:
    return data[: int(len(data) * fraction)]


@pytest.mark.parametrize("fraction", [0.3, 0.9, 0.99])
@pytest.mark.parametrize("extension, archive", [
    ("tar.gz", lambda members, path: write_tar(path, members, gzipped=True)),
    ("tar", lambda members, path: write_tar(path, members)),
    ("zip", lambda members, path: write_zip(path, members)),
])
def test_truncated_archive_is_reported_as_incomplete(staging, tmp_path, mex_members, extension, archive, fraction):
    """An archive cut short (#1032, #1033) explains the likely cause instead of an internal error."""
    full = archive(mex_members, tmp_path / f"full.{extension}").read_bytes()
    (staging / f"SHARE.{extension}").write_bytes(truncated(full, fraction))

    result = run(staging)
    assert result["success"] == 0
    assert not result.get("cancelled")
    message = result["message"]
    assert "internal error" not in message
    assert message.startswith("The uploaded archive")
    assert ("unzip -t" if extension == "zip" else "tar -tf") in message
    status = json.loads((staging / "status.json").read_text())
    assert status["status"] == "error" and status["message"] == message


def test_truncated_tar_gz_says_incomplete(staging, tmp_path, mex_members):
    full = write_tar(tmp_path / "full.tar.gz", mex_members, gzipped=True).read_bytes()
    (staging / "SHARE.tar.gz").write_bytes(truncated(full, 0.9))
    assert run(staging)["message"].startswith("The uploaded archive appears to be incomplete")

def test_missing_archive(staging):
    result = run(staging)
    assert result["success"] == 0
    assert not result.get("cancelled")
    assert "could not be found" in result["message"]


def test_staging_area_outside_uploads_dir_is_rejected(tmp_path, monkeypatch):
    monkeypatch.setattr(ap, "UPLOADS_BASE_DIR", tmp_path / "uploads")
    outside = tmp_path / "elsewhere"
    outside.mkdir()
    with pytest.raises(ap.ProcessingError, match="Invalid staging area path"):
        make_processor(outside)


# ---------------------------------------------------------------------------
# Cancellation: the user deletes the upload (staging directory) mid-processing
# ---------------------------------------------------------------------------

def _delete_after_first_call(monkeypatch, owner, attr, staging: Path) -> list:
    """Wrap owner.attr so it runs normally, then removes the staging directory after the first call."""
    original = getattr(owner, attr)
    calls = []

    def wrapper(*args, **kwargs):
        value = original(*args, **kwargs)
        calls.append(args)
        if len(calls) == 1:
            shutil.rmtree(staging)
        return value

    monkeypatch.setattr(owner, attr, wrapper)
    return calls


def test_cancel_during_tar_extraction(staging, example_mex_tar, monkeypatch):
    shutil.copy(example_mex_tar, staging / "SHARE.tar")
    calls = _delete_after_first_call(monkeypatch, tarfile.TarFile, "extract", staging)
    result = run(staging)
    assert_cancelled(result, staging)
    assert len(calls) == 1, "extraction continued after the upload was deleted"


def test_cancel_during_zip_extraction(staging, mex_members, monkeypatch):
    write_zip(staging / "SHARE.zip", mex_members)
    calls = _delete_after_first_call(monkeypatch, zipfile.ZipFile, "extract", staging)
    result = run(staging)
    assert_cancelled(result, staging)
    assert len(calls) == 1, "extraction continued after the upload was deleted"


def test_cancel_during_obs_sanitizing(staging, example_mex_tar, monkeypatch):
    shutil.copy(example_mex_tar, staging / "SHARE.tar")
    original = ap.standardize_and_sanitize_obs

    def delete_then_sanitize(obs):
        shutil.rmtree(staging)
        return original(obs)

    monkeypatch.setattr(ap, "standardize_and_sanitize_obs", delete_then_sanitize)
    result = run(staging)
    assert_cancelled(result, staging)


def test_status_updates_never_recreate_deleted_staging_dir(staging):
    processor = make_processor(staging)
    processor._update_status("processing", "started")
    assert (staging / "status.json").is_file()

    shutil.rmtree(staging)

    processor._update_status("error", "should not be written")
    processor._write_status_file()
    assert not staging.exists()

    with pytest.raises(ap.UploadCancelledError):
        processor._update_progress(50, "should not be written")
    assert not staging.exists()

    assert processor._cancelled_result()["cancelled"] is True


# ---------------------------------------------------------------------------
# A fake gene table and MyGene, for mapping gene symbols to Ensembl IDs
# ---------------------------------------------------------------------------

MOUSE_TAXON = "10090"
MOUSE = 1
# (organism ID, Ensembl release) -> [(ensembl_id, gene_symbol)]
GENE_TABLE = {
    (MOUSE, 116): [("ENSMUSG00000000001", "Atoh1"), ("ENSMUSG00000000002", "Pou4f3")],
}
# Genes MyGene.info knows that the gene table doesn't
MYGENE = {"Otof": "ENSMUSG00000000099"}


class FakeGeneTable:
    """Answers gear.utils.gene_mapping's gene table queries from GENE_TABLE and records them."""

    def __init__(self, rows):
        self.rows = rows
        self.queries = []

    def connection(self):
        table = self

        class Cursor:
            column_names = ()

            def execute(self, query, params):
                table.queries.append(query)
                organism_id = params[0]
                if "DISTINCT ensembl_release" in query:
                    self.column_names = ("ensembl_release",)
                    self.result = sorted({(release,) for (org, release) in table.rows if org == organism_id})
                else:
                    self.column_names = ("ensembl_id", "gene_symbol")
                    self.result = list(table.rows.get((organism_id, params[1]), []))

            def fetchall(self):
                return self.result

            def close(self):
                pass

        class Connection:
            def get_cursor(self, use_dict=False):
                return Cursor()

            def close(self):
                pass

        return Connection()


@pytest.fixture
def gene_table(monkeypatch) -> FakeGeneTable:
    """Mouse uploads look genes up in GENE_TABLE, then MYGENE for the rest."""
    table = FakeGeneTable(dict(GENE_TABLE))
    monkeypatch.setattr(ap.geardb, "Connection", table.connection)
    monkeypatch.setattr(ap.geardb, "get_organism_id_by_taxon_id",
                        lambda taxon_id: MOUSE if str(taxon_id) == MOUSE_TAXON else None)
    monkeypatch.setattr(ap, "map_gene_symbols_via_mygene",
                        lambda symbols, taxid, verbose=False: {s: MYGENE[s] for s in symbols if s in MYGENE})
    return table


def read_metadata(staging: Path) -> dict:
    return json.loads((staging / "metadata.json").read_text())


# ---------------------------------------------------------------------------
# RDS / Seurat uploads
# ---------------------------------------------------------------------------
# rpy2 and R aren't installed for the tests, so gear.seuratuploader is imported with rpy2
# stubbed out. Only the R step (seurat_to_anndata) and the network gene mapping are replaced;
# the processor and layer_to_X run as in production.

@pytest.fixture
def seurat_uploader(monkeypatch):
    """gear.seuratuploader imported with its rpy2 imports stubbed."""
    from unittest import mock

    for name in (
        "rpy2",
        "rpy2.rinterface_lib",
        "rpy2.rinterface_lib.callbacks",
        "rpy2.robjects",
        "rpy2.robjects.packages",
    ):
        monkeypatch.setitem(sys.modules, name, mock.MagicMock())
    monkeypatch.delitem(sys.modules, "gear.seuratuploader", raising=False)
    import gear.seuratuploader as seurat_uploader

    monkeypatch.setattr(seurat_uploader, "genes_to_ensembl", lambda adata, taxid=None: adata)
    return seurat_uploader


def converted_seurat(layers: dict[str, np.ndarray], genes: list[str]) -> anndata.AnnData:
    """What anndataR writes for a Seurat object: no X, and each assay layer under its own name."""
    obs = pd.DataFrame({"cluster": ["a", "b", "a"]}, index=["c1", "c2", "c3"])
    var = pd.DataFrame(index=genes)
    return anndata.AnnData(obs=obs, var=var, layers=layers)


def run_seurat(staging: Path, seurat_uploader, monkeypatch, layers: dict[str, np.ndarray],
               genes: list[str] = ("Xkr4", "Sox17")) -> dict:
    (staging / f"{SHARE_UID}.rds").write_bytes(b"not read: the R step is replaced")
    (staging / "metadata.json").write_text(json.dumps({"sample_taxid": MOUSE_TAXON}))

    def fake_seurat_to_anndata(file_path, share_name, output_dir=".", progress_callback=None):
        output_path = Path(output_dir) / f"tmp_{share_name}.h5ad"
        converted_seurat(layers, list(genes)).write_h5ad(output_path)
        return str(output_path)

    monkeypatch.setattr(seurat_uploader, "seurat_to_anndata", fake_seurat_to_anndata)
    return make_processor(staging).process("rds")


COUNTS = np.array([[1, 0], [3, 2], [0, 5]], dtype=np.float32)
LOG_NORMALIZED = np.log1p(COUNTS)


def test_seurat_data_layer_becomes_x(staging, seurat_uploader, gene_table, monkeypatch):
    """The normalized "data" layer is used for expression values, never the raw counts."""
    result = run_seurat(
        staging, seurat_uploader, monkeypatch, {"counts": COUNTS, "data": LOG_NORMALIZED}
    )

    assert result["success"] == 1, result
    adata = read_h5ad(staging)
    np.testing.assert_allclose(np.asarray(adata.X), LOG_NORMALIZED)


@pytest.mark.parametrize(
    "layers, advice",
    [
        # NormalizeData() was never run on the object
        ({"counts": COUNTS}, "NormalizeData"),
        # Seurat v5 objects split by sample (split() or integration) without JoinLayers()
        ({"counts.1": COUNTS, "data.1": LOG_NORMALIZED, "data.2": LOG_NORMALIZED}, "JoinLayers"),
    ],
    ids=["not-normalized", "split-layers"],
)
def test_seurat_without_data_layer_is_explained(staging, seurat_uploader, gene_table, monkeypatch, layers, advice):
    """
    A Seurat object with no layer named "data" fails with a message that names the layers found
    and says how to fix the object, instead of "An unexpected internal error ... 'data'".
    """
    result = run_seurat(staging, seurat_uploader, monkeypatch, layers)

    assert result["success"] == 0, result
    message = result["message"]
    assert "unexpected internal error" not in message
    assert advice in message
    for layer_name in layers:
        assert layer_name in message

    status = json.loads((staging / "status.json").read_text())
    assert status["status"] == "error"
    assert status["message"] == message
    # The raw counts are never used as expression values in place of the missing "data" layer
    assert not (staging / f"{SHARE_UID}.h5ad").exists()


# ---------------------------------------------------------------------------
# H5AD uploads: mapping gene symbols to Ensembl IDs
# ---------------------------------------------------------------------------

def write_h5ad_upload(staging: Path, var: pd.DataFrame) -> None:
    adata = anndata.AnnData(X=np.ones((3, len(var)), dtype=np.float32), var=var)
    adata.write_h5ad(staging / f"{SHARE_UID}.h5ad")


@pytest.fixture
def symbol_mapping(monkeypatch) -> list:
    """Stand in for the gene table lookup: prefix each symbol with ENSFAKE. Returns the var frames it was given."""
    calls = []

    def fake_update(self, var_df):
        calls.append(var_df.copy())
        var_df = var_df.rename(columns={"gene_symbol": "gene_symbol_original"})
        var_df["gene_symbol"] = var_df.index
        var_df.index = "ENSFAKE" + var_df.index
        return var_df

    monkeypatch.setattr(ap.AnndataProcessor, "_update_var_with_ensembl_ids", fake_update)
    return calls


def test_h5ad_indexed_on_symbols_with_gene_symbol_column_is_mapped(staging, symbol_mapping):
    """An h5ad indexed on gene symbols is mapped to Ensembl IDs even when it also has a gene_symbol column."""
    symbols = ["POU4F3", "ATOH1", "OTOF"]
    write_h5ad_upload(staging, pd.DataFrame({"gene_symbol": symbols}, index=symbols))

    result = make_processor(staging).process("h5ad")

    assert result["success"] == 1, result
    adata = read_h5ad(staging)
    assert adata.var.index.tolist() == ["ENSFAKEPOU4F3", "ENSFAKEATOH1", "ENSFAKEOTOF"]
    assert adata.var["gene_symbol"].tolist() == symbols


def test_h5ad_indexed_on_ids_with_gene_symbol_column_is_kept(staging, symbol_mapping):
    """An h5ad already indexed on gene IDs, with a gene_symbol column, keeps its IDs and is not looked up."""
    ids = ["ENSGALG00010000011", "ENSGALG00010000012"]
    write_h5ad_upload(staging, pd.DataFrame({"gene_symbol": ["ATOH1", "POU4F3"]}, index=ids))

    result = make_processor(staging).process("h5ad")

    assert result["success"] == 1, result
    assert read_h5ad(staging).var.index.tolist() == ids
    assert symbol_mapping == []


def test_h5ad_with_repeated_symbols_in_index_is_kept(staging, symbol_mapping):
    """An h5ad indexed on symbols that repeat, with a gene_symbol column, is left as it was: the mapping can't drop the repeats in backed mode."""
    symbols = ["POU4F3", "POU4F3", "OTOF"]
    write_h5ad_upload(staging, pd.DataFrame({"gene_symbol": symbols}, index=symbols))

    result = make_processor(staging).process("h5ad")

    assert result["success"] == 1, result
    assert read_h5ad(staging).var.index.tolist() == symbols
    assert symbol_mapping == []


# ---------------------------------------------------------------------------
# Telling the uploader how genes were matched to Ensembl IDs (#1420)
# ---------------------------------------------------------------------------

def write_mouse_h5ad_upload(staging: Path, var: pd.DataFrame) -> None:
    (staging / "metadata.json").write_text(json.dumps({"sample_taxid": MOUSE_TAXON}))
    write_h5ad_upload(staging, var)


def test_h5ad_with_ensembl_id_column_is_indexed_on_it(staging, gene_table):
    """An h5ad indexed on symbols with a column of Ensembl IDs (like scanpy's gene_ids) is indexed on that column, without inferring a release; version suffixes are dropped."""
    symbols = ["Atoh1", "Pou4f3", "Otof"]
    gene_ids = ["ENSMUSG00000000001.3", "ENSMUSG00000000002.1", "ENSMUSG00000000003.2"]
    write_mouse_h5ad_upload(staging, pd.DataFrame({"gene_ids": gene_ids}, index=symbols))

    result = make_processor(staging).process("h5ad")

    assert result["success"] == 1, result
    adata = read_h5ad(staging)
    assert adata.var.index.tolist() == ["ENSMUSG00000000001", "ENSMUSG00000000002", "ENSMUSG00000000003"]
    assert adata.var["gene_symbol"].tolist() == symbols
    assert gene_table.queries == []
    assert read_metadata(staging)["gene_mapping"] == {"method": "ensembl_column", "column": "gene_ids", "genes": 3}


def test_h5ad_ensembl_column_with_repeated_ids_is_not_used(staging, gene_table):
    """A column of Ensembl IDs that repeat can't be the index, so the symbols are mapped instead."""
    symbols = ["Atoh1", "Pou4f3", "Otof"]
    gene_ids = ["ENSMUSG00000000001", "ENSMUSG00000000001", "ENSMUSG00000000003"]
    write_mouse_h5ad_upload(staging, pd.DataFrame({"gene_ids": gene_ids}, index=symbols))

    result = make_processor(staging).process("h5ad")

    assert result["success"] == 1, result
    assert read_h5ad(staging).var.index.tolist() == ["ENSMUSG00000000001", "ENSMUSG00000000002", "ENSMUSG00000000099"]
    assert read_metadata(staging)["gene_mapping"]["method"] == "gene_symbols"


def test_h5ad_symbol_mapping_is_recorded_for_the_uploader(staging, gene_table):
    """When symbols are mapped, the release used and how many genes matched where are recorded for the review step."""
    symbols = ["Atoh1", "Pou4f3", "Otof", "Novel1"]
    write_mouse_h5ad_upload(staging, pd.DataFrame(index=symbols))

    result = make_processor(staging).process("h5ad")

    assert result["success"] == 1, result
    assert read_h5ad(staging).var.index.tolist() == [
        "ENSMUSG00000000001", "ENSMUSG00000000002", "ENSMUSG00000000099", "UNMAPPED_Novel1"]
    assert read_metadata(staging)["gene_mapping"] == {
        "method": "gene_symbols", "genes": 4, "ensembl_release": 116,
        "mapped_by_gene_table": 2, "mapped_by_mygene": 1, "unmapped": 1,
    }


def test_h5ad_already_on_ensembl_ids_records_nothing(staging, gene_table):
    """An h5ad already indexed on Ensembl IDs needs no notice."""
    ids = ["ENSMUSG00000000001", "ENSMUSG00000000002"]
    write_mouse_h5ad_upload(staging, pd.DataFrame({"gene_symbol": ["Atoh1", "Pou4f3"]}, index=ids))

    result = make_processor(staging).process("h5ad")

    assert result["success"] == 1, result
    assert "gene_mapping" not in read_metadata(staging)


SEURAT_DATA = np.array([[1, 10, 2], [3, 30, 4], [5, 50, 6]], dtype=np.float32)


def test_seurat_genes_are_mapped_with_the_gene_table(staging, seurat_uploader, gene_table, monkeypatch):
    """RDS uploads match symbols in gEAR's gene table first, as h5ad uploads do, keep the gene order, and record the result."""
    genes = ["Atoh1", "Novel1", "Pou4f3"]

    result = run_seurat(staging, seurat_uploader, monkeypatch, {"data": SEURAT_DATA}, genes=genes)

    assert result["success"] == 1, result
    adata = read_h5ad(staging)
    assert adata.var.index.tolist() == ["ENSMUSG00000000001", "UNMAPPED_Novel1", "ENSMUSG00000000002"]
    assert adata.var["gene_symbol"].tolist() == genes
    np.testing.assert_allclose(np.asarray(adata.X), SEURAT_DATA)
    assert read_metadata(staging)["gene_mapping"] == {
        "method": "gene_symbols", "genes": 3, "ensembl_release": 116,
        "mapped_by_gene_table": 2, "mapped_by_mygene": 0, "unmapped": 1,
    }


def test_seurat_organism_without_gene_table_genes_uses_mygene(staging, seurat_uploader, gene_table, monkeypatch):
    """An organism with no genes in gEAR's gene table is mapped through MyGene alone rather than failing."""
    gene_table.rows.clear()
    genes = ["Atoh1", "Otof", "Novel1"]

    result = run_seurat(staging, seurat_uploader, monkeypatch, {"data": SEURAT_DATA}, genes=genes)

    assert result["success"] == 1, result
    assert read_h5ad(staging).var.index.tolist() == ["UNMAPPED_Atoh1", "ENSMUSG00000000099", "UNMAPPED_Novel1"]
    assert read_metadata(staging)["gene_mapping"] == {
        "method": "gene_symbols", "genes": 3, "ensembl_release": None,
        "mapped_by_gene_table": 0, "mapped_by_mygene": 1, "unmapped": 2,
    }


def test_h5ad_on_ensembl_ids_without_symbols_is_explained(staging, gene_table):
    """An h5ad indexed on Ensembl IDs with no gene symbols fails with a message saying to add a gene_symbol column, rather than turning its IDs into placeholders."""
    write_mouse_h5ad_upload(staging, pd.DataFrame(index=["ENSMUSG00000000001", "ENSMUSG00000000002"]))

    result = make_processor(staging).process("h5ad")

    assert result["success"] == 0, result
    assert "gene_symbol" in result["message"]
    assert "unexpected internal error" not in result["message"]
