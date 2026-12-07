"""
In-process tests for the spatial upload handlers (gear.spatialhandler) and
gear.spatial_processor.process_spatial_synchronously.

Needs the SpatialData stack (pip install -r requirements-spatial.txt); skipped otherwise.
"""

import io
import json
import shutil
import tarfile
from pathlib import Path

import pytest

pytest.importorskip("spatialdata")
pytest.importorskip("spatialdata_io")

import gear.spatial_processor as sp  # noqa: E402
from gear.spatialhandler import SPATIALTYPE2CLASS, SpatialHandler  # noqa: E402
from gear.utils.job_coordination import UploadCancelledError  # noqa: E402

pytestmark = pytest.mark.spatial

WRONG_TYPE_MESSAGE = "must be a .tar or .tar.gz file."


def tar_bytes(members: dict[str, bytes], gzipped: bool = False) -> bytes:
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode="w:gz" if gzipped else "w") as tf:
        for name, data in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tf.addfile(info, io.BytesIO(data))
    return buffer.getvalue()


README_TAR = tar_bytes({"readme.txt": b"not a real spatial dataset\n"})
README_TAR_GZ = tar_bytes({"readme.txt": b"not a real spatial dataset\n"}, gzipped=True)

# (filename, contents): every combination of real compression and extension
TARBALL_VARIANTS = {
    "plain_tar": ("upload.tar", README_TAR),
    "gzipped_tar_gz": ("upload.tar.gz", README_TAR_GZ),
    "plain_tar_named_tar_gz": ("upload.tar.gz", README_TAR),
    "gzipped_tar_named_tar": ("upload.tar", README_TAR_GZ),
}


@pytest.fixture
def extract_dir(tmp_path) -> Path:
    # Handlers extract into <extract_dir>/files and treat <extract_dir> as the upload's staging
    #  directory, stopping (UploadCancelledError) if it does not exist
    path = tmp_path / "ex"
    path.mkdir()
    return path


@pytest.mark.parametrize("variant", sorted(TARBALL_VARIANTS))
@pytest.mark.parametrize("spatial_type", sorted(SPATIALTYPE2CLASS))
def test_handler_opens_tarball_regardless_of_extension(spatial_type, variant, tmp_path, extract_dir):
    filename, contents = TARBALL_VARIANTS[variant]
    path = tmp_path / filename
    path.write_bytes(contents)

    handler = SPATIALTYPE2CLASS[spatial_type]()
    with pytest.raises(Exception) as excinfo:
        handler.process_file(str(path), extract_dir=str(extract_dir), organism_id=1)

    # The archive opened and was read; it failed later for lack of the platform's required files
    assert not isinstance(excinfo.value, tarfile.ReadError), excinfo.value
    assert not isinstance(excinfo.value, UploadCancelledError), excinfo.value
    assert WRONG_TYPE_MESSAGE not in str(excinfo.value)
    assert (extract_dir / "files" / "readme.txt").is_file()


@pytest.mark.parametrize("spatial_type", sorted(SPATIALTYPE2CLASS))
def test_handler_rejects_zip(spatial_type, tmp_path, extract_dir):
    path = tmp_path / "upload.zip"
    path.write_bytes(b"PK\x05\x06" + b"\x00" * 18)  # an empty zip archive

    handler = SPATIALTYPE2CLASS[spatial_type]()
    with pytest.raises(Exception, match=WRONG_TYPE_MESSAGE.replace(".", r"\.")):
        handler.process_file(str(path), extract_dir=str(extract_dir), organism_id=1)


@pytest.mark.parametrize("spatial_type, expected_names", [
    ("cosmx", ["exprMat_file.csv", "metadata_file.csv", "fov_positions_file.csv", "'CellComposite' directory", "'CellLabels' directory"]),
    ("curio", ["anndata.h5ad", "cluster_assignment.txt", "Metrics.csv", "variable_features_clusters.txt", "variable_features_spatial_moransi.txt"]),
    ("visium", ["filtered_feature_bc_matrix.h5", "clusters.csv", "spatial/tissue_hires_image.png", "spatial/scalefactors_json.json", "spatial/tissue_positions.csv"]),
    ("visium_hd", ["clusters.csv", "binned_outputs/feature_slice.h5", "binned_outputs/square_008um/filtered_feature_bc_matrix.h5", "binned_outputs/square_008um/spatial/tissue_hires_image.png"]),
    ("xenium", ["experiment.xenium", "cell_feature_matrix.h5", "cells.parquet", "morphology_focus.ome.tif", "clusters.csv"]),
])
def test_handler_reports_every_missing_input(spatial_type, expected_names, tmp_path, extract_dir):
    path = tmp_path / "upload.tar"
    path.write_bytes(README_TAR)

    handler = SPATIALTYPE2CLASS[spatial_type]()
    with pytest.raises(Exception, match="^Required .* files not found in tarball") as excinfo:
        handler.process_file(str(path), extract_dir=str(extract_dir), organism_id=1)
    for name in expected_names:
        assert name in str(excinfo.value)


def test_missing_input_report_skips_inputs_that_are_present(tmp_path, extract_dir):
    path = tmp_path / "upload.tar"
    path.write_bytes(tar_bytes({
        "experiment.xenium": b"{}",
        "clusters.csv": b"Barcode,Cluster\n",
        "morphology_focus/morphology_focus_0000.ome.tif": b"fake tif bytes",
    }))

    handler = SPATIALTYPE2CLASS["xenium"]()
    with pytest.raises(Exception) as excinfo:
        handler.process_file(str(path), extract_dir=str(extract_dir), organism_id=1)
    message = str(excinfo.value)
    assert "cell_feature_matrix.h5" in message and "cells.parquet" in message
    assert "experiment.xenium" not in message
    assert "clusters.csv" not in message
    assert "morphology_focus" not in message


@pytest.mark.parametrize("counts_name", ["filtered_feature_bc_matrix.h5", "Run1_filtered_feature_bc_matrix.h5"])
def test_visium_counts_file_prefix_is_optional(counts_name, tmp_path, extract_dir):
    path = tmp_path / "upload.tar"
    path.write_bytes(tar_bytes({counts_name: b"not really hdf5", "clusters.csv": b"Barcode,Cluster\n"}))

    handler = SPATIALTYPE2CLASS["visium"]()
    with pytest.raises(Exception, match="^Required Visium files not found") as excinfo:
        handler.process_file(str(path), extract_dir=str(extract_dir), organism_id=1)
    assert "filtered_feature_bc_matrix.h5" not in str(excinfo.value)
    assert "spatial/scalefactors_json.json" in str(excinfo.value)


def test_gzipped_readme_tar_is_really_gzipped():
    assert README_TAR_GZ[:2] == b"\x1f\x8b"
    assert README_TAR[:2] != b"\x1f\x8b"


# ---------------------------------------------------------------------------
# process_spatial_synchronously: cancellation when the upload is deleted
# ---------------------------------------------------------------------------

@pytest.fixture
def spatial_staging(tmp_path, monkeypatch) -> Path:
    monkeypatch.setattr(sp.geardb, "get_organism_id_by_taxon_id", lambda taxid: 1)
    path = tmp_path / "sess" / "SHARE"
    path.mkdir(parents=True)
    (path / "metadata.json").write_text(json.dumps({"sample_taxid": 10090}))
    (path / "SHARE.tar").write_bytes(
        tar_bytes(
            {
                "clusters.csv": b"Barcode,Cluster\nAAAC-1,1\n",
                "filtered_feature_bc_matrix.h5": b"not really hdf5",
                "spatial/tissue_positions.csv": b"barcode,in_tissue\n",
            }
        )
    )
    return path


def test_process_spatial_cancelled_when_upload_deleted_during_extraction(spatial_staging, monkeypatch):
    original_extract = tarfile.TarFile.extract
    calls = []

    def extract_then_delete(self, *args, **kwargs):
        value = original_extract(self, *args, **kwargs)
        calls.append(args)
        if len(calls) == 1:
            shutil.rmtree(spatial_staging)
        return value

    monkeypatch.setattr(tarfile.TarFile, "extract", extract_then_delete)

    result = sp.process_spatial_synchronously(
        job_id="job-1",
        share_uid="SHARE",
        staging_area=spatial_staging,
        status_file=spatial_staging / "status.json",
        spatial_format="visium",
        perform_primary_analysis=False,
    )

    assert result["success"] == 0, result
    assert result.get("cancelled") is True, result
    assert len(calls) == 1, "extraction continued after the upload was deleted"
    assert not spatial_staging.exists(), "the deleted staging directory was recreated"


def test_process_spatial_missing_metadata(tmp_path):
    staging = tmp_path / "sess" / "SHARE"
    staging.mkdir(parents=True)
    result = sp.process_spatial_synchronously(
        "job-1", "SHARE", staging, staging / "status.json", "visium", False
    )
    assert result["success"] == 0
    assert "No metadata JSON file found" in result["message"]


def test_cosmx_decompresses_gzipped_members(tmp_path, extract_dir):
    import gzip

    counts = b"fov,cell_ID,GeneA\n1,1,3\n"
    labels = b"fake tif bytes"
    path = tmp_path / "upload.tar.gz"
    path.write_bytes(tar_bytes({
        "RUN42_exprMat_file.csv.gz": gzip.compress(counts),
        "RUN42-CellLabels/CellLabels_F001.tif.gz": gzip.compress(labels),
        "notes.txt": b"plain member\n",
    }, gzipped=True))

    handler = SPATIALTYPE2CLASS["cosmx"]()
    with pytest.raises(Exception) as excinfo:
        handler.process_file(str(path), extract_dir=str(extract_dir), organism_id=1)
    # Fails later for lack of the other CosMx files, not while extracting
    assert not isinstance(excinfo.value, (tarfile.ReadError, UploadCancelledError)), excinfo.value

    files = extract_dir / "files"
    # The run's prefix is replaced by STANDARD_DATASET_ID ("spatialdata")
    assert (files / "spatialdata_exprMat_file.csv").read_bytes() == counts
    assert (files / "CellLabels" / "CellLabels_F001.tif").read_bytes() == labels
    assert (files / "notes.txt").is_file()
    assert not list(files.rglob("*.gz"))


COSMX_MEMBERS = {
    "exprMat_file.csv": b"fov,cell_ID,GeneA\n1,1,3\n",
    "metadata_file.csv": b"fov,cell_ID\n1,1\n",
    "fov_positions_file.csv": b"fov,x_global_px,y_global_px\n1,0,0\n",
    "CellComposite/CellComposite_F001.jpg": b"fake jpg bytes",
    "CellLabels/CellLabels_F001.tif": b"fake tif bytes",
}


@pytest.mark.parametrize("top_dir", ["", "Run1/"])
def test_cosmx_accepts_unprefixed_files(tmp_path, extract_dir, top_dir):
    path = tmp_path / "upload.tar.gz"
    path.write_bytes(tar_bytes({top_dir + name: data for name, data in COSMX_MEMBERS.items()}, gzipped=True))

    handler = SPATIALTYPE2CLASS["cosmx"]()
    with pytest.raises(Exception) as excinfo:
        handler.process_file(str(path), extract_dir=str(extract_dir), organism_id=1)
    # Fails later on the fake metadata, not because required files or directories were not found
    assert "RNA_Analysis_Neighborhood" in str(excinfo.value), excinfo.value

    files = extract_dir / "files"
    for suffix in ["exprMat_file.csv", "metadata_file.csv", "fov_positions_file.csv"]:
        assert (files / f"spatialdata_{suffix}").is_file()
    assert (files / "CellComposite" / "CellComposite_F001.jpg").is_file()
    assert (files / "CellLabels" / "CellLabels_F001.tif").is_file()


def test_cosmx_missing_file_error_uses_upload_names(tmp_path, extract_dir):
    members = {name: data for name, data in COSMX_MEMBERS.items() if name != "metadata_file.csv"}
    path = tmp_path / "upload.tar.gz"
    path.write_bytes(tar_bytes(members, gzipped=True))

    handler = SPATIALTYPE2CLASS["cosmx"]()
    with pytest.raises(Exception) as excinfo:
        handler.process_file(str(path), extract_dir=str(extract_dir), organism_id=1)
    message = str(excinfo.value)
    assert "metadata_file.csv" in message
    assert "spatialdata_" not in message


# ---------------------------------------------------------------------------
# Tarballs whose files all sit inside shared leading folders
# ---------------------------------------------------------------------------

# A complete set of (fake) files for each platform, laid out as the upload page asks
PLATFORM_MEMBERS = {
    "cosmx": COSMX_MEMBERS,
    "curio": {name: b"fake" for name in [
        "anndata.h5ad", "cluster_assignment.txt", "Metrics.csv",
        "variable_features_clusters.txt", "variable_features_spatial_moransi.txt",
    ]},
    "geomx": {"segments.xlsx": b"not really xlsx"},
    "visium": {
        "filtered_feature_bc_matrix.h5": b"not really hdf5",
        "clusters.csv": b"Barcode,Cluster\nAAAC-1,1\n",
        "spatial/tissue_hires_image.png": b"fake png",
        "spatial/tissue_lowres_image.png": b"fake png",
        "spatial/scalefactors_json.json": b"{}",
        "spatial/tissue_positions.csv": b"barcode,in_tissue\n",
    },
    "visium_hd": {
        "clusters.csv": b"Barcode,Cluster\nAAAC-1,1\n",
        "binned_outputs/feature_slice.h5": b"not really hdf5",
        "binned_outputs/square_008um/filtered_feature_bc_matrix.h5": b"not really hdf5",
        "binned_outputs/square_008um/spatial/scalefactors_json.json": b"{}",
        "binned_outputs/square_008um/spatial/tissue_positions.parquet": b"fake parquet",
        "binned_outputs/square_008um/spatial/tissue_hires_image.png": b"fake png",
        "binned_outputs/square_008um/spatial/tissue_lowres_image.png": b"fake png",
    },
    "xenium": {
        "experiment.xenium": b"{}",
        "cell_feature_matrix.h5": b"not really hdf5",
        "cells.parquet": b"fake parquet",
        "morphology_focus.ome.tif": b"fake tif",
        "clusters.csv": b"Barcode,Cluster\nAAAC-1,1\n",
    },
}

# Where each platform's files should land after extraction, when that differs from the
#  names in the tarball (CosMx renames its run prefix to STANDARD_DATASET_ID)
EXTRACTED_PATHS = {
    "cosmx": [
        "spatialdata_exprMat_file.csv", "spatialdata_metadata_file.csv", "spatialdata_fov_positions_file.csv",
        "CellComposite/CellComposite_F001.jpg", "CellLabels/CellLabels_F001.tif",
    ],
}

# A tarball made with "tar cvf upload.tar /Users/..." from the home folder (macOS drops the
#  leading "/"), and one made with "tar cvf upload.tar ." from inside the data folder
LEADING_FOLDERS = {
    "full_path": "Users/someone/Documents/project/Input/GSE264331_RAW/GSM8216248/",
    "dot_slash": "./",
}


@pytest.mark.parametrize("leading", sorted(LEADING_FOLDERS))
@pytest.mark.parametrize("spatial_type", sorted(PLATFORM_MEMBERS))
def test_handler_strips_shared_leading_folders(spatial_type, leading, tmp_path, extract_dir):
    """Every spatial platform finds its files when the whole tarball is wrapped in shared
    leading folders (a Visium user's tarball was rejected because it was made with full paths)."""
    prefix = LEADING_FOLDERS[leading]
    members = PLATFORM_MEMBERS[spatial_type]
    path = tmp_path / "upload.tar"
    path.write_bytes(tar_bytes({prefix + name: data for name, data in members.items()}))

    handler = SPATIALTYPE2CLASS[spatial_type]()
    with pytest.raises(Exception) as excinfo:
        handler.process_file(str(path), extract_dir=str(extract_dir), organism_id=1)

    # It gets past the required-file check and fails later, on the fake file contents
    assert "not found in tarball" not in str(excinfo.value), excinfo.value
    files = extract_dir / "files"
    for name in EXTRACTED_PATHS.get(spatial_type, members):
        assert (files / name).is_file(), f"{name} was not extracted to the top level"


@pytest.mark.parametrize("spatial_type, members, missing, present", [
    # Only Visium's spatial/ folder: "spatial/" belongs to the layout and must not be stripped
    ("visium",
     {name: data for name, data in PLATFORM_MEMBERS["visium"].items() if name.startswith("spatial/")},
     ["filtered_feature_bc_matrix.h5"],
     ["spatial/scalefactors_json.json", "spatial/tissue_positions"]),
    # Visium HD without clusters.csv: everything left sits under binned_outputs/
    ("visium_hd",
     {name: data for name, data in PLATFORM_MEMBERS["visium_hd"].items() if name != "clusters.csv"},
     ["clusters.csv"],
     ["binned_outputs/feature_slice.h5", "square_008um/filtered_feature_bc_matrix.h5"]),
    # Only Xenium's morphology_focus/ folder
    ("xenium",
     {"morphology_focus/morphology_focus_0000.ome.tif": b"fake tif"},
     ["experiment.xenium", "cells.parquet"],
     ["morphology_focus"]),
])
def test_handler_keeps_platform_folders_when_stripping(spatial_type, members, missing, present, tmp_path, extract_dir):
    """A folder that is part of the platform's own layout is never stripped, even when every
    file in the tarball happens to sit inside it."""
    path = tmp_path / "upload.tar"
    path.write_bytes(tar_bytes({LEADING_FOLDERS["full_path"] + name: data for name, data in members.items()}))

    handler = SPATIALTYPE2CLASS[spatial_type]()
    with pytest.raises(Exception, match="^Required .* files not found in tarball") as excinfo:
        handler.process_file(str(path), extract_dir=str(extract_dir), organism_id=1)
    message = str(excinfo.value)
    for name in missing:
        assert name in message
    for name in present:
        assert name not in message


@pytest.mark.parametrize("spatial_type", sorted(PLATFORM_MEMBERS))
def test_handler_reads_archive_in_one_pass(spatial_type, tmp_path, extract_dir, monkeypatch):
    """Shared folders are removed after extraction, without listing the archive first (which
    would mean decompressing a .tar.gz twice)."""
    def fail_getmembers(self):
        raise AssertionError("the archive was listed before extraction")

    monkeypatch.setattr(tarfile.TarFile, "getmembers", fail_getmembers)
    prefix = LEADING_FOLDERS["full_path"]
    path = tmp_path / "upload.tar.gz"
    path.write_bytes(tar_bytes({prefix + name: data for name, data in PLATFORM_MEMBERS[spatial_type].items()}, gzipped=True))

    handler = SPATIALTYPE2CLASS[spatial_type]()
    with pytest.raises(Exception) as excinfo:
        handler.process_file(str(path), extract_dir=str(extract_dir), organism_id=1)
    assert not isinstance(excinfo.value, AssertionError), excinfo.value
    assert "not found in tarball" not in str(excinfo.value), excinfo.value


def test_xenium_finds_optional_files_inside_shared_folders(tmp_path, extract_dir, monkeypatch):
    """Xenium's optional files (transcripts, boundaries) are still detected when the whole
    tarball is wrapped in shared folders."""
    import gear.spatialhandler as spatialhandler

    class ReaderCalled(Exception):
        pass

    def fake_xenium(path, **kwargs):
        raise ReaderCalled(kwargs)

    monkeypatch.setattr(spatialhandler.sdio, "xenium", fake_xenium)
    members = dict(PLATFORM_MEMBERS["xenium"], **{"transcripts.parquet": b"fake", "cell_boundaries.parquet": b"fake"})
    path = tmp_path / "upload.tar"
    path.write_bytes(tar_bytes({LEADING_FOLDERS["full_path"] + name: data for name, data in members.items()}))

    with pytest.raises(ReaderCalled) as excinfo:
        SPATIALTYPE2CLASS["xenium"]().process_file(str(path), extract_dir=str(extract_dir), organism_id=1)
    reader_kwargs = excinfo.value.args[0]
    assert reader_kwargs["transcripts"] is True
    assert reader_kwargs["cell_boundaries"] is True
    assert reader_kwargs["nucleus_boundaries"] is False


def test_shared_folder_may_contain_a_folder_with_the_same_name(tmp_path, extract_dir):
    """A wrapping folder whose contents include a folder of the same name ("data/data/") is
    removed without the two colliding."""
    members = {f"data/{name}": content for name, content in PLATFORM_MEMBERS["curio"].items()}
    members["data/data/notes.txt"] = b"kept"
    path = tmp_path / "upload.tar"
    path.write_bytes(tar_bytes(members))

    with pytest.raises(Exception) as excinfo:
        SPATIALTYPE2CLASS["curio"]().process_file(str(path), extract_dir=str(extract_dir), organism_id=1)
    assert "not found in tarball" not in str(excinfo.value), excinfo.value
    files = extract_dir / "files"
    assert (files / "anndata.h5ad").is_file()
    assert (files / "data" / "notes.txt").read_bytes() == b"kept"


# ---------------------------------------------------------------------------
# Column checks on clusters.csv and Visium's tissue_positions.csv
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("header, wrong_column", [
    ("Barcode,Clusters", "Clusters"),
    ("Barcodes,Cluster", "Barcodes"),
    ("barcode,cluster", "barcode"),
])
@pytest.mark.parametrize("spatial_type", ["visium", "visium_hd", "xenium"])
def test_clusters_csv_needs_exact_column_names(spatial_type, header, wrong_column, tmp_path, extract_dir):
    """clusters.csv must have columns named exactly "Barcode" and "Cluster". A user's
    "Clusters" column passed the old check and failed later with a bare KeyError: 'Cluster'."""
    members = dict(PLATFORM_MEMBERS[spatial_type], **{"clusters.csv": f"{header}\nAAAC-1,1\n".encode()})
    path = tmp_path / "upload.tar"
    path.write_bytes(tar_bytes(members))

    handler = SPATIALTYPE2CLASS[spatial_type]()
    with pytest.raises(Exception, match="^clusters.csv") as excinfo:
        handler.process_file(str(path), extract_dir=str(extract_dir), organism_id=1)
    # The message names the columns that were found, so the typo is easy to spot
    assert wrong_column in str(excinfo.value)


@pytest.mark.parametrize("contents", [
    b'"Barcode","Cluster"\nAAAC-1,1\n',
    # Excel's "CSV UTF-8" format starts the file with an invisible byte-order mark
    b'\xef\xbb\xbfBarcode,Cluster\nAAAC-1,1\n',
], ids=["quoted", "excel_bom"])
@pytest.mark.parametrize("spatial_type", ["visium", "visium_hd", "xenium"])
def test_clusters_csv_with_exact_columns_passes_check(spatial_type, contents, tmp_path, extract_dir):
    members = dict(PLATFORM_MEMBERS[spatial_type], **{"clusters.csv": contents})
    path = tmp_path / "upload.tar"
    path.write_bytes(tar_bytes(members))

    handler = SPATIALTYPE2CLASS[spatial_type]()
    with pytest.raises(Exception) as excinfo:
        handler.process_file(str(path), extract_dir=str(extract_dir), organism_id=1)
    # Fails later, on the fake data files
    assert not str(excinfo.value).startswith("clusters.csv"), excinfo.value


def test_empty_clusters_csv_gets_a_clear_error(tmp_path, extract_dir):
    members = dict(PLATFORM_MEMBERS["visium"], **{"clusters.csv": b""})
    path = tmp_path / "upload.tar"
    path.write_bytes(tar_bytes(members))

    with pytest.raises(Exception, match="^clusters.csv in the tarball is empty"):
        SPATIALTYPE2CLASS["visium"]().process_file(str(path), extract_dir=str(extract_dir), organism_id=1)


def test_clusters_csv_with_excel_bom_is_read_with_clean_column_names(tmp_path):
    """The later read of clusters.csv sees "Barcode", not "\\ufeffBarcode", so set_index("Barcode") works."""
    import gear.spatialhandler as spatialhandler
    import pandas as pd

    path = tmp_path / "clusters.csv"
    path.write_bytes(b"\xef\xbb\xbfBarcode,Cluster\nAAAC-1,1\n")
    clustering = pd.read_csv(path, encoding=spatialhandler.CLUSTERS_CSV_ENCODING)
    assert list(clustering.columns) == ["Barcode", "Cluster"]


def test_headerless_visium_positions_file_gets_a_clear_error(tmp_path, extract_dir):
    """A Space Ranger 1 positions file (no header row) uploaded under the Space Ranger 2 name
    tissue_positions.csv failed inside spatialdata-io with
    "None of [Index(['pxl_col_in_fullres', 'pxl_row_in_fullres'], ...)] are in the [columns]"."""
    members = dict(PLATFORM_MEMBERS["visium"], **{"spatial/tissue_positions.csv": b"AAAC-1,1,0,0,100,200\n"})
    path = tmp_path / "upload.tar"
    path.write_bytes(tar_bytes(members))

    with pytest.raises(Exception, match="^spatial/tissue_positions.csv") as excinfo:
        SPATIALTYPE2CLASS["visium"]().process_file(str(path), extract_dir=str(extract_dir), organism_id=1)
    assert "tissue_positions_list.csv" in str(excinfo.value)


@pytest.mark.parametrize("positions_name, contents", [
    # Space Ranger 2: header row with the pixel columns
    ("tissue_positions.csv",
     b"barcode,in_tissue,array_row,array_col,pxl_row_in_fullres,pxl_col_in_fullres\nAAAC-1,1,0,0,100,200\n"),
    # Space Ranger 1: no header, and that is expected under this name
    ("tissue_positions_list.csv", b"AAAC-1,1,0,0,100,200\n"),
])
def test_valid_visium_positions_files_pass_check(positions_name, contents, tmp_path, extract_dir):
    members = {name: data for name, data in PLATFORM_MEMBERS["visium"].items() if "tissue_positions" not in name}
    members[f"spatial/{positions_name}"] = contents
    path = tmp_path / "upload.tar"
    path.write_bytes(tar_bytes(members))

    with pytest.raises(Exception) as excinfo:
        SPATIALTYPE2CLASS["visium"]().process_file(str(path), extract_dir=str(extract_dir), organism_id=1)
    # Fails later, on the fake counts file
    assert not str(excinfo.value).startswith("spatial/tissue_positions"), excinfo.value



@pytest.mark.parametrize("extension, gzipped", [("tar.gz", True), ("tar", False)])
def test_truncated_archive_is_reported_as_incomplete(spatial_staging, extension, gzipped):
    """A spatial archive cut short (#1033) explains the likely cause instead of a raw Python error."""
    members = {
        "clusters.csv": b"Barcode,Cluster\n" + b"AAAC-1,1\n" * 20000,
        "filtered_feature_bc_matrix.h5": b"not really hdf5" * 5000,
    }
    (spatial_staging / "SHARE.tar").unlink()
    full = tar_bytes(members, gzipped=gzipped)
    (spatial_staging / f"SHARE.{extension}").write_bytes(full[: int(len(full) * 0.5)])

    result = sp.process_spatial_synchronously(
        job_id="job-1",
        share_uid="SHARE",
        staging_area=spatial_staging,
        status_file=spatial_staging / "status.json",
        spatial_format="visium",
        perform_primary_analysis=False,
    )
    assert result["success"] == 0, result
    assert not result.get("cancelled")
    assert result["message"].startswith("The uploaded archive appears to be incomplete"), result["message"]
    status = json.loads((spatial_staging / "status.json").read_text())
    assert status["status"] == "error" and status["message"] == result["message"]


# #1407: gEAR normalizes and logs spatial uploads, and records it
# ---------------------------------------------------------------------------

def raw_count_adata(n_cells=40, n_genes=30, seed=0):
    """Raw spatial counts, as platform output is."""
    import anndata
    import numpy as np
    import pandas as pd

    rng = np.random.default_rng(seed)
    X = rng.poisson(3, size=(n_cells, n_genes)).astype(np.float32)
    obs = pd.DataFrame(index=[f"c{i}" for i in range(n_cells)])
    var = pd.DataFrame(index=[f"G{i}" for i in range(n_genes)])
    return anndata.AnnData(X=X, obs=obs, var=var)


def handler_with_table(adata):
    import types

    handler = SPATIALTYPE2CLASS["visium"]()
    handler.sdata = types.SimpleNamespace(tables={"table": adata})
    return handler


class TestIssue1407ComputeQcAndEmbeddings:
    def test_raw_counts_are_normalized_and_logged(self):
        """Regression for #1407: raw counts get normalize_total + log1p, and the handler says it applied them."""
        import numpy as np

        handler = handler_with_table(raw_count_adata())
        handler.compute_qc_and_embeddings()

        X = handler.sdata.tables["table"].X
        totals = np.expm1(np.asarray(X.todense() if hasattr(X, "todense") else X)).sum(axis=1)
        assert totals == pytest.approx(np.full_like(totals, totals[0]), rel=1e-4)
        assert handler.applied_normalize_and_log1p is True

    def test_already_logged_values_are_not_logged_again(self):
        """Regression for #1407: an upload the uploader says is logged keeps its values, but still gets QC and a UMAP."""
        import numpy as np

        adata = raw_count_adata()
        adata.X = np.log2(adata.X + 1)
        before = adata.X.copy()
        handler = handler_with_table(adata)
        handler.compute_qc_and_embeddings(already_logged=True)

        table = handler.sdata.tables["table"]
        assert np.asarray(table.X) == pytest.approx(before)
        assert "X_umap" in table.obsm
        assert handler.applied_normalize_and_log1p is False

    def test_upload_with_umap_is_left_alone(self):
        """Regression for #1407: an upload that already has a UMAP is not normalized, and the handler says so."""
        import numpy as np

        adata = raw_count_adata()
        adata.obsm["X_umap"] = np.zeros((adata.n_obs, 2))
        before = adata.X.copy()
        handler = handler_with_table(adata)
        handler.compute_qc_and_embeddings()

        assert np.asarray(handler.sdata.tables["table"].X) == pytest.approx(before)
        assert handler.applied_normalize_and_log1p is False


class FakeSpatialHandler:
    """Stands in for a SpatialHandler in process_spatial_synchronously, recording compute_qc_and_embeddings."""

    NORMALIZATION_METHOD = SpatialHandler.NORMALIZATION_METHOD
    applies_normalization = True
    calls = []

    def __init__(self):
        import types

        self.sdata = types.SimpleNamespace(tables={"table": raw_count_adata(n_cells=4, n_genes=3)})
        self.applied_normalize_and_log1p = False

    def process_file(self, *args, **kwargs):
        return self

    def subset_sdata(self):
        return self

    def scale_and_translate_sdata(self):
        return self

    def merge_centroids_with_obs(self):
        return self

    def compute_qc_and_embeddings(self, already_logged=False):
        FakeSpatialHandler.calls.append(already_logged)
        self.applied_normalize_and_log1p = self.applies_normalization and not already_logged
        return self

    def write_to_zarr(self, filepath=None, overwrite=False):
        return self


class TestIssue1407SpatialUploadRecordsLog:
    """process_spatial_synchronously passes the uploader's answer on, and records what gEAR applied in metadata.json."""

    # What gEAR's normalize_total does, as recorded in normalization_method
    GEAR_METHOD = "Total-count normalization to the median cell total (scanpy normalize_total)"

    @pytest.fixture
    def run(self, tmp_path, monkeypatch):
        monkeypatch.setattr(sp.geardb, "get_organism_id_by_taxon_id", lambda taxid: 1)
        monkeypatch.setattr(sp, "SPATIALTYPE2CLASS", {"visium": FakeSpatialHandler})
        FakeSpatialHandler.calls = []
        FakeSpatialHandler.applies_normalization = True

        def run(log_transformation, normalization_method="None (raw counts)", applies_normalization=True):
            FakeSpatialHandler.applies_normalization = applies_normalization
            staging = tmp_path / "sess" / "SHARE"
            staging.mkdir(parents=True, exist_ok=True)
            (staging / "SHARE.tar").write_bytes(b"")
            metadata = {"sample_taxid": 10090, "normalization_method": normalization_method}
            if log_transformation is not None:
                metadata["log_transformation"] = log_transformation
            (staging / "metadata.json").write_text(json.dumps(metadata))
            result = sp.process_spatial_synchronously("job-1", "SHARE", staging, staging / "status.json", "visium", False)
            assert result["success"] == 1, result
            return json.loads((staging / "metadata.json").read_text())

        return run

    @pytest.mark.parametrize("stated", ["No Transformation", None])
    def test_raw_upload_is_recorded_as_natural_log(self, run, stated):
        """Regression for #1407: when gEAR normalizes and logs an upload, the dataset records natural log and gEAR's normalization."""
        saved = run(stated)
        assert FakeSpatialHandler.calls == [False]
        assert saved["log_transformation"] == "natural log transformation"
        assert saved["normalization_method"] == self.GEAR_METHOD

    @pytest.mark.parametrize("stated", ["natural log transformation", "log2 transformation", "log10 transformation"])
    def test_logged_upload_is_not_logged_again(self, run, stated):
        """Regression for #1407: an upload stated as logged skips gEAR's normalization and keeps the uploader's answers."""
        saved = run(stated, normalization_method="CPM")
        assert FakeSpatialHandler.calls == [True]
        assert saved["log_transformation"] == stated
        assert saved["normalization_method"] == "CPM"

    def test_upload_gear_did_not_normalize_keeps_answers(self, run):
        """Regression for #1407: if gEAR skipped normalization (the upload has a UMAP), the uploader's answers stay."""
        saved = run("No Transformation", applies_normalization=False)
        assert saved["log_transformation"] == "No Transformation"
        assert saved["normalization_method"] == "None (raw counts)"
