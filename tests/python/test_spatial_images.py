"""services/spatial/common.retrieve_image_array: cached tissue images, and platforms that have none."""

import importlib.util
from pathlib import Path

import pytest

pytestmark = pytest.mark.spatial

for module in ("datashader", "holoviews", "bokeh", "param", "colorcet", "matplotlib"):
    pytest.importorskip(module)

import numpy as np  # noqa: E402

SPATIAL_COMMON = Path(__file__).resolve().parents[2] / "services" / "spatial" / "common.py"


@pytest.fixture
def spatial_common(tmp_path):
    spec = importlib.util.spec_from_file_location("spatial_common", SPATIAL_COMMON)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.PANEL_CSV_CACHE_DIR = tmp_path
    (tmp_path / "ds").mkdir()
    return module


def save_image(tmp_path, name, value):
    np.save(tmp_path / "ds" / name, np.full((2, 2, 3), value, dtype=np.uint8))


def test_dataset_without_images_returns_none(spatial_common):
    # Curio and GeoMx have no image. The viewer passes channel_name=None when no channels are listed.
    assert spatial_common.list_image_channels("ds") == []
    assert spatial_common.retrieve_image_array("ds", channel_name=None) is None


def test_no_channel_name_loads_first_image(spatial_common, tmp_path):
    save_image(tmp_path, "spatial_img_b.npy", 2)
    save_image(tmp_path, "spatial_img_a.npy", 1)
    assert (spatial_common.retrieve_image_array("ds") == 1).all()


def test_named_channel(spatial_common, tmp_path):
    save_image(tmp_path, "spatial_img_a.npy", 1)
    save_image(tmp_path, "spatial_img_b.npy", 2)
    assert (spatial_common.retrieve_image_array("ds", channel_name="b") == 2).all()
    assert spatial_common.retrieve_image_array("ds", channel_name="missing") is None
