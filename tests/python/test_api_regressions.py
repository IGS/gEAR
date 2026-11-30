"""
Regression tests for closed GitHub issues in the Flask API resources (www/api/resources).

Each test names its issue. Resources are called through Flask's test client with small
in-memory AnnData objects standing in for the dataset loaders.
"""

import base64
import importlib
import json
import re
import sys
import types
from pathlib import Path

import anndata
import h5py
import numpy as np
import pandas as pd
import pytest
from flask import Flask
from flask_restful import Api
from resources import (
    aggregations,
    available_display_types,
    common,
    gene_symbols,
    h5ad,
    plotly_data,
    spatial_scanpy_data,
    tsne_data,
)

SINGLE_CELL = types.SimpleNamespace(id="DS1", dtype="single-cell-rnaseq")
SPATIAL = types.SimpleNamespace(id="SP1", dtype="spatial")


def make_client(resource, route):
    app = Flask(__name__)
    Api(app).add_resource(resource, route)
    return app.test_client()


def ok_json(resp):
    assert resp.status_code == 200, resp.get_data(as_text=True)
    return resp.get_json()


# ---------------------------------------------------------------- multigene plots (mg_plotly_data)

@pytest.fixture(scope="module")
def mg_plotly_data():
    """Import resources.mg_plotly_data, standing in for diffxpy (only used for differential expression) if it is missing."""
    with pytest.MonkeyPatch.context() as mp:
        try:
            import diffxpy.api  # noqa: F401
        except ImportError:
            diffxpy = types.ModuleType("diffxpy")
            diffxpy.api = types.ModuleType("diffxpy.api")
            mp.setitem(sys.modules, "diffxpy", diffxpy)
            mp.setitem(sys.modules, "diffxpy.api", diffxpy.api)
        mp.delitem(sys.modules, "gear.mg_plotting", raising=False)
        mp.delitem(sys.modules, "resources.mg_plotly_data", raising=False)
        yield importlib.import_module("resources.mg_plotly_data")


def build_mg_adata():
    """4 cells: two in cluster "a" and two in cluster "b", each with a different condition."""
    obs = pd.DataFrame(
        {
            "cluster": pd.Categorical(["a", "a", "b", "b"]),
            "condition": pd.Categorical(["x", "y", "x", "y"]),
        },
        index=["c0", "c1", "c2", "c3"],
    )
    var = pd.DataFrame({"gene_symbol": ["G1", "G2"]}, index=pd.Index(["E1", "E2"], name="ensembl_id"))
    X = np.array([[1, 2], [3, 4], [5, 6], [7, 8]], dtype=np.float32)
    return anndata.AnnData(X=X, obs=obs, var=var)


@pytest.fixture
def mg_client(mg_plotly_data, monkeypatch):
    mod = mg_plotly_data
    monkeypatch.setattr(mod.geardb, "get_dataset_by_id", lambda *a, **k: SINGLE_CELL)
    monkeypatch.setattr(mod, "get_adata_from_analysis", lambda *a, **k: build_mg_adata())
    return make_client(mod.MGPlotlyData, "/plot/<dataset_id>/mg_plotly")


def mg_plot(client, **body):
    body = {"gene_symbols": ["G1", "G2"], "plot_type": "heatmap", "primary_col": "cluster", **body}
    return ok_json(client.post("/plot/DS1/mg_plotly", json=body))


def decode(values):
    """A trace's x/y/z values as a list or array, decoding Plotly's base64 typed arrays."""
    if isinstance(values, dict):
        shape = [int(n) for n in str(values.get("shape", "-1")).split(",")]
        return np.frombuffer(base64.b64decode(values["bdata"]), dtype=values["dtype"]).reshape(shape)
    return values


def heatmap_z(result):
    """The main heatmap's z matrix (genes x observation columns)."""
    (trace,) = [t for t in result["plot_json"]["data"] if t["type"] == "heatmap"]
    return np.asarray(decode(trace["z"]), dtype=float)


def test_heatmap_without_matrixplot_keeps_one_column_per_observation(mg_client):
    """Regression for #1324: with matrixplot off, cells sharing a group are separate heatmap columns, not averaged."""
    result = mg_plot(mg_client, matrixplot=False)
    assert result["success"] == 1, result["message"]
    z = heatmap_z(result)
    assert z.shape == (2, 4)
    # log2(expression + 1) of each of the four cells for G1
    assert sorted(z[0]) == pytest.approx(np.log2([2, 4, 6, 8]))


def test_heatmap_matrixplot_averages_observations_within_a_group(mg_client):
    """Regression for #1324: with matrixplot on, cells in the same group are averaged into one column."""
    result = mg_plot(mg_client, matrixplot=True)
    assert result["success"] == 1, result["message"]
    z = heatmap_z(result)
    assert z.shape == (2, 2)
    # G1 means: a = (1 + 3) / 2, b = (5 + 7) / 2
    assert z[0] == pytest.approx(np.log2([2 + 1, 6 + 1]))


@pytest.mark.parametrize(
    "body, expected",
    [
        ({"obs_filters": {"no_such_column": ["a"]}}, "Filter series no_such_column not found"),
        ({"primary_col": "no_such_column", "sort_order": {"no_such_column": ["a"]}},
         "Sort order series no_such_column not found"),
    ],
)
def test_missing_filter_or_sort_column_gives_clear_error(mg_client, body, expected):
    """Regression for #919: a filter or sort column missing from obs returns a clear error, not a 500."""
    result = mg_plot(mg_client, **body)
    assert result["success"] == -1
    assert expected in result["message"]


def test_stale_filter_level_gives_clear_error(mg_client):
    """Regression for #919: a saved filter naming a level the dataset no longer has gives a clear error, not pandas' "new_categories" error."""
    result = mg_plot(
        mg_client, sort_order={"cluster": ["b", "a", "renamed"]}, obs_filters={"cluster": ["a", "renamed"]}
    )
    assert result["success"] == -1
    assert "At least one value for filter series cluster" in result["message"]
    assert "new_categories" not in result["message"]


def test_stale_level_only_in_sort_order_still_plots(mg_client):
    """Regression for #919: a stale level in the saved sort order that the filter does not choose does not block the plot."""
    result = mg_plot(
        mg_client, matrixplot=False, sort_order={"cluster": ["b", "a", "renamed"]}, obs_filters={"cluster": ["a", "b"]}
    )
    assert result["success"] == 1, result["message"]
    assert list(heatmap_z(result)[0]) == pytest.approx(np.log2([5 + 1, 7 + 1, 1 + 1, 3 + 1]))


@pytest.mark.parametrize("plot_type", ["heatmap", "dotplot"])
def test_sorted_group_without_a_filter_on_it_still_plots(mg_client, plot_type):
    """Regression for #919: sorting the primary group while filtering on a different column plots instead of raising KeyError (500)."""
    result = mg_plot(
        mg_client, plot_type=plot_type, sort_order={"cluster": ["b", "a"]}, obs_filters={"condition": ["x"]}
    )
    assert result["success"] == 1, result["message"]
    if plot_type == "heatmap":
        # One cell per cluster is left (c0 and c2), plotted in the saved order b, a
        assert heatmap_z(result)[0] == pytest.approx(np.log2([5 + 1, 1 + 1]))


@pytest.mark.parametrize("categorical", [True, False])
def test_filter_on_na_level_selects_cells_with_missing_values(mg_client, mg_plotly_data, monkeypatch, categorical):
    """The curator offers "NA" as a level for columns with missing values, so filtering on it must select those cells, not raise (500)."""
    adata = build_mg_adata()
    condition = ["x", None, "x", None]
    adata.obs["condition"] = pd.Categorical(condition) if categorical else pd.Series(condition, index=adata.obs.index, dtype=object)
    monkeypatch.setattr(mg_plotly_data, "get_adata_from_analysis", lambda *a, **k: adata)

    result = mg_plot(mg_client, matrixplot=False, obs_filters={"condition": ["NA"]})
    assert result["success"] == 1, result["message"]
    # Only c1 and c3 (the cells with no condition) are left
    assert sorted(heatmap_z(result)[0]) == pytest.approx(np.log2([3 + 1, 7 + 1]))

    result = mg_plot(mg_client, matrixplot=False, obs_filters={"condition": ["x", "NA"]})
    assert result["success"] == 1, result["message"]
    assert heatmap_z(result).shape == (2, 4)


@pytest.mark.parametrize("filters, expected", [
    ({"cluster": ["a"]}, [1 + 1, 3 + 1]),
    ({"cluster": ["a"], "condition": ["x"]}, [1 + 1]),
    ({"cluster": ["a", "b"], "condition": ["y"]}, [7 + 1, 3 + 1]),
])
def test_filtering_a_sorted_column_to_some_levels_still_plots(mg_client, filters, expected):
    """Regression for #919: with a saved sort order, filtering that column to some of its levels plots them in the
    saved order (the saved order used to replace the chosen levels, so this was reported as a stale curation)."""
    result = mg_plot(mg_client, matrixplot=False, sort_order={"cluster": ["b", "a"]}, obs_filters=filters)
    assert result["success"] == 1, result["message"]
    assert list(heatmap_z(result)[0]) == pytest.approx(np.log2(expected))


def test_level_emptied_by_another_filter_says_no_data(mg_client, mg_plotly_data, monkeypatch):
    """Regression for #919: a chosen level that the other filters leave with no data is reported as such, not as a stale curation."""
    adata = build_mg_adata()
    adata.obs["condition"] = pd.Categorical(["x", "x", "y", "y"])     # cluster "b" has no "x" cells
    monkeypatch.setattr(mg_plotly_data, "get_adata_from_analysis", lambda *a, **k: adata)
    result = mg_plot(
        mg_client, sort_order={"cluster": ["b", "a"]}, obs_filters={"cluster": ["b", "a"], "condition": ["x"]}
    )
    assert result["success"] == -1
    assert result["message"].startswith("No data found for the selected filters (cluster: b)")
    assert "update curation" not in result["message"]


# ---------------------------------------------------------------- numeric options (mg_plotly_data)

@pytest.mark.parametrize("value", ["abc", [1], {"a": 1}])
@pytest.mark.parametrize("option", [
    "fold_change_cutoff", "fdr_cutoff", "pvalue_threshold", "lower_logfc_threshold", "upper_logfc_threshold",
])
def test_non_numeric_option_gives_clear_error(mg_client, option, value):
    """A threshold that is not a number returns a clear error instead of a 500."""
    result = mg_plot(mg_client, **{option: value})
    assert result["success"] == -1
    assert result["message"].startswith(f"Option '{option}' must be a number")


@pytest.mark.parametrize("value", ["", None, "1.5", 3])
def test_blank_or_numeric_option_plots(mg_client, value):
    """The curator sends "" for a blank threshold field (and null for one that is not a number), which uses the default."""
    result = mg_plot(mg_client, fold_change_cutoff=value)
    assert result["success"] == 1, result["message"]


# ---------------------------------------------------------------- colorscale bounds (#1166)

@pytest.mark.parametrize("vmin, vmax, expected", [
    (None, None, (None, None)),
    ("", "  ", (None, None)),
    (0, None, (0.0, None)),            # 0 is a real bound, not "unset"
    ("0.5", "2", (0.5, 2.0)),          # the curators send strings
    (-1, 3, (-1.0, 3.0)),
])
def test_parse_color_bounds(vmin, vmax, expected):
    assert common.parse_color_bounds(vmin, vmax) == expected


@pytest.mark.parametrize("vmin, vmax, message", [
    ("abc", None, "must be numbers"),
    (None, [1], "must be numbers"),
    (True, None, "must be numbers"),
    ("nan", None, "must be numbers"),
    (None, "inf", "must be numbers"),
    (2, 2, "Maximum cap value must be greater"),
    (3, 1, "Maximum cap value must be greater"),
])
def test_parse_color_bounds_rejects_bad_values(vmin, vmax, message):
    with pytest.raises(ValueError, match=message):
        common.parse_color_bounds(vmin, vmax)


@pytest.mark.parametrize("vmin, vmax, expected", [
    ("0", 0.0, (None, None)),
    (0, "4", (None, 4.0)),
    ("-1", 0, (-1.0, None)),
])
def test_parse_color_bounds_zero_is_unset(vmin, vmax, expected):
    """The SVG curator sends 0 for an empty field, so 0 is unset there and is not compared."""
    assert common.parse_color_bounds(vmin, vmax, zero_is_unset=True) == expected


def heatmap_trace(result):
    (trace,) = [t for t in result["plot_json"]["data"] if t["type"] == "heatmap"]
    return trace


def test_heatmap_colorscale_bounds(mg_client):
    """#1166: vmin/vmax set the heatmap's zmin/zmax, in the log2 units shown on the colorbar."""
    trace = heatmap_trace(mg_plot(mg_client, vmin="1", vmax="2.5"))
    assert (trace["zmin"], trace["zmax"]) == (1.0, 2.5)

    # Defaults are 0 to the data maximum (G2 mean of cluster b is (6 + 8) / 2)
    trace = heatmap_trace(mg_plot(mg_client, matrixplot=True))
    assert trace["zmin"] == 0
    assert trace["zmax"] == pytest.approx(np.log2(7 + 1))


@pytest.mark.parametrize("body, expected", [
    ({"vmax": 2}, (-2.0, 2.0)),             # a single bound is mirrored to keep zero centered
    ({"vmin": "-3"}, (-3.0, 3.0)),
    ({"vmin": -1, "vmax": 4}, (-1.0, 4.0)),  # two bounds are used as given
])
def test_centered_heatmap_colorscale_bounds(mg_client, body, expected):
    trace = heatmap_trace(mg_plot(mg_client, center_around_zero=True, **body))
    assert (trace["zmin"], trace["zmax"]) == expected


def test_centered_heatmap_bounds_must_straddle_zero(mg_client):
    result = mg_plot(mg_client, center_around_zero=True, vmin=1, vmax=4)
    assert result["success"] == -1
    assert "minimum must be below zero" in result["message"]


def test_dotplot_colorscale_bounds(mg_client):
    """#1166: vmin/vmax set the dot plot's marker cmin/cmax; the default min stays 0."""
    result = mg_plot(mg_client, plot_type="dotplot", vmax=2)
    assert result["success"] == 1, result["message"]
    marker = result["plot_json"]["data"][0]["marker"]
    assert (marker["cmin"], marker["cmax"]) == (0, 2.0)


@pytest.mark.parametrize("plot_type, body, expected", [
    ("heatmap", {"vmin": "abc"}, "The vmin and vmax parameters must be numbers."),
    ("heatmap", {"vmin": 3, "vmax": 1}, "Maximum cap value must be greater than minimum cap value."),
    ("dotplot", {"vmax": -1}, "Colorscale minimum value (0) must be less than the maximum value (-1.0)."),
])
def test_bad_mg_colorscale_bounds_give_clear_error(mg_client, plot_type, body, expected):
    result = mg_plot(mg_client, plot_type=plot_type, **body)
    assert result == {"success": -1, "message": expected}


def test_single_gene_colorscale_bounds(monkeypatch):
    """#1166: vmin/vmax bound the coloraxis of a continuous color series."""
    result = embedding_plot(monkeypatch, analysis_adata(), "X_tsne_1", "X_tsne_2", color_name="raw_value",
                            color_palette="Viridis", vmin="15", vmax="35")
    assert result["success"] == 1, result["message"]
    coloraxis = result["plot_json"]["layout"]["coloraxis"]
    assert (coloraxis["cmin"], coloraxis["cmax"]) == (15.0, 35.0)


def test_single_gene_bad_colorscale_bounds_give_clear_error(monkeypatch):
    result = embedding_plot(monkeypatch, analysis_adata(), "X_tsne_1", "X_tsne_2", color_name="raw_value",
                            vmin="5", vmax="abc")
    assert result["success"] == -1
    assert result["message"] == "The vmin and vmax parameters must be numbers."


# ---------------------------------------------------------------- single-gene plots (plotly_data)

@pytest.mark.parametrize("name", ["PC1", "condition"])
def test_gene_named_like_an_obs_column_still_plots(monkeypatch, name):
    """Regression for #878: a gene (e.g. a projection pattern) named like an obs column plots instead of clashing with that column."""
    obs = pd.DataFrame(
        {name: pd.Categorical(["p", "p", "q", "q"]) if name == "condition" else [0.5, 1.5, 2.5, 3.5]},
        index=[f"cell{i}" for i in range(4)],
    )
    var = pd.DataFrame({"gene_symbol": [name, "Other"]}, index=[name, "Other"])
    X = np.array([[10, 0], [20, 0], [30, 0], [40, 0]], dtype=np.float32)
    adata = anndata.AnnData(X=X, obs=obs, var=var)

    monkeypatch.setattr(plotly_data.geardb, "get_dataset_by_id", lambda *a, **k: SINGLE_CELL)
    monkeypatch.setattr(plotly_data, "get_adata_from_analysis", lambda *a, **k: adata)
    client = make_client(plotly_data.PlotlyData, "/plot/<dataset_id>")

    result = ok_json(client.post("/plot/DS1", json={
        "gene_symbol": name, "plot_type": "scatter", "x_axis": name, "y_axis": "raw_value",
    }))
    assert result["success"] == 1, result["message"]
    points = sorted(
        (x, float(y))
        for trace in result["plot_json"]["data"]
        for x, y in zip(decode(trace["x"]), decode(trace["y"]))
    )
    expected_x = obs[name].tolist()
    assert points == sorted(zip(expected_x, [10.0, 20.0, 30.0, 40.0]))


def embedding_plot(monkeypatch, adata, x_axis, y_axis, **body):
    monkeypatch.setattr(plotly_data.geardb, "get_dataset_by_id", lambda *a, **k: SINGLE_CELL)
    monkeypatch.setattr(plotly_data, "get_adata_from_analysis", lambda *a, **k: adata)
    client = make_client(plotly_data.PlotlyData, "/plot/<dataset_id>")
    return ok_json(client.post("/plot/DS1", json={
        "gene_symbol": "G1", "plot_type": "scatter", "x_axis": x_axis, "y_axis": y_axis, **body,
    }))


def analysis_adata():
    """4 cells with tSNE and UMAP embeddings in obsm (as a workbench analysis stores them), and no embedding obs columns."""
    obs = pd.DataFrame({"cluster": pd.Categorical(["a", "a", "b", "b"])}, index=[f"cell{i}" for i in range(4)])
    var = pd.DataFrame({"gene_symbol": ["G1"]}, index=["E1"])
    adata = anndata.AnnData(X=np.array([[10], [20], [30], [40]], dtype=np.float32), obs=obs, var=var)
    adata.obsm["X_tsne"] = np.array([[1.0, -1.0], [2.0, -2.0], [3.0, -3.0], [4.0, -4.0]])
    adata.obsm["X_umap"] = np.array([[5.0, 50.0], [6.0, 60.0], [7.0, 70.0], [8.0, 80.0]])
    return adata


def plotted_points(result):
    return sorted(
        (float(x), float(y))
        for trace in result["plot_json"]["data"]
        for x, y in zip(decode(trace["x"]), decode(trace["y"]))
    )


@pytest.mark.parametrize("x_axis, y_axis, expected", [
    ("X_tsne_1", "X_tsne_2", [(1, -1), (2, -2), (3, -3), (4, -4)]),
    ("X_umap_1", "X_umap_2", [(5, 50), (6, 60), (7, 70), (8, 80)]),       # UMAP even though tSNE is present too
    ("X_umap_2", "raw_value", [(50, 10), (60, 20), (70, 30), (80, 40)]),
])
def test_analysis_embedding_axes_come_from_obsm(monkeypatch, x_axis, y_axis, expected):
    """X_<embedding>_<n> axes come from an analysis and are read from adata.obsm, not adata.obs."""
    result = embedding_plot(monkeypatch, analysis_adata(), x_axis, y_axis, color_name="cluster")
    assert result["success"] == 1, result["message"]
    assert plotted_points(result) == [tuple(map(float, point)) for point in expected]


def test_analysis_embedding_axis_missing_from_obsm_gives_clear_error(monkeypatch):
    result = embedding_plot(monkeypatch, analysis_adata(), "X_pca_1", "X_pca_2")
    assert result["success"] == -1
    assert "X-axis arg 'X_pca_1' not found" in result["message"]


# ---------------------------------------------------------------- available display types

def display_types(monkeypatch, tmp_path, adata, resource="AvailableDisplayTypes"):
    ds = types.SimpleNamespace(
        id="DS1", dtype="single-cell-rnaseq", get_file_path=lambda: str(tmp_path / "datasets" / "DS1.h5ad")
    )
    mod = available_display_types
    monkeypatch.setattr(mod.geardb, "get_dataset_by_id", lambda *a, **k: ds)
    monkeypatch.setattr(mod, "get_adata_shadow", lambda *a, **k: adata)
    client = make_client(getattr(mod, resource), "/h5ad/<dataset_id>/types")
    return ok_json(client.post("/h5ad/DS1/types", json={"dataset_id": "DS1"}))


def embedding_adata(obs_columns, obsm_key=None):
    n = 4
    obs = pd.DataFrame(index=[f"cell{i}" for i in range(n)])
    obs["cluster"] = pd.Categorical(["a", "a", "b", "b"])
    for col, kind in obs_columns.items():
        obs[col] = np.linspace(0, 1, n) if kind == "numeric" else pd.Categorical(["u", "v", "u", "v"])
    adata = anndata.AnnData(X=np.ones((n, 2), dtype=np.float32), obs=obs)
    if obsm_key:
        adata.obsm[obsm_key] = np.zeros((n, 2))
    return adata


def test_static_embeddings_from_numeric_columns_with_any_name(monkeypatch, tmp_path):
    """Regression for #876: two numeric obs columns enable static tSNE/UMAP/PCA plots even if their names don't mention tsne or umap."""
    adata = embedding_adata({"Embeddings_1": "numeric", "Embeddings_2": "numeric"})
    types_ = display_types(monkeypatch, tmp_path, adata)
    assert types_["tsne_static"] and types_["umap_static"] and types_["pca_static"]
    assert types_["tsne/umap_dynamic"]


@pytest.mark.parametrize(
    "obsm_key, static_type", [("X_tsne", "tsne_static"), ("X_umap", "umap_static"), ("X_pca", "pca_static")]
)
def test_static_embedding_from_obsm(monkeypatch, tmp_path, obsm_key, static_type):
    """Regression for #876: an embedding in obsm enables its static plot, without any obs column naming it."""
    types_ = display_types(monkeypatch, tmp_path, embedding_adata({}, obsm_key))
    assert types_[static_type] is True
    assert types_["tsne/umap_dynamic"] is True


def test_embedding_like_column_name_alone_does_not_enable_static_plots(monkeypatch, tmp_path):
    """Regression for #876: availability no longer depends on column names, so a categorical "tSNE_group" enables nothing."""
    types_ = display_types(monkeypatch, tmp_path, embedding_adata({"tSNE_group": "categorical", "UMAP_label": "categorical"}))
    assert not types_["tsne_static"] and not types_["umap_static"] and not types_["pca_static"]
    assert not types_["tsne/umap_dynamic"]


# ---------------------------------------------------------------- obs levels (h5ad)

def test_high_cardinality_categorical_column_reported_as_truncated(monkeypatch):
    """Regression for #1320: a categorical column with more than 50 levels is listed under obs_levels_truncated, not dropped."""
    n = 60
    obs = pd.DataFrame(
        {
            "barcode": pd.Categorical([f"BC{i:02d}" for i in range(n)]),
            "fifty": pd.Categorical([f"L{i % 50:02d}" for i in range(n)]),
            "cluster": pd.Categorical(["a", "b", "c"] * (n // 3)),
        },
        index=[f"cell{i}" for i in range(n)],
    )
    adata = anndata.AnnData(X=np.ones((n, 1), dtype=np.float32), obs=obs)
    monkeypatch.setattr(h5ad.geardb, "get_dataset_by_id", lambda *a, **k: SINGLE_CELL)
    monkeypatch.setattr(h5ad, "get_adata_shadow", lambda *a, **k: adata)

    result = ok_json(make_client(h5ad.H5ad, "/h5ad/<dataset_id>").get("/h5ad/DS1"))
    assert result["success"] == 1
    assert "barcode" in result["obs_columns"]
    assert result["obs_levels_truncated"] == {"barcode": [f"BC{i:02d}" for i in range(n)]}
    assert set(result["obs_levels"]) == {"fifty", "cluster"}     # exactly 50 levels is not truncated
    assert result["obs_levels"]["cluster"] == ["a", "b", "c"]


# ---------------------------------------------------------------- projections (common.create_projection_adata)

def test_projection_built_twice_from_backed_file_releases_it(monkeypatch, tmp_path):
    """Regression for #1062 / #927: building a projection closes the backed dataset file, so it can be built again (no BlockingIOError)."""
    cells = [f"cell{i}" for i in range(4)]
    obs = pd.DataFrame({"cluster": pd.Categorical(["a", "a", "b", "b"])}, index=cells)
    dataset_path = tmp_path / "DS1.h5ad"
    anndata.AnnData(X=np.ones((4, 3), dtype=np.float32), obs=obs).write_h5ad(dataset_path)

    projection_dir = tmp_path / "projections" / "by_dataset" / "DS1"
    projection_dir.mkdir(parents=True)
    patterns = pd.DataFrame({"P1": [0.1, 0.2, 0.3, 0.4], "P2": [1.0, 2.0, 3.0, 4.0]}, index=cells)
    patterns.to_csv(projection_dir / "proj1.csv")
    monkeypatch.setattr(common, "PROJECTIONS_BASE_DIR", tmp_path / "projections")

    for _ in range(2):
        dataset_adata = anndata.read_h5ad(dataset_path, backed="r")
        projection = common.create_projection_adata(dataset_adata, "DS1", "proj1")

        assert not dataset_adata.file.is_open
        assert projection.var["gene_symbol"].tolist() == ["P1", "P2"]
        assert np.allclose(projection.X, patterns.to_numpy())
        assert projection.obs["cluster"].tolist() == ["a", "a", "b", "b"]
        # The projection is in memory: it holds no file that could block the next request
        assert not projection.isbacked

    # Nothing still holds the dataset file: opening it for writing would fail otherwise
    h5py.File(dataset_path, "r+").close()
    # No projection h5ad is left behind next to the CSV
    assert sorted(p.name for p in projection_dir.iterdir()) == ["proj1.csv"]


# ---------------------------------------------------------------- dataset gene list (gene_symbols.GeneSymbols)

class TestIssue1048DatasetGeneList:
    """The dataset gene list behind the "genes in this dataset" links and the curator gene pickers."""

    @pytest.fixture
    def client(self, monkeypatch):
        datasets = {"DS1": SINGLE_CELL, "SP1": SPATIAL}
        monkeypatch.setattr(gene_symbols.geardb, "get_dataset_by_id", lambda dataset_id: datasets.get(dataset_id))
        return make_client(gene_symbols.GeneSymbols, "/h5ad/<dataset_id>/genes")

    @staticmethod
    def use_genes(monkeypatch, symbols):
        """Make both dataset loaders return an AnnData with these gene symbols; returns the call log."""
        calls = []
        var = pd.DataFrame({"gene_symbol": symbols}, index=[f"E{i}" for i in range(len(symbols))])
        adata = anndata.AnnData(X=np.zeros((2, len(symbols)), dtype=np.float32), var=var)

        def loader(name):
            def _load(analysis_id, dataset_id, session_id, *args, **kwargs):
                calls.append((name, analysis_id, dataset_id))
                return adata
            return _load

        for name in ("get_adata_shadow", "get_spatial_adata"):
            monkeypatch.setattr(gene_symbols, name, loader(name))
        return calls

    @pytest.mark.parametrize("dataset_id, loader", [("DS1", "get_adata_shadow"), ("SP1", "get_spatial_adata")])
    def test_analysis_id_param_selects_the_analysis(self, client, monkeypatch, dataset_id, loader):
        """Regression for #1048: ?analysis_id= (what fetchGeneSymbols in common.v2.js sends) loads that analysis's genes, not the primary dataset's."""
        calls = self.use_genes(monkeypatch, ["Sox2"])
        ok_json(client.get(f"/h5ad/{dataset_id}/genes?analysis_id=A1"))
        assert calls == [(loader, "A1", dataset_id)]

    def test_legacy_analysis_param_still_selects_the_analysis(self, client, monkeypatch):
        """Regression for #1048: the older ?analysis= parameter keeps working."""
        calls = self.use_genes(monkeypatch, ["Sox2"])
        ok_json(client.get("/h5ad/DS1/genes?analysis=A1"))
        assert calls == [("get_adata_shadow", "A1", "DS1")]

    @pytest.mark.parametrize("dataset_id", ["DS1", "SP1"])
    def test_text_format_lists_unique_genes_one_per_line(self, client, monkeypatch, dataset_id):
        """Regression for #1048: ?format=text returns a plain-text list for a browser tab: unique, sorted case-insensitively, no missing symbols."""
        self.use_genes(monkeypatch, pd.Categorical(["sox2", "Pou4f3", np.nan, "Atoh1", "Pou4f3"]))
        resp = client.get(f"/h5ad/{dataset_id}/genes?format=text")
        assert resp.status_code == 200
        assert resp.mimetype == "text/plain"
        assert resp.headers.get("Content-Disposition", "").startswith("inline")
        assert resp.get_data(as_text=True).splitlines() == ["Atoh1", "Pou4f3", "sox2"]

    def test_json_format_is_unchanged(self, client, monkeypatch):
        """Regression for #1048: the default JSON response keeps file order, repeats and the "None" fill."""
        self.use_genes(monkeypatch, pd.Categorical(["sox2", np.nan, "Pou4f3", "Pou4f3"]))
        assert ok_json(client.get("/h5ad/DS1/genes")) == {
            "success": 1,
            "gene_symbols": ["sox2", "None", "Pou4f3", "Pou4f3"],
        }

    def test_text_format_unknown_dataset_is_a_plain_text_error(self, client):
        """Regression for #1048: in text mode a missing dataset gives a readable plain-text error, not JSON with status 200."""
        resp = client.get("/h5ad/NOPE/genes?format=text")
        assert resp.status_code == 404
        assert resp.mimetype == "text/plain"
        assert resp.get_data(as_text=True).strip() == "No dataset found with that ID"


# ---------------------------------------------------------------- analysis parameter contract (all routes)

# Each route, the analysis parameter the frontend sends to it, and that parameter's value.
# Plot routes take an analysis object as "analysis" (built in tilegrid.js and curator_common.js).
# Dataset-info routes take an ID string as "analysis_id" (fetchAggregations, fetchAvailablePlotTypes,
# fetchH5adInfo and fetchGeneSymbols in common.v2.js). Already covered elsewhere: plotTopGenesPCA
# (test_api_top_pca_genes.py) and orthologs (test_api_orthologs.py); the gene list (#1048 class above).
ANALYSIS_OBJECT = {"id": "A1"}
ANALYSIS_PARAM_ROUTES = [
    # (case id, module name, resource class, route, dataset id, HTTP method, request)
    ("plotly", "plotly_data", "PlotlyData", "/plot/<dataset_id>", "DS1", "post",
     {"json": {"gene_symbol": "G1", "plot_type": "violin", "analysis": ANALYSIS_OBJECT}}),
    ("plotly-spatial", "plotly_data", "PlotlyData", "/plot/<dataset_id>", "SP1", "post",
     {"json": {"gene_symbol": "G1", "plot_type": "violin", "analysis": ANALYSIS_OBJECT}}),
    ("mg_plotly", "mg_plotly_data", "MGPlotlyData", "/plot/<dataset_id>/mg_plotly", "DS1", "post",
     {"json": {"gene_symbols": ["G1", "G2"], "plot_type": "heatmap", "analysis": ANALYSIS_OBJECT}}),
    ("tsne", "tsne_data", "TSNEData", "/plot/<dataset_id>/tsne", "DS1", "post",
     {"json": {"gene_symbol": "G1", "plot_type": "tsne_static", "analysis": ANALYSIS_OBJECT}}),
    ("mg_tsne", "tsne_data", "MGTSNEData", "/plot/<dataset_id>/mg_tsne", "DS1", "post",
     {"json": {"gene_symbols": ["G1", "G2"], "plot_type": "tsne_static", "analysis": ANALYSIS_OBJECT}}),
    ("spatial_scanpy", "spatial_scanpy_data", "SpatialScanpyData", "/plot/<dataset_id>/spatial_scanpy", "SP1", "post",
     {"json": {"gene_symbols": ["G1"], "analysis": ANALYSIS_OBJECT}}),
    ("aggregations", "aggregations", "Aggregations", "/h5ad/<dataset_id>/aggregations", "DS1", "post",
     {"json": {"dataset_id": "DS1", "analysis_id": "A1", "filters": {}}}),
    ("aggregations-filtered", "aggregations", "Aggregations", "/h5ad/<dataset_id>/aggregations", "DS1", "post",
     {"json": {"dataset_id": "DS1", "analysis_id": "A1", "filters": {"cluster": ["a"]}}}),
    ("availableDisplayTypes", "available_display_types", "AvailableDisplayTypes",
     "/h5ad/<dataset_id>/availableDisplayTypes", "DS1", "post",
     {"json": {"session_id": "sess", "dataset_id": "DS1", "analysis_id": "A1"}}),
    ("mg_availableDisplayTypes", "available_display_types", "MGAvailableDisplayTypes",
     "/h5ad/<dataset_id>/mg_availableDisplayTypes", "DS1", "post",
     {"json": {"session_id": "sess", "dataset_id": "DS1", "analysis_id": "A1"}}),
    ("h5ad", "h5ad", "H5ad", "/h5ad/<dataset_id>", "DS1", "get",
     {"query_string": {"analysis_id": "A1"}}),
    ("genes", "gene_symbols", "GeneSymbols", "/h5ad/<dataset_id>/genes", "DS1", "get",
     {"query_string": {"analysis_id": "A1"}}),
]


class TestAnalysisParamContract:
    """Every API route that loads a dataset uses the analysis parameter the frontend sends it.

    A route reading "analysis" while the page sends "analysis_id" (or the reverse) silently plots or lists
    the primary dataset instead of the chosen analysis (#362 for tSNE, #1048 for the gene list).
    """

    MODULES = {
        "aggregations": aggregations,
        "available_display_types": available_display_types,
        "gene_symbols": gene_symbols,
        "h5ad": h5ad,
        "plotly_data": plotly_data,
        "spatial_scanpy_data": spatial_scanpy_data,
        "tsne_data": tsne_data,
    }
    LOADERS = ("get_adata_from_analysis", "get_adata_shadow", "get_spatial_adata")

    def received_analysis(self, request, monkeypatch, module_name, resource_name, route, dataset_id, method, kwargs):
        """Call the route as the frontend does; return the analysis value each dataset loader was given."""
        if module_name == "mg_plotly_data":
            module = request.getfixturevalue("mg_plotly_data")
        else:
            module = self.MODULES[module_name]

        datasets = {"DS1": SINGLE_CELL, "SP1": SPATIAL}
        monkeypatch.setattr(module.geardb, "get_dataset_by_id", lambda dataset_id, *a, **k: datasets.get(dataset_id))

        received = []
        if module is tsne_data:
            # tSNE routes hand the analysis to validate_args, which looks up the analysis and loads it
            def validate_args(dataset_id, gene_symbols, analysis, session_id, projection_id):
                received.append(analysis)
                return {"success": -1, "message": "stop after recording the analysis"}
            monkeypatch.setattr(tsne_data, "validate_args", validate_args)
        else:
            def loader(analysis, dataset_id, session_id, *args, **kw):
                received.append(analysis)
                raise FileNotFoundError("stop after recording the analysis")
            for name in self.LOADERS:
                if hasattr(module, name):
                    monkeypatch.setattr(module, name, loader)

        client = make_client(getattr(module, resource_name), route)
        client.set_cookie("gear_session_id", "sess")
        getattr(client, method)(route.replace("<dataset_id>", dataset_id), **kwargs)
        return received

    @pytest.mark.parametrize(
        "module_name, resource_name, route, dataset_id, method, kwargs",
        [case[1:] for case in ANALYSIS_PARAM_ROUTES],
        ids=[case[0] for case in ANALYSIS_PARAM_ROUTES],
    )
    def test_route_loads_the_analysis_the_frontend_sends(self, request, monkeypatch, module_name, resource_name, route, dataset_id, method, kwargs):
        """Regression for #1048 (and #362): the analysis in the request, under the name the frontend uses, reaches the dataset loader."""
        sent = kwargs.get("json", kwargs.get("query_string", {}))
        expected = sent.get("analysis", sent.get("analysis_id"))
        received = self.received_analysis(request, monkeypatch, module_name, resource_name, route, dataset_id, method, kwargs)
        assert received == [expected]
# ---------------------------------------------------------------- 3-D scatter (#446)

class TestScatter3d:
    """#446: single-gene 3-D scatter plots through POST /plot/<dataset_id> and their availability."""

    def test_z_axis_can_be_an_analysis_embedding(self, monkeypatch):
        """#446: a z axis like X_umap_2 is read from adata.obsm, as x and y are."""
        result = embedding_plot(
            monkeypatch, analysis_adata(), "X_tsne_1", "X_tsne_2", plot_type="scatter3d", z_axis="X_umap_2"
        )
        assert result["success"] == 1, result["message"]
        trace = result["plot_json"]["data"][0]
        assert trace["type"] == "scatter3d"
        assert sorted(map(float, decode(trace["z"]))) == [50.0, 60.0, 70.0, 80.0]
        assert result["z_axis"] == "X_umap_2"

    def test_missing_z_axis_is_an_error(self, monkeypatch):
        """#446: a 3-D scatter without a z axis is refused with a clear message."""
        result = embedding_plot(monkeypatch, analysis_adata(), "X_tsne_1", "X_tsne_2", plot_type="scatter3d")
        assert result["success"] == -1
        assert "Z-axis" in result["message"]

    def test_unknown_z_axis_is_an_error(self, monkeypatch):
        """#446: a z axis that is neither an obs column, an embedding axis nor raw_value is refused."""
        result = embedding_plot(
            monkeypatch, analysis_adata(), "X_tsne_1", "X_tsne_2", plot_type="scatter3d", z_axis="nope"
        )
        assert result["success"] == -1
        assert "Z-axis arg 'nope' not found" in result["message"]

    def test_downloaded_image_keeps_the_rotated_camera(self, monkeypatch):
        """#446: the tile's camera sent in custom_props.layout is applied without losing the scene axis settings."""
        camera = {"eye": {"x": 0.1, "y": 2.0, "z": 0.5}}
        result = embedding_plot(
            monkeypatch, analysis_adata(), "X_tsne_1", "X_tsne_2", plot_type="scatter3d", z_axis="raw_value",
            z_title="Z", custom_props={"layout": {"scene": {"camera": camera}}},
        )
        assert result["success"] == 1, result["message"]
        scene = result["plot_json"]["layout"]["scene"]
        assert scene["camera"]["eye"] == camera["eye"]
        assert scene["zaxis"]["title"]["text"] == "Z"

    def test_z_axis_is_dropped_for_2d_plots(self, monkeypatch):
        """#446: z-axis settings sent with a 2-D plot type do not change the plot and are not echoed back."""
        result = embedding_plot(
            monkeypatch, analysis_adata(), "X_tsne_1", "X_tsne_2",
            z_axis="X_umap_2", z_min=0, z_max=1, z_title="Z", hide_z_labels=True,
        )
        assert result["success"] == 1, result["message"]
        assert result["plot_json"]["data"][0]["type"] == "scatter"
        assert [result[key] for key in ("z_axis", "z_min", "z_max", "z_title")] == [None] * 4
        assert result["hide_z_labels"] is False

    @pytest.mark.parametrize("obs_columns, obsm_key, expected", [
        ({"Embeddings_1": "numeric", "Embeddings_2": "numeric"}, None, True),
        ({}, "X_umap", True),
        ({"only_one": "numeric"}, None, False),
        ({"tSNE_group": "categorical"}, None, False),
    ])
    def test_available_with_two_continuous_series_besides_expression(
        self, monkeypatch, tmp_path, obs_columns, obsm_key, expected
    ):
        """#446: scatter3d needs three continuous axes: expression plus two numeric obs columns or an embedding."""
        types_ = display_types(monkeypatch, tmp_path, embedding_adata(obs_columns, obsm_key))
        assert types_["scatter3d"] is expected


# ---------------------------------------------------------------- curator options ignored or mismatched (#1397)

WWW_DIR = Path(__file__).resolve().parents[2] / "www"


class TestCuratorOptionMismatches:
    """Curator options that were silently ignored, or whose curator and API defaults disagreed."""

    @staticmethod
    def curator_option_classes():
        """(curator JS file, element class, config key) for every classElt2Prop entry in the curators."""
        for js in ("dataset_curator.js", "multigene_curator.js"):
            src = (WWW_DIR / "js" / js).read_text()
            for block in re.finditer(r"classElt2Prop\s*=\s*\{(.*?)\};", src, re.DOTALL):
                for cls, prop in re.findall(r'"(js-[\w-]+)"\s*:\s*"(\w+)"', block.group(1)):
                    yield js, cls, prop

    def test_every_curator_option_class_exists_in_the_html(self):
        """Regression for #1397: quadrant cutoffs used class names no input had, so they were never sent."""
        pages = list(WWW_DIR.glob("*.html")) + list((WWW_DIR / "include").rglob("*.html"))
        html_classes = set()
        for page in pages:
            for value in re.findall(r'class="([^"]*)"', page.read_text()):
                html_classes.update(value.split())
        missing = [(js, cls, prop) for js, cls, prop in self.curator_option_classes() if cls not in html_classes]
        assert missing == []

    def test_volcano_log2fc_inputs_default_to_the_api_defaults(self):
        """Regression for #1397: the curator showed -1/1 (and capped the upper bound at 0) while the API defaulted to -2/2."""
        html = (WWW_DIR / "include" / "plot_config" / "post_plot" / "advanced_volcano.html").read_text()
        api = (WWW_DIR / "api" / "resources" / "mg_plotly_data.py").read_text()
        for bound in ("lower", "upper"):
            (tag,) = [t for t in re.findall(r"<input[^>]*>", html) if f"js-dash-{bound}-logfc-threshold" in t]
            (api_default,) = re.findall(rf'_number_param\(req, "{bound}_logfc_threshold", (-?[\d.]+)\)', api)
            assert float(re.search(r'value="(-?[\d.]+)"', tag).group(1)) == float(api_default), bound
        assert float(api_default) == 1   # #1397: both bounds default to +/-1
        (upper,) = [t for t in re.findall(r"<input[^>]*>", html) if "js-dash-upper-logfc-threshold" in t]
        assert 'max="0"' not in upper

    # SVG colors are applied in the browser (dataset-svg-fxns.js), not sent to the API
    BROWSER_ONLY_KEYS = {"low_color", "mid_color", "high_color"}

    def test_every_curator_config_key_is_read_by_the_api(self):
        """Regression for #1397: the volcano "annotate non-significant" checkbox was saved as a key the API never read."""
        api_source = "\n".join(p.read_text() for p in (WWW_DIR / "api" / "resources").glob("*.py"))
        unread = [
            (js, prop) for js, _cls, prop in self.curator_option_classes()
            if prop not in self.BROWSER_ONLY_KEYS and f'"{prop}"' not in api_source and f"'{prop}'" not in api_source
        ]
        assert unread == []

    @pytest.mark.parametrize("body, expected", [({}, True), ({"annotate_nonsignificant": False}, False)])
    def test_volcano_annotate_nonsignificant(self, mg_plotly_data, mg_client, monkeypatch, body, expected):
        """Regression for #1397: the API annotates non-significant genes unless annotate_nonsignificant is false."""
        import plotly.graph_objects as go
        mg = mg_plotly_data.mg
        monkeypatch.setattr(mg, "validate_volcano_conditions", lambda *a, **k: ("condition", "x", "y"))
        monkeypatch.setattr(mg, "prep_volcano_dataframe", lambda *a, **k: pd.DataFrame({"gene_symbol": ["G1", "G2"]}))
        monkeypatch.setattr(mg, "create_volcano_plot", lambda *a, **k: go.Figure())
        seen = []
        monkeypatch.setattr(mg, "add_gene_annotations_to_volcano_plot", lambda fig, genes, annotate: seen.append(annotate))

        result = mg_plot(mg_client, plot_type="volcano", query_condition="condition;-;x", ref_condition="condition;-;y", **body)
        assert result["success"] == 1, result.get("message")
        assert seen == [expected]

    def test_skip_gene_plot_with_null_expression_palette(self, monkeypatch):
        """Regression for #1397: with "skip gene plot" the curator sent expression_palette null, which crashed a continuous colorize panel."""
        from matplotlib.figure import Figure
        adata = anndata.AnnData(
            X=np.linspace(0, 1, 12, dtype=np.float32).reshape(6, 2),
            obs=pd.DataFrame(
                {"tSNE_1": np.arange(6.0), "tSNE_2": np.arange(6.0)[::-1], "score": np.linspace(100, 200, 6)},
                index=[f"c{i}" for i in range(6)],
            ),
            var=pd.DataFrame({"gene_symbol": ["G1", "G2"]}, index=["E1", "E2"]),
        )
        ana = types.SimpleNamespace(dataset_id="DS1", id="DS1", dataset_path="/nonexistent/DS1.h5ad")
        monkeypatch.setattr(tsne_data.plt, "savefig", lambda *a, **k: None, raising=False)
        monkeypatch.setattr(Figure, "savefig", lambda self, buf, *a, **k: buf.write(b"png"))
        result = tsne_data.generate_tsne_figure(
            adata, ana, ["G1"], "tsne_static", "tSNE_1", "tSNE_2",
            colorize_by="score", expression_palette=None, skip_gene_plot=True,
        )
        assert result["success"] == 1, result


# ---------------------------------------------------------------- projection registry (projectr)

# Import the fixture that loads resources.projectr with stubs for its production-only dependencies
from test_api_projectr_helpers import projectr_module  # noqa: E402,F401


class _NoCloudRun:
    """Server config with Cloud Run off, so projections run in-process."""

    def getboolean(self, section, option, fallback=False):
        return False

    def get(self, section, option, fallback=None):
        return fallback


class TestIssue1143ProjectionRegistry:
    """
    Each dataset's projections.json lists one entry per pattern, algorithm and z-score choice.
    UMgEAR and NeMO Analytics have duplicate entries and CSVs that no entry points to.
    """

    GENES = ["ENSG1", "ENSG2", "ENSG3"]

    @pytest.fixture
    def projections(self, projectr_module, monkeypatch, tmp_path):  # noqa: F811 (the imported fixture)
        """resources.projectr writing under tmp_path, with a small dataset projected in-process (PCA)."""
        mod = projectr_module
        root = tmp_path / "projections"
        for sub in ("by_dataset/DS1", "job_status", "chunk_outputs"):
            (root / sub).mkdir(parents=True)
        (root / "by_dataset" / "DS1" / "projections.json").write_text("{}")
        (tmp_path / "carts").mkdir()

        monkeypatch.setattr(mod, "PROJECTIONS_BASE_DIR", root)
        monkeypatch.setattr(mod, "JOB_STATUS_DIR", root / "job_status")
        monkeypatch.setattr(mod, "CHUNK_OUTPUTS_DIR", root / "chunk_outputs")
        monkeypatch.setattr(mod, "CARTS_BASE_DIR", tmp_path / "carts")
        monkeypatch.setattr(mod, "servercfg", _NoCloudRun())

        # The in-process PCA projection is a matrix product (services/projectr/main.py)
        projectr_pkg = types.ModuleType("projectr")
        projectr_main = types.ModuleType("projectr.main")
        projectr_main.do_pca_projection = lambda target_df, loading_df: target_df.transpose().dot(loading_df)
        monkeypatch.setitem(sys.modules, "projectr", projectr_pkg)
        monkeypatch.setitem(sys.modules, "projectr.main", projectr_main)

        adata = anndata.AnnData(X=np.arange(12, dtype=np.float32).reshape(4, 3),
                                obs=pd.DataFrame(index=[f"c{i}" for i in range(4)]),
                                var=pd.DataFrame(index=self.GENES))
        analysis = types.SimpleNamespace(dataset_path=tmp_path / "DS1.h5ad", get_adata=lambda **kwargs: adata.copy())
        genecart = types.SimpleNamespace(num_genes=3, organism_id=1, get_gene_counts=lambda: None)
        dataset = types.SimpleNamespace(organism_id=1, dtype="single-cell-rnaseq")
        monkeypatch.setattr(mod.geardb, "get_gene_cart_by_share_id", lambda share_id: genecart)
        monkeypatch.setattr(mod.geardb, "get_dataset_by_id", lambda dataset_id: dataset)
        monkeypatch.setattr(mod, "get_analysis", lambda *args, **kwargs: analysis)

        return types.SimpleNamespace(mod=mod, root=root, dataset_dir=root / "by_dataset" / "DS1", carts=tmp_path / "carts")

    def add_cart(self, projections, cart_id):
        (projections.carts / f"cart.{cart_id}.tab").write_text(
            "gene_id\tgene_sym\tP1\tP2\n" + "".join(f"{g}\tS{i}\t{i}\t1\n" for i, g in enumerate(self.GENES)))

    def run(self, projections, cart_id, projection_id):
        status = projections.mod.projectr_callback("DS1", cart_id, projection_id, "session", "weighted-list",
                                                   "pca", False, False)
        return status

    def registry(self, projections):
        return json.loads((projections.dataset_dir / "projections.json").read_text())

    def write_registry(self, projections, content):
        (projections.dataset_dir / "projections.json").write_text(json.dumps(content))

    def entry(self, uuid, algorithm="pca", zscore=False):
        return {"uuid": uuid, "algorithm": algorithm, "zscore": zscore}

    def test_run_writes_no_by_genecart_copy(self, projections):
        """#1143: nothing reads projections/by_genecart, so runs no longer write a copy there."""
        self.add_cart(projections, "GC1")
        assert self.run(projections, "GC1", "P1")["status"] == "complete"
        assert (projections.dataset_dir / "P1.csv").is_file()
        assert not (projections.root / "by_genecart").exists()

    def test_output_file_creates_no_by_genecart_folder(self, projections):
        """#1143: checking for an existing projection creates only the dataset's registry."""
        (projections.dataset_dir / "projections.json").unlink()
        assert ok_json(self.output_file(projections)) == {"projection_id": None}
        assert json.loads((projections.dataset_dir / "projections.json").read_text()) == {}
        assert not (projections.root / "by_genecart").exists()

    def test_rerun_replaces_the_entry_instead_of_adding_one(self, projections):
        """Regression for #1143: running the same projection again (same ID) left two identical entries."""
        self.add_cart(projections, "GC1")
        assert self.run(projections, "GC1", "P1")["status"] == "complete"
        assert self.run(projections, "GC1", "P1")["status"] == "complete"
        assert [e["uuid"] for e in self.registry(projections)["GC1"]] == ["P1"]

    def test_run_replaces_an_older_entry_for_the_same_options(self, projections):
        """Regression for #1143: an older entry with the same options (a different ID) was kept beside the new one."""
        self.add_cart(projections, "GC1")
        self.write_registry(projections, {
            "GC1": [self.entry("OLD"), self.entry("NMF1", algorithm="nmf")],
            "GC2": [self.entry("OTHER")],
        })
        assert self.run(projections, "GC1", "P1")["status"] == "complete"
        registry = self.registry(projections)
        assert sorted(e["uuid"] for e in registry["GC1"]) == ["NMF1", "P1"]
        assert [e["uuid"] for e in registry["GC2"]] == ["OTHER"]

    def test_unreadable_registry_is_not_replaced(self, projections):
        """Regression for #1143: a registry that couldn't be read (e.g. mid-write) was overwritten with only the new entry."""
        self.add_cart(projections, "GC1")
        half_written = '{"GC2": [{"uuid": "OTHER", "algorithm": "pca", "zs'
        (projections.dataset_dir / "projections.json").write_text(half_written)
        status = self.run(projections, "GC1", "P1")
        assert status["status"] == "failed"
        assert (projections.dataset_dir / "projections.json").read_text() == half_written

    def test_concurrent_runs_on_one_dataset_keep_both_entries(self, projections, monkeypatch):
        """Regression for #1143: two runs finishing together on one dataset each wrote back what they had read, losing one entry."""
        import threading

        from gear import projection_registry
        for cart_id in ("GC1", "GC2"):
            self.add_cart(projections, cart_id)

        # Hold each dataset registry write until both runs reach it (or 2 s pass), so both
        #  runs have read the registry before either writes, unless the update is locked
        both_ready = threading.Barrier(2)
        write_registry = projection_registry.write_registry

        def write_together(content, path):
            if Path(path).parent == projections.dataset_dir:
                try:
                    both_ready.wait(timeout=2)
                except threading.BrokenBarrierError:
                    pass
            write_registry(content, path)
        monkeypatch.setattr(projection_registry, "write_registry", write_together)

        statuses = {}
        threads = [threading.Thread(target=lambda c=c, p=p: statuses.__setitem__(c, self.run(projections, c, p)))
                   for c, p in (("GC1", "P1"), ("GC2", "P2"))]
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join(timeout=30)

        assert {c: s["status"] for c, s in statuses.items()} == {"GC1": "complete", "GC2": "complete"}
        registry = self.registry(projections)
        assert {c: [e["uuid"] for e in registry.get(c, [])] for c in ("GC1", "GC2")} == {"GC1": ["P1"], "GC2": ["P2"]}

    def output_file(self, projections, **body):
        client = make_client(projections.mod.ProjectROutputFile, "/projectr/<dataset_id>/output_file")
        return client.post("/projectr/DS1/output_file", json={"genecart_id": "GC1", "algorithm": "pca",
                                                               "zscore": False, **body})

    def test_lookup_skips_an_entry_whose_csv_is_missing(self, projections):
        """Regression for #1143: the first matching entry had no CSV, so a later matching entry with one was missed and the projection reran."""
        self.write_registry(projections, {"GC1": [self.entry("GONE"), self.entry("P1")]})
        (projections.dataset_dir / "P1.csv").write_text("x")
        assert ok_json(self.output_file(projections)) == {"projection_id": "P1"}

    def test_lookup_reads_a_legacy_cart_key(self, projections):
        """
        Regression for #1143: a legacy "cart.<id>" key made ProjectROutputFile fail (HTTP 500). It renamed
        by_genecart/cart.<id> onto the dataset's folder, then looked up the key it had just removed.
        """
        self.write_registry(projections, {"cart.GC1": [{"uuid": "P9", "is_pca": 1}]})
        (projections.dataset_dir / "P9.csv").write_text("x")
        assert ok_json(self.output_file(projections)) == {"projection_id": "P9"}
        assert projections.dataset_dir.is_dir()
