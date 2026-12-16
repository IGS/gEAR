"""
Regression tests for closed GitHub issues in the Flask API resources (www/api/resources).

Each test names its issue. Resources are called through Flask's test client with small
in-memory AnnData objects standing in for the dataset loaders.
"""

import base64
import importlib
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
from gear import metadata_fields as mf
from resources import (
    aggregations,
    available_display_types,
    common,
    gene_symbols,
    h5ad,
    plotly_data,
    svg_data,
    tsne_data,
)

SINGLE_CELL = types.SimpleNamespace(id="DS1", dtype="single-cell-rnaseq", log_transformation=None)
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


class TestCodeScanning422GeneListErrorExposure:
    """Code-scanning alert 422 (py/stack-trace-exposure): load errors in the dataset gene list must not reach the caller."""

    # An error like the ones h5py or the analysis loader raise, naming a server path.
    SERVER_PATH = "/var/www/datasets/DS1.h5ad"

    @pytest.fixture
    def client(self, monkeypatch):
        monkeypatch.setattr(gene_symbols.geardb, "get_dataset_by_id", lambda dataset_id: SINGLE_CELL)

        def failing_loader(*args, **kwargs):
            raise OSError(f"Unable to synchronously open file (truncated file: name = '{self.SERVER_PATH}')")

        monkeypatch.setattr(gene_symbols, "get_adata_shadow", failing_loader)
        return make_client(gene_symbols.GeneSymbols, "/h5ad/<dataset_id>/genes")

    def test_json_error_hides_exception_text(self, client, capsys):
        """Regression for code-scanning alert 422: a load error gives a generic JSON message; the exception goes to the server log only."""
        result = ok_json(client.get("/h5ad/DS1/genes"))
        assert result["success"] == -1
        assert self.SERVER_PATH not in result["message"]
        assert self.SERVER_PATH in capsys.readouterr().err

    def test_text_error_hides_exception_text(self, client, capsys):
        """Regression for code-scanning alert 422: in text mode a load error gives a generic message; the exception goes to the server log only."""
        resp = client.get("/h5ad/DS1/genes?format=text")
        assert resp.status_code == 400
        assert self.SERVER_PATH not in resp.get_data(as_text=True)
        assert self.SERVER_PATH in capsys.readouterr().err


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


# ---------------------------------------------------------------- exception text kept out of responses

# A load error like the ones h5py, anndata or zarr raise, naming a server path.
SERVER_PATH = "/var/www/datasets/DS1.h5ad"


def raise_server_path_error(*args, **kwargs):
    raise OSError(f"Unable to synchronously open file (truncated file: name = '{SERVER_PATH}')")


def assert_error_hidden_and_logged(body, capsys):
    """The response body does not carry the exception text; the server log (stderr) does."""
    assert SERVER_PATH not in body
    assert SERVER_PATH in capsys.readouterr().err


# tSNE routes are left out: they already log the error and return a fixed message (validate_args in tsne_data).
LOAD_ERROR_ROUTES = [case for case in ANALYSIS_PARAM_ROUTES if case[1] != "tsne_data"]


class TestCodeScanning422LoadErrorsHidden:
    """Follow-up to code-scanning alert 422: no route that loads a dataset returns the load error's text."""

    @pytest.mark.parametrize(
        "module_name, resource_name, route, dataset_id, method, kwargs",
        [case[1:] for case in LOAD_ERROR_ROUTES],
        ids=[case[0] for case in LOAD_ERROR_ROUTES],
    )
    def test_load_error_text_is_logged_not_returned(self, request, monkeypatch, capsys, module_name, resource_name, route, dataset_id, method, kwargs):
        """Regression for code-scanning alert 422: a dataset load error gives a fixed message; the exception goes to the server log only."""
        if module_name == "mg_plotly_data":
            module = request.getfixturevalue("mg_plotly_data")
        else:
            module = TestAnalysisParamContract.MODULES[module_name]

        datasets = {"DS1": SINGLE_CELL, "SP1": SPATIAL}
        monkeypatch.setattr(module.geardb, "get_dataset_by_id", lambda dataset_id, *a, **k: datasets.get(dataset_id))
        for name in TestAnalysisParamContract.LOADERS:
            if hasattr(module, name):
                monkeypatch.setattr(module, name, raise_server_path_error)

        client = make_client(getattr(module, resource_name), route)
        resp = getattr(client, method)(route.replace("<dataset_id>", dataset_id), **kwargs)
        assert resp.get_json()["success"] == -1
        assert_error_hidden_and_logged(resp.get_data(as_text=True), capsys)

    def test_plot_build_error_text_is_logged_not_returned(self, monkeypatch, capsys):
        """Regression for code-scanning alert 422: an unexpected error while building a Plotly plot gives a fixed message; the exception goes to the server log only."""
        monkeypatch.setattr(plotly_data, "generate_plot", raise_server_path_error)
        client = make_client(plotly_data.PlotlyData, "/plot/<dataset_id>")
        monkeypatch.setattr(plotly_data.geardb, "get_dataset_by_id", lambda *a, **k: SINGLE_CELL)
        monkeypatch.setattr(plotly_data, "get_adata_from_analysis", lambda *a, **k: analysis_adata())
        resp = client.post("/plot/DS1", json={"gene_symbol": "G1", "plot_type": "violin", "x_axis": "cluster"})
        assert resp.get_json()["success"] == -1
        assert_error_hidden_and_logged(resp.get_data(as_text=True), capsys)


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


# ---------------------------------------------------------------- stored log transformation (#1385)

# dataset.log_transformation values for logged data, with the log base each one means and the
#  name of that scale in plot labels
LOGGED_DATASETS = [
    ("natural log transformation", np.e, "natural log"),
    ("log2 transformation", 2, "log2"),
    ("log10 transformation", 10, "log10"),
]
# A dataset in the hardcoded LOG10_TRANSFORMED_DATASETS list, which predates the stored value
LISTED_LOG10_DATASET = "320ca057-0119-4f32-8397-7761ea084ed1"


def build_de_adata():
    """6 cells, two in each of the conditions x, y and z, for the differential expression plots."""
    obs = pd.DataFrame({"condition": pd.Categorical(["x", "x", "y", "y", "z", "z"])},
                       index=[f"c{i}" for i in range(6)])
    var = pd.DataFrame({"gene_symbol": ["G1", "G2"]}, index=pd.Index(["E1", "E2"], name="ensembl_id"))
    X = np.array([[1, 2], [3, 4], [5, 6], [7, 8], [9, 10], [11, 12]], dtype=np.float32)
    return anndata.AnnData(X=X, obs=obs, var=var)


class FakeDiffxpyTests:
    """Stands in for diffxpy.api.test, recording the matrix and is_logged flag each test is given."""

    def __init__(self):
        self.calls = []

    def t_test(self, data, grouping, gene_names, is_logged):
        X = data.X.toarray() if hasattr(data.X, "toarray") else np.asarray(data.X)
        self.calls.append({"X": X.astype(float), "is_logged": is_logged})
        n = data.n_vars
        summary = pd.DataFrame({"gene": list(gene_names), "pval": [0.5] * n, "qval": [0.5] * n, "log2fc": [0.0] * n})
        return types.SimpleNamespace(summary=lambda: summary)

    rank_test = t_test


class TestIssue1385MultigeneStoredLogTransformation:
    """The multigene plots read dataset.log_transformation instead of only the hardcoded log10 list."""

    @pytest.fixture
    def client_for(self, mg_plotly_data, monkeypatch):
        """Returns a function that makes a client whose dataset has the given stored log_transformation."""
        def make(log_transformation, adata_builder=build_mg_adata):
            dataset = types.SimpleNamespace(id="DS1", dtype="single-cell-rnaseq", log_transformation=log_transformation)
            monkeypatch.setattr(mg_plotly_data.geardb, "get_dataset_by_id", lambda *a, **k: dataset)
            monkeypatch.setattr(mg_plotly_data, "get_adata_from_analysis", lambda *a, **k: adata_builder())
            return make_client(mg_plotly_data.MGPlotlyData, "/plot/<dataset_id>/mg_plotly")
        return make

    @pytest.fixture
    def fake_de(self, mg_plotly_data, monkeypatch):
        """Replace diffxpy and the DE figures, keeping the real prep_volcano/quadrant_dataframe."""
        import plotly.graph_objects as go
        fake = FakeDiffxpyTests()
        mg = mg_plotly_data.mg
        monkeypatch.setattr(mg, "de", types.SimpleNamespace(test=fake), raising=False)
        monkeypatch.setattr(mg, "create_volcano_plot", lambda *a, **k: go.Figure())
        monkeypatch.setattr(mg, "create_quadrant_plot", lambda *a, **k: go.Figure())
        return fake

    @staticmethod
    def colorbar_title(result, trace_type):
        (trace,) = [t for t in result["plot_json"]["data"] if t["type"] == trace_type and (
            "colorbar" in t or "colorbar" in t.get("marker", {}))]
        colorbar = trace.get("colorbar") or trace["marker"]["colorbar"]
        return colorbar["title"]["text"]

    @pytest.mark.parametrize("stored, _base, _name", LOGGED_DATASETS)
    def test_heatmap_plots_logged_values_as_stored(self, client_for, stored, _base, _name):
        """Regression for #1385: a heatmap of an already-logged dataset shows its values as stored, not log2(x+1) of them."""
        result = mg_plot(client_for(stored), matrixplot=False)
        assert result["success"] == 1, result["message"]
        assert sorted(heatmap_z(result)[0]) == pytest.approx([1, 3, 5, 7])

    @pytest.mark.parametrize("stored, _base, _name", LOGGED_DATASETS)
    def test_dotplot_plots_logged_means_as_stored(self, client_for, stored, _base, _name):
        """Regression for #1385: dot plot colors of an already-logged dataset are the group means as stored."""
        result = mg_plot(client_for(stored), plot_type="dotplot")
        assert result["success"] == 1, result["message"]
        # The expression trace is the one with the colorbar (the others are the dot size legend)
        (trace,) = [t for t in result["plot_json"]["data"] if t["type"] == "scatter" and "colorbar" in t.get("marker", {})]
        # Means per cluster: G1 a = 2, b = 6; G2 a = 3, b = 7
        assert sorted(decode(trace["marker"]["color"])) == pytest.approx([2, 3, 6, 7])

    @pytest.mark.parametrize("stored, _base, name", LOGGED_DATASETS)
    @pytest.mark.parametrize("plot_type, trace_type", [("heatmap", "heatmap"), ("dotplot", "scatter")])
    def test_colorbar_names_the_stored_scale(self, client_for, stored, _base, name, plot_type, trace_type):
        """Regression for #1385: the colorbar names the scale the values are on (ln, log2 or log10)."""
        result = mg_plot(client_for(stored), plot_type=plot_type)
        assert result["success"] == 1, result["message"]
        title = self.colorbar_title(result, trace_type).lower()
        assert name in title, title

    @pytest.mark.parametrize("stored, _base, name", LOGGED_DATASETS)
    def test_violin_axis_names_the_stored_scale(self, client_for, stored, _base, name):
        """Regression for #1385: the violin plot's expression axis names the scale the values are on."""
        result = mg_plot(client_for(stored), plot_type="mg_violin")
        assert result["success"] == 1, result["message"]
        titles = [axis["title"]["text"] for key, axis in result["plot_json"]["layout"].items()
                  if key.startswith("yaxis") and axis.get("title", {}).get("text")]
        assert titles and all(name in t.lower() for t in titles), titles

    @pytest.mark.parametrize("stored", [None, "No Transformation"])
    def test_unlogged_or_unknown_is_still_log2_transformed(self, client_for, stored):
        """Regression for #1385: NULL (unknown) and "No Transformation" keep the log2(x+1) transformation."""
        result = mg_plot(client_for(stored), matrixplot=False)
        assert result["success"] == 1, result["message"]
        assert sorted(heatmap_z(result)[0]) == pytest.approx(np.log2([2, 4, 6, 8]))

    def test_stored_value_overrides_hardcoded_log10_list(self, client_for):
        """Regression for #1385: a stored log_transformation wins over the old hardcoded log10 list."""
        client = client_for("No Transformation")
        result = ok_json(client.post(f"/plot/{LISTED_LOG10_DATASET}/mg_plotly", json={
            "gene_symbols": ["G1", "G2"], "plot_type": "heatmap", "primary_col": "cluster", "matrixplot": False}))
        assert result["success"] == 1, result["message"]
        assert sorted(heatmap_z(result)[0]) == pytest.approx(np.log2([2, 4, 6, 8]))

    def test_hardcoded_log10_list_still_applies_when_unknown(self, client_for):
        """Regression for #1385: until it is backfilled, a listed dataset with no stored value is still treated as log10."""
        client = client_for(None)
        result = ok_json(client.post(f"/plot/{LISTED_LOG10_DATASET}/mg_plotly", json={
            "gene_symbols": ["G1", "G2"], "plot_type": "heatmap", "primary_col": "cluster", "matrixplot": False}))
        assert result["success"] == 1, result["message"]
        assert sorted(heatmap_z(result)[0]) == pytest.approx([1, 3, 5, 7])

    DE_PLOTS = [
        {"plot_type": "volcano", "query_condition": "condition;-;y", "ref_condition": "condition;-;x"},
        {"plot_type": "quadrant", "ref_condition": "condition;-;x",
         "compare1_condition": "condition;-;y", "compare2_condition": "condition;-;z"},
    ]

    @pytest.mark.parametrize("stored, base, _name", LOGGED_DATASETS)
    @pytest.mark.parametrize("body", DE_PLOTS, ids=["volcano", "quadrant"])
    def test_de_tests_get_logged_values_in_natural_log(self, client_for, fake_de, stored, base, _name, body):
        """Regression for #1385: diffxpy takes logged values as natural logs, so log2/log10 values are converted to ln (x * ln(base)) for correct log2 fold changes."""
        result = mg_plot(client_for(stored, build_de_adata), **body)
        # 2 is a warning that searched genes aren't annotated, since the figure is a stand-in
        assert result["success"] in (1, 2), result.get("message")
        assert fake_de.calls
        for call in fake_de.calls:
            assert call["is_logged"] is True
        # The first test compares the reference condition x (cells c0, c1) with condition y (c2, c3)
        expected = np.array([[1, 2], [3, 4], [5, 6], [7, 8]]) * np.log(base)
        assert fake_de.calls[0]["X"] == pytest.approx(expected)

    @pytest.mark.parametrize("stored", [None, "No Transformation"])
    @pytest.mark.parametrize("body", DE_PLOTS, ids=["volcano", "quadrant"])
    def test_de_tests_on_unlogged_values_are_unchanged(self, client_for, fake_de, stored, body):
        """Regression for #1385: unlogged and unknown data still go to diffxpy as x + 1 with is_logged False."""
        result = mg_plot(client_for(stored, build_de_adata), **body)
        assert result["success"] in (1, 2), result.get("message")
        assert fake_de.calls[0]["is_logged"] is False
        assert fake_de.calls[0]["X"] == pytest.approx(np.array([[1, 2], [3, 4], [5, 6], [7, 8]]) + 1)


# ---------------------------------------------------------------- #1406: expression scale on single-gene plots

class TestIssue1406SingleGeneExpressionScale:
    """The single-gene curator reports the scale of the plotted expression values and names it on the colorbar."""

    NATURAL, LOG2, LOG10 = mf.LOG_TRANSFORMATIONS[1:]

    @staticmethod
    def plot(monkeypatch, stored, projection=False, **body):
        dataset = types.SimpleNamespace(id="DS1", dtype="single-cell-rnaseq", log_transformation=stored)
        monkeypatch.setattr(plotly_data.geardb, "get_dataset_by_id", lambda *a, **k: dataset)
        monkeypatch.setattr(plotly_data, "get_adata_from_analysis", lambda *a, **k: analysis_adata())
        if projection:
            monkeypatch.setattr(plotly_data, "create_projection_adata", lambda adata, *a, **k: adata)
            body["projection_id"] = "P1"
        client = make_client(plotly_data.PlotlyData, "/plot/<dataset_id>")
        result = ok_json(client.post("/plot/DS1", json={"gene_symbol": "G1", "plot_type": "scatter", **body}))
        assert result["success"] == 1, result["message"]
        return result

    @pytest.mark.parametrize("stored, log_base, label", [(NATURAL, "e", "natural log"), (LOG2, "2", "log2"), (LOG10, "10", "log10")])
    def test_logged_dataset_reports_stored_scale(self, monkeypatch, stored, log_base, label):
        """Regression for #1406: a dataset logged before upload reports its scale in the response."""
        result = self.plot(monkeypatch, stored, x_axis="cluster", y_axis="raw_value")
        assert result["expression_scale"] == {"log_base": log_base, "label": label, "source": "stored"}

    @pytest.mark.parametrize("stored", ["No Transformation", None])
    def test_unlogged_or_unknown_dataset_reports_no_scale(self, monkeypatch, stored):
        """Regression for #1406: raw and not-yet-backfilled datasets report no scale instead of a guess."""
        result = self.plot(monkeypatch, stored, x_axis="cluster", y_axis="raw_value")
        assert result["expression_scale"] is None

    def test_projection_reports_no_scale(self, monkeypatch):
        """Regression for #1406: a projection plots pattern weights, not expression, so it has no expression scale."""
        result = self.plot(monkeypatch, self.LOG2, projection=True, x_axis="cluster", y_axis="raw_value")
        assert result["expression_scale"] is None

    def test_colorbar_names_gene_and_scale(self, monkeypatch):
        """Regression for #1406: coloring by expression titles the colorbar with the gene and scale, not "raw_value"."""
        result = self.plot(monkeypatch, self.LOG2, x_axis="X_tsne_1", y_axis="X_tsne_2", color_name="raw_value")
        assert result["plot_json"]["layout"]["coloraxis"]["colorbar"]["title"]["text"] == "G1 (log2)"

    @pytest.mark.parametrize("stored", ["No Transformation", None])
    def test_colorbar_names_gene_when_scale_unknown(self, monkeypatch, stored):
        """Regression for #1406: without a known scale the colorbar shows just the gene."""
        result = self.plot(monkeypatch, stored, x_axis="X_tsne_1", y_axis="X_tsne_2", color_name="raw_value")
        assert result["plot_json"]["layout"]["coloraxis"]["colorbar"]["title"]["text"] == "G1"

    def test_user_axis_title_is_left_alone(self, monkeypatch):
        """Regression for #1406: a curator-typed y title is returned and drawn unchanged."""
        result = self.plot(monkeypatch, self.LOG2, x_axis="cluster", y_axis="raw_value", y_title="My title")
        assert result["y_title"] == "My title"
        assert result["plot_json"]["layout"]["yaxis"]["title"]["text"] == "My title"

    @staticmethod
    def y_title_annotations(result):
        return [a["text"] for a in result["plot_json"]["layout"].get("annotations", []) if a.get("textangle") == -90]

    @pytest.mark.parametrize("stored, label", [(NATURAL, "natural log"), (LOG2, "log2"), (LOG10, "log10")])
    def test_default_y_title_names_scale(self, monkeypatch, stored, label):
        """Regression for #1406: the default y title says which log scale the expression values are on."""
        result = self.plot(monkeypatch, stored, x_axis="cluster", y_axis="raw_value")
        assert result["plot_json"]["layout"]["yaxis"]["title"]["text"] == f"expression of G1 ({label})"
        # Gene display pages still get no y title back, as before
        assert result["y_title"] is None

    @pytest.mark.parametrize("stored", ["No Transformation", None])
    def test_default_y_title_unchanged_when_scale_unknown(self, monkeypatch, stored):
        """Regression for #1406: raw and not-yet-backfilled datasets keep the plain default y title."""
        result = self.plot(monkeypatch, stored, x_axis="cluster", y_axis="raw_value")
        assert result["plot_json"]["layout"]["yaxis"]["title"]["text"] == "expression of G1"

    def test_projection_default_y_title_has_no_scale(self, monkeypatch):
        """Regression for #1406: projection pattern weights are not expression, so their title gets no scale."""
        result = self.plot(monkeypatch, self.LOG2, projection=True, x_axis="cluster", y_axis="raw_value")
        assert result["plot_json"]["layout"]["yaxis"]["title"]["text"] == "relative expression of G1"

    def test_violin_shared_y_title_names_scale(self, monkeypatch):
        """Regression for #1406: violin plots draw one shared y title, which names the scale."""
        result = self.plot(monkeypatch, self.LOG2, plot_type="violin", x_axis="cluster", y_axis="raw_value")
        assert self.y_title_annotations(result) == ["expression of G1 (log2)"]

    def test_facet_rows_share_one_y_title(self, monkeypatch):
        """Regression for #1406: with facet rows the scale is named once, in the shared y title, not per row."""
        result = self.plot(monkeypatch, self.LOG2, x_axis="cluster", y_axis="raw_value", facet_row="cluster")
        assert self.y_title_annotations(result) == ["expression of G1 (log2)"]
        layout = result["plot_json"]["layout"]
        per_row_titles = [v.get("title", {}).get("text") for k, v in layout.items() if k.startswith("yaxis")]
        assert not any(per_row_titles)

    def test_3d_default_z_title_names_scale(self, monkeypatch):
        """Regression for #1406: a 3-D scatter with expression on z names the scale in the default z title."""
        result = self.plot(monkeypatch, self.LOG2, plot_type="scatter3d",
                           x_axis="X_tsne_1", y_axis="X_tsne_2", z_axis="raw_value")
        assert result["plot_json"]["layout"]["scene"]["zaxis"]["title"]["text"] == "expression of G1 (log2)"


# ---------------------------------------------------------------- #1406: expression scale on tSNE/UMAP plots

class TestIssue1406EmbeddingExpressionScale:
    """Static tSNE/UMAP plots label each expression colorbar with the scale, and report it in the response."""

    LOG2 = mf.LOG_TRANSFORMATIONS[2]
    LOG2_SCALE = {"log_base": "2", "label": "log2", "source": "stored"}

    @staticmethod
    def build_adata():
        rng = np.random.default_rng(0)
        obs = pd.DataFrame(
            {
                "cluster": pd.Categorical(["a"] * 3 + ["b"] * 3),
                "score": np.linspace(100, 200, 6),
                "tSNE_1": rng.normal(size=6),
                "tSNE_2": rng.normal(size=6),
            },
            index=[f"cell{i}" for i in range(6)],
        )
        var = pd.DataFrame({"gene_symbol": ["G1", "G2"]}, index=["ENSG1", "ENSG2"])
        return anndata.AnnData(X=rng.uniform(size=(6, 2)).astype(np.float32), obs=obs, var=var)

    def validate(self, monkeypatch, stored, projection_id=None):
        dataset = types.SimpleNamespace(id="DS1", dtype="single-cell-rnaseq", log_transformation=stored)
        ana = types.SimpleNamespace(dataset_id="DS1", id="DS1", get_adata=lambda **k: self.build_adata())
        monkeypatch.setattr(tsne_data.geardb, "get_dataset_by_id", lambda *a, **k: dataset)
        monkeypatch.setattr(tsne_data, "get_analysis", lambda *a, **k: ana)
        monkeypatch.setattr(tsne_data, "create_projection_adata", lambda adata, *a, **k: adata)
        result = tsne_data.validate_args("DS1", "G1", None, "sess", projection_id)
        assert result["success"] == 1, result["message"]
        return result

    def draw(self, monkeypatch, **kwargs):
        """Run generate_tsne_figure with the real scanpy plot; return the result and the colorbar labels."""
        real_embedding = tsne_data.sc.pl.embedding
        captured = {}

        def keep_figure(adata, **kw):
            captured["fig"] = real_embedding(adata, **kw)
            return captured["fig"]

        monkeypatch.setattr(tsne_data.sc.pl, "embedding", keep_figure)
        ana = types.SimpleNamespace(dataset_id="DS1", id="DS1", dataset_path="/nonexistent/DS1.h5ad")
        result = tsne_data.generate_tsne_figure(
            self.build_adata(), ana, ["G1"], "tsne_static", "tSNE_1", "tSNE_2", **kwargs
        )
        assert result["success"] == 1, result["message"]
        # The scale is the colorbar's title, above the bar
        labels = [a.get_title() for a in captured["fig"].get_axes() if a.get_label() == "<colorbar>"]
        return result, labels

    def test_validate_args_reports_stored_scale(self, monkeypatch):
        """Regression for #1406: the dataset's stored log scale is looked up alongside the analysis."""
        assert self.validate(monkeypatch, self.LOG2)["expression_scale"] == self.LOG2_SCALE

    @pytest.mark.parametrize("stored", ["No Transformation", None])
    def test_validate_args_unlogged_or_unknown_has_no_scale(self, monkeypatch, stored):
        """Regression for #1406: raw and not-yet-backfilled datasets have no scale."""
        assert self.validate(monkeypatch, stored)["expression_scale"] is None

    def test_validate_args_projection_has_no_scale(self, monkeypatch):
        """Regression for #1406: projections color by pattern weights, not expression."""
        assert self.validate(monkeypatch, self.LOG2, projection_id="P1")["expression_scale"] is None

    def test_expression_colorbar_names_scale(self, monkeypatch):
        """Regression for #1406: the gene panel's colorbar is labeled with the scale, which the response reports."""
        result, labels = self.draw(monkeypatch, expression_scale=self.LOG2_SCALE)
        assert labels == ["log2"]
        assert result["expression_scale"] == self.LOG2_SCALE

    def test_unknown_scale_leaves_colorbar_unlabeled(self, monkeypatch):
        """Regression for #1406: without a known scale the colorbar stays unlabeled."""
        result, labels = self.draw(monkeypatch, expression_scale=None)
        assert labels == [""]
        assert result["expression_scale"] is None

    def test_continuous_colorize_colorbar_is_not_labeled(self, monkeypatch):
        """Regression for #1406: a continuous colorize_by column is not expression, so its colorbar gets no scale."""
        _, labels = self.draw(monkeypatch, expression_scale=self.LOG2_SCALE, colorize_by="score")
        assert labels == ["log2", ""]

    def test_plot_by_group_colorbars_name_scale(self, monkeypatch):
        """Regression for #1406: every expression panel of a split-by-group plot names the scale."""
        _, labels = self.draw(monkeypatch, expression_scale=self.LOG2_SCALE, colorize_by="cluster", plot_by_group="cluster")
        assert labels == ["log2", "log2", "log2"]

    @pytest.mark.parametrize("resource, route, body", [
        ("TSNEData", "/plot/<dataset_id>/tsne", {"gene_symbol": "G1"}),
        ("MGTSNEData", "/plot/<dataset_id>/mg_tsne", {"gene_symbols": ["G1", "G2"]}),
    ])
    def test_routes_pass_scale_to_the_figure(self, monkeypatch, resource, route, body):
        """Regression for #1406: both tSNE routes hand the looked-up scale to the figure."""
        received = {}
        monkeypatch.setattr(tsne_data, "validate_args", lambda *a, **k: {
            "success": 1, "adata": None, "ana": None, "expression_scale": self.LOG2_SCALE,
        })
        monkeypatch.setattr(tsne_data, "generate_tsne_figure",
                            lambda *a, **k: received.update(k) or {"success": 1, "message": ""})
        client = make_client(getattr(tsne_data, resource), route)
        ok_json(client.post(route.replace("<dataset_id>", "DS1"), json=body))
        assert received.get("expression_scale") == self.LOG2_SCALE


# ---------------------------------------------------------------- #1431: reductions named by Seurat

class TestIssue1431NamedReductions:
    """
    RDS uploads keep Seurat's reduction names in obsm ("umap", "umap_Astrocytes") and copy their
    coordinates to obs. Static plots must draw the axes the user chose, whatever obsm already holds.
    """

    UMAP = np.array([[0.0, 0.0], [1.0, 2.0], [2.0, 1.0], [3.0, 3.0]])
    ASTROCYTES = np.array([[10.0, 40.0], [20.0, 10.0], [30.0, 30.0], [45.0, 20.0]])
    # A UMAP computed in the workbench, so it belongs to a saved analysis
    COMPUTED = np.array([[-5.0, -8.0], [-6.0, -5.0], [-7.0, -7.0], [-9.0, -6.0]])

    def build_adata(self):
        obs = pd.DataFrame(index=[f"cell{i}" for i in range(4)])
        obsm = {"umap": self.UMAP, "umap_Astrocytes": self.ASTROCYTES}
        for name, coords in obsm.items():
            obs[f"{name}_1"], obs[f"{name}_2"] = coords.T
        var = pd.DataFrame({"gene_symbol": ["G1"]}, index=["ENSG1"])
        X = np.array([[1], [2], [3], [4]], dtype=np.float32)
        return anndata.AnnData(X=X, obs=obs, var=var, obsm={name: c.copy() for name, c in obsm.items()})

    def drawn_points(self, monkeypatch, adata, x_axis, y_axis, analysis_id="DS1", **kwargs):
        """Draw a static UMAP with the real scanpy plot and return its points, sorted by x."""
        from matplotlib.collections import PathCollection

        real_embedding = tsne_data.sc.pl.embedding
        captured = {}

        def keep_figure(adata, **kw):
            captured["fig"] = real_embedding(adata, **kw)
            return captured["fig"]

        monkeypatch.setattr(tsne_data.sc.pl, "embedding", keep_figure)
        ana = types.SimpleNamespace(dataset_id="DS1", id=analysis_id, dataset_path="/nonexistent/DS1.h5ad")
        result = tsne_data.generate_tsne_figure(adata, ana, ["G1"], "umap_static", x_axis, y_axis, **kwargs)
        assert result["success"] == 1, result["message"]
        panel = next(a for a in captured["fig"].get_axes() if a.get_title() == "G1")
        points = next(c for c in panel.collections if isinstance(c, PathCollection)).get_offsets()
        return self.by_x(np.asarray(points))

    @staticmethod
    def by_x(points):
        return points[points[:, 0].argsort()]

    @pytest.mark.parametrize("analysis_id", ["DS1", "A1"], ids=["primary", "saved-analysis"])
    def test_chosen_reduction_is_drawn(self, monkeypatch, analysis_id):
        """Regression for #1431: choosing umap_Astrocytes drew the coordinates of umap, under umap_Astrocytes labels."""
        adata = self.build_adata()
        if analysis_id == "A1":
            adata.obsm["X_umap"] = self.COMPUTED.copy()
        points = self.drawn_points(
            monkeypatch, adata, "umap_Astrocytes_1", "umap_Astrocytes_2", analysis_id=analysis_id
        )
        np.testing.assert_allclose(points, self.by_x(self.ASTROCYTES))

    def test_flip_x_mirrors_the_plot(self, monkeypatch):
        """Regression for #1431: flipping an axis did nothing when obsm had a reduction named umap."""
        points = self.drawn_points(monkeypatch, self.build_adata(), "umap_1", "umap_2", flip_x=True)
        np.testing.assert_allclose(points, self.by_x(self.UMAP * [-1, 1]))

    def test_saved_analysis_draws_its_own_umap(self, monkeypatch):
        """Regression for #1431: a saved analysis's computed UMAP (X_umap) was replaced by the uploaded umap."""
        adata = self.build_adata()
        adata.obsm["X_umap"] = self.COMPUTED.copy()
        points = self.drawn_points(monkeypatch, adata, "X_umap_1", "X_umap_2", analysis_id="A1")
        np.testing.assert_allclose(points, self.by_x(self.COMPUTED))


# ---------------------------------------------------------------- #1406: expression scale on multigene plots

class TestIssue1406MultigeneExpressionScale:
    """Multigene expression plots name the scale after the title ("Expression (log2)"), and report it."""

    NATURAL, LOG2, LOG10 = mf.LOG_TRANSFORMATIONS[1:]
    LOGGED = [(NATURAL, "e", "natural log"), (LOG2, "2", "log2"), (LOG10, "10", "log10")]
    APPLIED_LOG2 = {"log_base": "2", "label": "log2", "source": "applied"}

    @pytest.fixture
    def plot(self, mg_plotly_data, monkeypatch):
        """Returns a function that plots a dataset with the given stored log_transformation."""
        def run(stored, dataset_id="DS1", projection=False, **body):
            dataset = types.SimpleNamespace(id=dataset_id, dtype="single-cell-rnaseq", log_transformation=stored)
            monkeypatch.setattr(mg_plotly_data.geardb, "get_dataset_by_id", lambda *a, **k: dataset)
            monkeypatch.setattr(mg_plotly_data, "get_adata_from_analysis", lambda *a, **k: build_mg_adata())
            if projection:
                monkeypatch.setattr(mg_plotly_data, "create_projection_adata", lambda adata, *a, **k: adata)
                body["projection_id"] = "P1"
            client = make_client(mg_plotly_data.MGPlotlyData, "/plot/<dataset_id>/mg_plotly")
            result = ok_json(client.post(f"/plot/{dataset_id}/mg_plotly", json={
                "gene_symbols": ["G1", "G2"], "plot_type": "heatmap", "primary_col": "cluster", **body}))
            assert result["success"] == 1, result["message"]
            return result
        return run

    colorbar_title = staticmethod(TestIssue1385MultigeneStoredLogTransformation.colorbar_title)

    @staticmethod
    def violin_y_titles(result):
        layout = result["plot_json"]["layout"]
        axis_titles = [axis["title"]["text"] for key, axis in layout.items()
                       if key.startswith("yaxis") and axis.get("title", {}).get("text")]
        rotated = [a["text"] for a in layout.get("annotations", []) if a.get("textangle") == -90]
        return axis_titles + rotated

    @pytest.mark.parametrize("stored, log_base, label", LOGGED)
    def test_logged_dataset_labels_and_reports_stored_scale(self, plot, stored, log_base, label):
        """Regression for #1406: heatmap title and colorbar name the stored scale, and the response reports it."""
        result = plot(stored)
        assert result["plot_json"]["layout"]["title"]["text"] == f"Gene Expression ({label})"
        assert self.colorbar_title(result, "heatmap") == f"Expr. ({label})"
        assert result["expression_scale"] == {"log_base": log_base, "label": label, "source": "stored"}

    @pytest.mark.parametrize("stored", [None, "No Transformation"])
    def test_unlogged_or_unknown_reports_applied_log2(self, plot, stored):
        """Regression for #1406: unlogged data are log2(x+1)-transformed by the plot, so the scale is an applied log2."""
        result = plot(stored)
        assert self.colorbar_title(result, "heatmap") == "Expr. (log2)"
        assert result["expression_scale"] == self.APPLIED_LOG2

    @pytest.mark.parametrize("stored, _log_base, label", LOGGED)
    def test_dotplot_colorbar_names_scale(self, plot, stored, _log_base, label):
        """Regression for #1406: the dot plot colorbar puts the scale after "Mean Expression"."""
        result = plot(stored, plot_type="dotplot")
        assert self.colorbar_title(result, "scatter") == f"Mean Expression ({label})"

    @pytest.mark.parametrize("stored, _log_base, label", LOGGED)
    def test_violin_y_title_names_scale(self, plot, stored, _log_base, label):
        """Regression for #1406: the violin plot's expression axis puts the scale after "Expression"."""
        result = plot(stored, plot_type="mg_violin")
        assert self.violin_y_titles(result) == [f"Expression ({label})"]

    def test_listed_log10_dataset_reports_stored_log10(self, plot):
        """Regression for #1406: a dataset on the old log10 list with no stored value is labeled log10, as stored."""
        result = plot(None, dataset_id=LISTED_LOG10_DATASET)
        assert self.colorbar_title(result, "heatmap") == "Expr. (log10)"
        assert result["expression_scale"] == {"log_base": "10", "label": "log10", "source": "stored"}

    def test_projection_has_no_scale(self, plot):
        """Regression for #1406: projected pattern weights are not expression, so they get no scale."""
        result = plot(self.LOG2, projection=True)
        assert self.colorbar_title(result, "heatmap") == "Expr."
        assert result["expression_scale"] is None


# ---------------------------------------------------------------- #1406: expression scale on SVG plots

class TestIssue1406SvgExpressionScale:
    """The SVG endpoint reports the scale of its expression values, for the color legend's title."""

    LOG2 = mf.LOG_TRANSFORMATIONS[2]

    def get(self, tmp_path, monkeypatch, stored, projection=False):
        h5_path = tmp_path / "DS1.h5ad"
        obs = pd.DataFrame({"cell_type": pd.Categorical(["a", "a", "b"])}, index=["t1", "t2", "t3"])
        var = pd.DataFrame({"gene_symbol": ["G1", "G2"]}, index=["E1", "E2"])
        X = np.array([[1, 10], [3, 20], [5, 30]], dtype=np.float32)
        anndata.AnnData(X=X, obs=obs, var=var).write_h5ad(h5_path)

        dataset = types.SimpleNamespace(id="DS1", log_transformation=stored, get_file_path=lambda: str(h5_path))
        monkeypatch.setattr(svg_data.geardb, "get_dataset_by_id", lambda *a, **k: dataset)
        query = "gene=G1"
        if projection:
            monkeypatch.setattr(svg_data, "create_projection_adata", lambda adata, *a, **k: adata)
            query += "&projection_id=P1"
        client = make_client(svg_data.SvgData, "/plot/<dataset_id>/svg")
        result = ok_json(client.get(f"/plot/DS1/svg?{query}"))
        assert result["success"] == 1, result["message"]
        return result

    def test_logged_dataset_reports_stored_scale(self, tmp_path, monkeypatch):
        """Regression for #1406: an SVG of a logged dataset reports its stored scale for the legend."""
        result = self.get(tmp_path, monkeypatch, self.LOG2)
        assert result["expression_scale"] == {"log_base": "2", "label": "log2", "source": "stored"}

    @pytest.mark.parametrize("stored", ["No Transformation", None])
    def test_unlogged_or_unknown_reports_no_scale(self, tmp_path, monkeypatch, stored):
        """Regression for #1406: raw and not-yet-backfilled datasets report no scale."""
        assert self.get(tmp_path, monkeypatch, stored)["expression_scale"] is None

    def test_projection_reports_no_scale(self, tmp_path, monkeypatch):
        """Regression for #1406: projected pattern weights are not expression, so they have no scale."""
        assert self.get(tmp_path, monkeypatch, self.LOG2, projection=True)["expression_scale"] is None



def _gosling_spec(monkeypatch, tracks, **params):
    """
    Calls GET /plot/<dataset_id>/gosling with the given hub tracks (dicts, as the hub parser returns them)
    and returns the parsed spec. The hub fetch, gene lookup and chromosome sizes are stubbed out.
    """
    import json

    pytest.importorskip("gosling")
    from resources import gosling_spec

    monkeypatch.setattr(gosling_spec.geardb, "get_dataset_by_id", lambda **kwargs: object())
    monkeypatch.setattr(gosling_spec, "_fetch_tracks_from_hub", lambda hub_url, assembly: tracks)
    monkeypatch.setattr(gosling_spec, "get_gene_info", lambda gene, assembly: ("mm10.chr7:100000-200000", "Pou4f3"))
    monkeypatch.setattr(gosling_spec, "build_assembly_array", lambda assembly: [["chr1", 1000000], ["chr7", 145441459]])

    client = make_client(gosling_spec.GoslingSpec, "/plot/<dataset_id>/gosling")
    query = {"gene": "Pou4f3", "assembly": "mm10", "hub_url": "https://gear.example.org/hub.txt", **params}
    resp = client.get("/plot/DS1/gosling", query_string=query)
    assert resp.status_code == 200, resp.get_json()
    return json.loads(resp.get_json()["spec"])


def _find_spec_node(node, node_id):
    """Returns the spec node (track or view) with the given id, searching depth-first, or None."""
    if isinstance(node, dict):
        if node.get("id") == node_id:
            return node
        node = list(node.values())
    if isinstance(node, list):
        for child in node:
            found = _find_spec_node(child, node_id)
            if found is not None:
                return found
    return None


class TestGoslingVcfTrackFields:
    """VCF tracks in the Gosling spec must use the fields gosling.js reads from VCF data."""

    # Fields gosling.js produces for VCF data. There is no "position" or "value" field.
    VCF_FIELDS = {"POS", "POSEND", "REF", "ALT", "QUAL", "MUTTYPE", "DISTPREV", "DISTPREVLOGE"}

    VCF_TRACK = {
        "track": "variants",
        "type": "vcfTabix",
        "bigDataUrl": "https://gear.example.org/tracks/variants.vcf.gz",
        "shortLabel": "Variants",
        "color": "rgb(18,52,86)",
        "visibility": "dense",
    }

    def _vcf_track(self, monkeypatch):
        spec = _gosling_spec(monkeypatch, [self.VCF_TRACK])
        track = _find_spec_node(spec, "left-track-variants")
        assert track is not None, "the VCF track is missing from the spec"
        return track

    def test_vcf_track_encodes_fields_from_vcf_data(self, monkeypatch):
        """The VCF track plots POS on x with no y channel, one row of points."""
        track = self._vcf_track(monkeypatch)
        assert track["mark"] == "point"
        assert track["x"] == {"field": "POS", "type": "genomic", "axis": "none"}
        assert "y" not in track

    def test_vcf_track_keeps_hub_colour_and_shows_variant_tooltip(self, monkeypatch):
        """The VCF track keeps the hub colour and its tooltip shows POS, REF, ALT and MUTTYPE."""
        track = self._vcf_track(monkeypatch)
        assert track["color"] == {"value": "rgb(18,52,86)"}
        assert [tip["field"] for tip in track.get("tooltip", [])] == ["POS", "REF", "ALT", "MUTTYPE"]
        for tip in track["tooltip"]:
            assert tip["field"] in self.VCF_FIELDS


class TestGoslingMultiWigSkippedMembers:
    """A multiWig member whose URL fails validation is left out of the overlay instead of breaking the spec."""

    GOOD_URL = "https://gear.example.org/tracks/{}.bw"
    BAD_URL = "https://gear.example.org/tracks/{}.txt"  # fails the BigWig extension check

    def _hub_tracks(self, *urls):
        """A multiWig container named "replicates" whose members rep0, rep1, ... use the given URLs."""
        tracks = [{"track": "replicates", "container": "multiWig", "shortLabel": "Replicates", "visibility": "dense"}]
        for i, url in enumerate(urls):
            tracks.append({
                "track": f"rep{i}",
                "parent": "replicates",
                "type": "bigWig",
                "bigDataUrl": url.format(f"rep{i}"),
                "shortLabel": f"Replicate {i}",
            })
        return tracks

    def test_overlay_keeps_valid_members_when_one_is_skipped(self, monkeypatch):
        """A multiWig with one bad member URL renders the other members."""
        spec = _gosling_spec(monkeypatch, self._hub_tracks(self.GOOD_URL, self.BAD_URL, self.GOOD_URL))
        tracks = _find_spec_node(spec, "left-view-replicates")["tracks"]
        assert [t["id"] for t in tracks] == ["left-track-rep0", "left-track-rep2"]

    def test_first_remaining_member_keeps_its_y_axis(self, monkeypatch):
        """When the first member is skipped, the first rendered member still shows the y axis."""
        spec = _gosling_spec(monkeypatch, self._hub_tracks(self.BAD_URL, self.GOOD_URL, self.GOOD_URL))
        tracks = _find_spec_node(spec, "left-view-replicates")["tracks"]
        assert [t["id"] for t in tracks] == ["left-track-rep1", "left-track-rep2"]
        assert tracks[0]["y"]["axis"] == "right"
        assert tracks[1]["y"]["axis"] == "none"

    def test_multiwig_with_no_valid_members_is_dropped(self, monkeypatch):
        """A multiWig whose members all fail validation is left out, and the rest of the spec still renders."""
        spec = _gosling_spec(monkeypatch, self._hub_tracks(self.BAD_URL, self.BAD_URL))
        assert _find_spec_node(spec, "left-view-replicates") is None
        assert _find_spec_node(spec, "left-annotation") is not None


class TestGoslingLegacyLocalGosUrl:
    """Hubs uploaded before the gos_url fix hold a local file path in gos_url; the spec still finds the file."""

    HUB_URL = "https://gear.example.org/tracks/DS1/hub.txt"

    BED_TRACK = {
        "track": "peaks",
        "type": "bigBed",
        "bigDataUrl": "https://gear.example.org/tracks/DS1/peaks.bb",
        # What the old upload pipeline wrote: the BED file's path in the upload staging folder
        "gos_url": "/var/www/uploads/files/session123/share456/peaks.bed.gz",
        "shortLabel": "Peaks",
        "color": "rgb(18,52,86)",
        "visibility": "dense",
    }

    def test_local_gos_url_is_rebuilt_from_the_hub_folder(self, monkeypatch):
        """A non-http gos_url is replaced by the hub folder URL plus the file name, so the BED track is drawn."""
        spec = _gosling_spec(monkeypatch, [self.BED_TRACK], hub_url=self.HUB_URL)
        track = _find_spec_node(spec, "left-track-peaks")
        assert track is not None, "the BED track was skipped"
        assert track["data"]["url"] == "https://gear.example.org/tracks/DS1/peaks.bed.gz"
        assert track["data"]["indexUrl"] == "https://gear.example.org/tracks/DS1/peaks.bed.gz.tbi"

    def test_http_gos_url_is_left_alone(self, monkeypatch):
        """A gos_url that is already a URL (e.g. a HiGlass tileset or a fixed upload) is used as written."""
        track_dict = {**self.BED_TRACK, "gos_url": "https://cdn.example.org/beds/peaks.bed.gz"}
        spec = _gosling_spec(monkeypatch, [track_dict], hub_url=self.HUB_URL)
        track = _find_spec_node(spec, "left-track-peaks")
        assert track["data"]["url"] == "https://cdn.example.org/beds/peaks.bed.gz"
