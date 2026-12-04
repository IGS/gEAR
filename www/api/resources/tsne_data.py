"""
tsne_data.py - Render static embedding (tSNE/UMAP/PCA) plots of gene expression.

Serves /plot/<dataset_id>/tsne (single gene) and /plot/<dataset_id>/mg_tsne
(multigene) in www/api/api.py.
"""

import base64
import io
import os
import re
from copy import copy
from math import ceil, floor
from pathlib import Path

import geardb
import matplotlib as mpl
import matplotlib.cm as cm
import scipy.sparse

mpl.use("Agg")  # Prevents the need for a display when plotting, also thread-safe
import typing

import matplotlib.colors as mcolors
from matplotlib.collections import PathCollection
import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc
import seaborn as sns
from flask import request
from flask_restful import Resource, inputs, reqparse
from gear import plot_types
from gear.analysis import SpatialAnalysis, get_analysis
from gear.colorblind import CONTINUOUS_CMAP, categorical_colors
from gear.expression_scale import expression_scale as get_expression_scale
from gear.plotting import PlotError

if typing.TYPE_CHECKING:
    # This allows type-checkers to resolve types without importing the actual modules at runtime.
    # To avoid having runtime errors, enclose the typing in quotes (AKA forward-reference)
    import pandas as pd
    from anndata import AnnData
    from gear.analysis import Analysis
    from matplotlib.artist import Artist
    from matplotlib.axes import Axes
    from matplotlib.colors import Colormap
    from matplotlib.figure import Figure

from .common import clip_expression_values, create_projection_adata, parse_color_bounds

sc.settings.verbosity = 0

# Apply seaborn theme to matplotlib plots, and change background to white
sns.set_theme()
sns.set_style("white")

COLOR_HEX_PTRN = r"^#(?:[0-9a-fA-F]{3}){1,2}$"

# Colormap for the gene expression panels when the request does not choose one
DEFAULT_EXPRESSION_PALETTE = "YlOrRd"

# Colormap for a continuous colorize_by panel, so it does not look like gene expression (issue #1091).
# Viridis is colorblind-safe and distinct from the colorblind expression scale (cividis_r).
ANNOTATION_CMAP = "viridis"
ANNOTATION_CMAP_FALLBACK = "plasma"  # used when the expression palette is already viridis

# Max number of legend items per column allowed in vertical legend
NUM_LEGENDS_PER_COL = 16

# Figure sizing (issue #1358). The reference layout is the most common scanpy display:
# 1 row x 2 panels (expression + cell annotation) with a legend on the right, shown in a
# 12-column tile on an HD (1920x1080) desktop, where the image is capped at 360px tall.
# REFERENCE_FIGURE_ASPECT is the whole-image width/height that fills that tile.
REFERENCE_FIGURE_ASPECT = 4.0
# Per-panel width/height limits, so panels do not become very flat or very tall
# when the grid has many more columns than rows (or the reverse).
PANEL_ASPECT_MIN = 1.0
PANEL_ASPECT_MAX = 2.0

parser = reqparse.RequestParser(bundle_errors=True)

# Common for both MGTSNEData and TSNEData
# NOTE: By default the parser assumes the location is coming from "values", which breaks lists, so we set the location to "json" explicitly for that.
parser.add_argument("plot_type", type=str, default="tsne_static")
parser.add_argument("analysis", type=dict, default=None, location="json")
parser.add_argument("colorize_legend_by", type=str, default=None)
parser.add_argument(
    "max_columns", type=int, default=None
)  # Max number of columns before plotting to a new row
parser.add_argument("expression_palette", type=str, default=DEFAULT_EXPRESSION_PALETTE)
parser.add_argument("reverse_palette", type=inputs.boolean, default=False, location="json")
parser.add_argument("colors", type=dict, default={}, location="json")
parser.add_argument("order", type=dict, default={}, location="json")
parser.add_argument(
    "x_axis", type=str, default="tSNE_1"
)  # Add here in case old tSNE plotly configs are missing axes data
parser.add_argument("y_axis", type=str, default="tSNE_2")
parser.add_argument("flip_x", type=inputs.boolean, default=False, location="json")
parser.add_argument("flip_y", type=inputs.boolean, default=False, location="json")
parser.add_argument("horizontal_legend", type=inputs.boolean, default=False, location="json")
parser.add_argument("marker_size", type=inputs.positive, default=None)
parser.add_argument("center_around_median", type=inputs.boolean, default=False, location="json")
# Validated by parse_color_bounds, so a bad value gets a clear message instead of a 400
parser.add_argument('vmax', type=str, default=None)
parser.add_argument('vmin', type=str, default=None)
parser.add_argument("make_zero_gray", type=inputs.boolean, default=True, location="json")  # Keep with old plot styles
parser.add_argument("enforce_equal_aspect", type=inputs.boolean, default=False, location="json")
parser.add_argument("obs_filters", type=dict, default={}, location="json")  # dict of lists
parser.add_argument(
    "projection_id", type=str, default=None
)  # projection id of csv output
parser.add_argument("expression_min_clip", type=float, default=None)
parser.add_argument("colorblind_mode", type=inputs.boolean, default=False, location="json")
parser.add_argument("high_dpi", type=inputs.boolean, default=False, location="json")

single_gene_parser = parser.copy()
single_gene_parser.add_argument("gene_symbol", type=str, default=None)
single_gene_parser.add_argument(
    "plot_by_group", type=str, default=None
)  # If true, plot by group
single_gene_parser.add_argument(
    "hide_group_nonmembers", type=inputs.boolean, default=False, location="json"
)  # If true, hide data points not belonging to the group
single_gene_parser.add_argument(
    "skip_gene_plot", type=inputs.boolean, default=False, location="json"
)  # If true, skip the gene expression plot
single_gene_parser.add_argument(
    "two_way_palette", type=inputs.boolean, default=False, location="json"
)  # If true, data extremes are in the forefront

multi_gene_parser = parser.copy()
multi_gene_parser.add_argument("gene_symbols", type=str, action="append", default=[], location="json")


def annotation_colormap(expression_palette: str) -> str:
    """
    Choose the colormap for a continuous colorize_by panel, making sure it differs from the expression palette.

    Args:
        expression_palette (str): Name of the colormap used for the gene expression panels.

    Returns:
        str: Name of the colormap to use for the colorize_by panel.
    """
    if expression_palette.startswith(ANNOTATION_CMAP):
        return ANNOTATION_CMAP_FALLBACK
    return ANNOTATION_CMAP


def apply_annotation_colormap(axes: list["Axes"], cmap_name: str, na_color: str) -> None:
    """
    Recolor the continuous colorize_by panel (the last plot panel) with its own colormap.

    scanpy's embedding plot applies one colormap to every continuous panel, so the colormap is swapped
    on the panel's scatter afterwards. The panel's colorbar follows the scatter and updates automatically.

    Args:
        axes (list[Axes]): All axes of the figure, including colorbar axes.
        cmap_name (str): Name of the colormap to apply.
        na_color (str): Color for missing values, as passed to scanpy.

    Returns:
        None
    """
    plot_axes = [a for a in axes if a.get_label() != "<colorbar>"]
    if not plot_axes:
        return
    cmap = copy(mpl.colormaps[cmap_name])
    cmap.set_bad(na_color)  # scanpy does the same for its colormap
    for collection in plot_axes[-1].collections:
        if isinstance(collection, PathCollection):
            collection.set_cmap(cmap)


def calculate_num_legend_cols(group_len: int) -> int:
    """
    Calculates the number of columns needed to display legend items, given the total number of groups.

    Args:
        group_len (int): The total number of legend groups/items to display.

    Returns:
        int: The number of columns required to display all legend items, based on the maximum number of legends per column.
    """
    return ceil(group_len / NUM_LEGENDS_PER_COL)


def compute_panel_figsize(
    num_plots_wide: int, num_plots_high: int, num_panels: int, data_aspect: float | None = None
) -> tuple[float, float]:
    """
    Computes the figsize to pass to scanpy for an embedding plot.

    When there is more than one panel, scanpy treats figsize as the size of each panel, and
    builds a figure of about (cols * width * (1 + wspace)) x (rows * height). The panel aspect is
    chosen so the whole figure matches REFERENCE_FIGURE_ASPECT, then clamped so that panels stay
    within PANEL_ASPECT_MIN..PANEL_ASPECT_MAX. A single panel is the whole figure and stays square.

    If `data_aspect` is given (the embedding's x range / y range, used when equal axis scaling is
    enforced), panels take that shape instead, clamped to the same limits. Then the embedding
    mostly fills each panel instead of leaving empty space beside or above it.

    Args:
        num_plots_wide (int): Number of panel columns.
        num_plots_high (int): Number of panel rows.
        num_panels (int): Total number of panels.
        data_aspect (float | None): Width/height of the embedding's data range, or None.

    Returns:
        tuple[float, float]: (width, height) in inches for one panel.
    """
    # Give subplots with more columns a bit more breathing room
    width = 10 if num_plots_wide < 5 else 15

    if data_aspect is not None:
        panel_aspect = data_aspect
    elif num_panels <= 1:
        return (width, width)
    else:
        wspace = 0.75 / width + 0.02  # scanpy's default spacing between panels
        panel_aspect = REFERENCE_FIGURE_ASPECT * num_plots_high / (num_plots_wide * (1 + wspace))

    panel_aspect = min(PANEL_ASPECT_MAX, max(PANEL_ASPECT_MIN, panel_aspect))
    return (width, width / panel_aspect)


def embedding_data_aspect(coords: "np.ndarray") -> float | None:
    """
    Returns the width/height of an embedding's data range, or None if it cannot be computed.

    Args:
        coords (np.ndarray): An (n_cells, >=2) array of embedding coordinates.

    Returns:
        float | None: (max x - min x) / (max y - min y), or None for empty, non-finite or flat data.
    """
    coords = np.asarray(coords, dtype=float)
    if coords.ndim != 2 or coords.shape[1] < 2:
        return None
    xy = coords[:, :2]
    xy = xy[np.isfinite(xy).all(axis=1)]  # cells without both coordinates are not plotted
    if xy.shape[0] == 0:
        return None
    x_range, y_range = np.ptp(xy, axis=0)
    if x_range <= 0 or y_range <= 0:
        return None
    return float(x_range / y_range)


def fit_legend_columns(fig: "Figure", ax: "Axes", num_items: int, num_cols: int) -> int:
    """
    Returns the number of columns a right-side legend needs so that it is no taller than its axes.

    A legend taller than its axes hangs below the plot. That adds whitespace under the image, and
    constrained layout may also flatten the panels to make room for it. The legend must already be
    on `ax` with `num_cols` columns.

    Args:
        fig (Figure): The figure containing the axes.
        ax (Axes): The axes the legend is attached to.
        num_items (int): Number of legend entries.
        num_cols (int): Number of columns the legend currently has.

    Returns:
        int: `num_cols` if the legend already fits, otherwise the number of columns needed to fit.
    """
    legend = ax.get_legend()
    if legend is None or num_items == 0:
        return num_cols

    # Measure the axes as if the legend took no room, then run the layout without rendering pixels
    legend.set_in_layout(False)
    fig.draw_without_rendering()
    renderer = fig.canvas.get_renderer()
    axes_height = ax.get_window_extent(renderer).height
    legend_height = legend.get_window_extent(renderer).height
    legend.set_in_layout(True)

    if legend_height <= axes_height:
        return num_cols

    num_rows = ceil(num_items / num_cols)
    rows_that_fit = max(1, floor(num_rows * axes_height / legend_height))
    return ceil(num_items / rows_that_fit)


def create_bluered_colorscale() -> None:
    """
    Creates and registers a custom blue-to-red linear colormap and its reversed version with Matplotlib.

    This function defines a linear segmented colormap that transitions from blue to red, as well as its reversed version (red to blue). Both colormaps are registered with Matplotlib under the names "bluered" and "bluered_r", respectively, making them available for use in subsequent plotting operations.

    Returns:
        None
    """
    bluered = mcolors.LinearSegmentedColormap.from_list(
        "bluered", [(0, "blue"), (1, "red")]
    )
    bluered_r = bluered.reversed()

    # register the color map with matplotlib
    register_colormap("bluered", bluered)
    register_colormap("bluered_r", bluered_r)


def create_colorscale_with_zero_gray(colorscale: str) -> mcolors.ListedColormap:
    """
    Create a custom colormap based on a predefined colorscale, replacing the color for the lowest value (0.0) with gray.

    Args:
        colorscale (str): The name of a predefined matplotlib colormap.

    Returns:
        matplotlib.colors.ListedColormap: A new colormap identical to the input, except the color at the 0.0 level is gray.

    Example:
        >>> cmap = create_colorscale_with_zero_gray('viridis')
    """

    # Create custom colorscale with gray at the 0.0 level
    # Src: https://matplotlib.org/tutorials/colors/colormap-manipulation.html
    cmap = plt.get_cmap(colorscale, 256)
    newcolors = cmap(
        np.linspace(0, 1, 256)
    )  # split colormap into 256 parts over 0:1 range
    gray = np.array([192 / 256, 192 / 256, 192 / 256, 1])
    newcolors[0, :] = gray
    return mcolors.ListedColormap(newcolors)


def create_bublrd_colorscale() -> None:
    """
    Creates and registers a custom diverging colormap named 'bublrd' and its reversed version 'bublrd_r'.

    The colormap transitions through a sequence of colors: light blue, blue, dark blue, black, dark red, red, and light coral,
    mapped to specific normalized positions. Both the standard and reversed colormaps are registered for later use.

    Returns:
        None
    """
    nodes = [0.0, 0.25, 0.4, 0.5, 0.6, 0.75, 1.0]
    colors = ["lightblue", "blue", "darkblue", "black", "darkred", "red", "lightcoral"]
    register_colormap(
        "bublrd",
        mcolors.LinearSegmentedColormap.from_list("bublrd", list(zip(nodes, colors))),
    )
    register_colormap(
        "bublrd_r",
        mcolors.LinearSegmentedColormap.from_list(
            "bublrd_r", list(zip(nodes, colors[::-1]))
        ),
    )


def create_projection_colorscale() -> None:
    """
    Creates and registers two custom diverging colormaps, 'multicolor_diverging' and its reversed version 'multicolor_diverging_r',
    using a specified sequence of colors and node positions. The colormaps are registered for later use in visualizations.

    References:
        - https://matplotlib.org/stable/tutorials/colors/colormap-manipulation.html#directly-creating-a-segmented-colormap-from-a-list

    Returns:
        None
    """
    # Src: https://matplotlib.org/stable/tutorials/colors/colormap-manipulation.html#directly-creating-a-segmented-colormap-from-a-list
    nodes = [0.0, 0.12, 0.25, 0.38, 0.5, 0.62, 0.75, 0.88, 1.0]
    colors = [
        "violet",
        "blue",
        "indigo",
        "darkblue",
        "black",
        "darkred",
        "red",
        "orange",
        "yellow",
    ]
    # create a colormap with the name "multicolor_diverging"
    register_colormap(
        "multicolor_diverging",
        mcolors.LinearSegmentedColormap.from_list(
            "multicolor_diverging", list(zip(nodes, colors))
        ),
    )
    # create a colormap with the name "multicolor_diverging_r"
    register_colormap(
        "multicolor_diverging_r",
        mcolors.LinearSegmentedColormap.from_list(
            "multicolor_diverging_r", list(zip(nodes, colors[::-1]))
        ),
    )


def create_two_way_sorting(adata: "AnnData", gene_symbol: str) -> "AnnData":
    """
    Sorts the data in `adata` based on the absolute difference between the median value of `gene_symbol` and the values in `adata`.

    Parameters:
        adata (AnnData): Annotated data matrix.
        gene_symbol (str): Symbol of the gene to sort by.

    Returns:
        AnnData: Sorted data matrix.
    """

    adata_subset = adata[:, gene_symbol]

    x_dense = adata_subset.X.toarray().squeeze()    # type: ignore
    median = np.median(x_dense)
    sort_order = np.argsort(np.abs(median - x_dense))
    ordered_obs = adata.obs.iloc[sort_order].index
    return adata[ordered_obs, :]  # type: ignore


def is_categorical(series: "pd.Series") -> bool:
    """
    Check if a pandas Series has a categorical data type.

    Args:
        series (pandas.Series): The Series to check.

    Returns:
        bool: True if the Series has a 'category' dtype, False otherwise.
    """
    return series.dtype.name == "category"


def sort_legend(
    ax: "Axes", sort_order: list[str], num_cols: int, horizontal_legend: bool = False
) -> tuple[list["Artist"], list[str]]:
    """
    Sorts and arranges the legend entries of a Matplotlib figure according to a specified order and layout.

    Args:
        ax (Axes): The Matplotlib Axes object containing the legend to be sorted.
        sort_order (list[str]): A list of label names specifying the desired order of legend entries.
        num_cols (int): The number of columns to arrange the legend entries into if horizontal_legend is True.
        horizontal_legend (bool, optional): If True, arranges the legend entries horizontally across the specified number of columns. Defaults to False.

    Returns:
        tuple[list[Line2D], list[str]]: A tuple containing two lists:
            - The sorted legend handles.
            - The sorted legend labels.

    Notes:
        - When horizontal_legend is True, the function arranges the legend entries to read left-to-right across rows.
        - Handles cases where the number of legend entries is not evenly divisible by num_cols.
    """
    handles, labels = ax.get_legend_handles_labels()
    try:
        new_handles = [handles[idx] for idx, name in enumerate(sort_order)]
        new_labels = [labels[idx] for idx, name in enumerate(sort_order)]
    except Exception as e:
        # Occasionally this fails, so just return the original handles/labels
        print("Error sorting legend: {}".format(e))
        print("Handles: {}, Labels: {}, Sort order: {}".format(handles, labels, sort_order))
        return (handles, labels)

    # If horizontal legend, we need to sort in a way to have labels read from left to right
    if horizontal_legend:
        leftover_cards = len(new_handles) % num_cols
        num_chunks = int(len(new_handles) / num_cols)

        # If number of groups is less than num_cols, they can just be put on a single line
        if num_chunks == 0:
            return (new_handles, new_labels)

        # Split into relatively equal chumks.
        handles_sublists = np.array_split(np.array(new_handles), num_chunks)
        labels_sublists = np.array_split(np.array(new_labels), num_chunks)

        # Zipping gets weird if there's a remainder so remove those leftover items and add back later
        if leftover_cards:
            handles_leftover = new_handles[-leftover_cards:]
            labels_leftover = new_labels[-leftover_cards:]

            handles_sublists = np.array_split(
                np.array(new_handles[:-leftover_cards]), num_chunks
            )
            labels_sublists = np.array_split(
                np.array(new_labels[:-leftover_cards]), num_chunks
            )

        # Zip numpy arrays, then flatten into a 1D list.  Add leftover cards as well to end
        new_handles = np.column_stack(handles_sublists).flatten().tolist()
        new_labels = np.column_stack(labels_sublists).flatten().tolist()

        # Insert leftover cards back into the list. Start from back to front so indexes are not manipulated.
        for i in reversed(range(leftover_cards)):
            new_handles.insert(num_chunks * (i + 1), handles_leftover[i])
            new_labels.insert(num_chunks * (i + 1), labels_leftover[i])

    return (new_handles, new_labels)


def register_colormap(name: str, cmap: "Colormap") -> None:
    """
    Registers a custom colormap with Matplotlib under the specified name.

    Attempts to register the colormap using the appropriate Matplotlib API,
    handling compatibility between different Matplotlib versions.

    Args:
        name (str): The name to assign to the colormap.
        cmap (str): The colormap object or identifier to register.

    Raises:
        None explicitly, but may propagate exceptions from Matplotlib if registration fails.
    """
    try:
        if name not in mpl.colormaps:
            mpl.colormaps.register(cmap, name=name)
    except AttributeError:
        cm.register_cmap(name, cmap)  # type: ignore


def rename_axes_labels(ax: "Axes", x_axis: str, y_axis: str) -> None:
    """
    Renames the x-axis and y-axis labels of a given matplotlib Axes object.

    Parameters:
        ax (matplotlib.axes.Axes): The axes object whose labels are to be set.
        x_axis (str): The label for the x-axis. If it starts with "X_", the label is not set.
        y_axis (str): The label for the y-axis.

    Returns:
        None
    """
    if not x_axis.startswith("X_"):
        ax.set_xlabel(x_axis)
        ax.set_ylabel(y_axis)


def validate_args(
    dataset_id: str,
    gene_symbol: str | None,
    analysis: dict | None,
    session_id: str,
    projection_id: str | None,
) -> dict:
    """
    Validates and processes arguments required for t-SNE data analysis.

    Parameters:
        max_columns (int or str): The maximum number of columns to use; will be converted to int if provided.
        dataset_id (str): Identifier for the dataset. Required.
        gene_symbol (str or list): Gene symbol or symbols to analyze. Required.
        analysis (dict or None): Analysis identifier or None if not applicable.
        session_id (str): Session identifier.
        projection_id (str or None): Optional projection identifier.

    Returns:
        dict: A dictionary containing:
            - "success" (int): 1 if validation is successful, -1 otherwise.
            - "message" (str): Description of the validation result or error.
            - "adata" (AnnData, optional): The AnnData object if validation is successful.
            - "ana" (object, optional): The analysis object if validation is successful.

    Raises:
        Does not raise exceptions; all errors are caught and returned in the result dictionary.
    """

    if not dataset_id:
        return {"success": -1, "message": "Request needs a dataset id."}

    if not gene_symbol:
        return {"success": -1, "message": "Request needs a gene symbol or symbols."}

    ds = geardb.get_dataset_by_id(dataset_id)
    if not ds:
        return {
            "success": -1,
            'message': "No dataset found with that ID"
        }
    is_spatial = ds.dtype == "spatial"

    try:
        ana = get_analysis(analysis, dataset_id, session_id, is_spatial=is_spatial)
    except Exception:
        import traceback

        traceback.print_exc()
        return {"success": -1, "message": "Analysis for this dataset is unavailable."}

    try:
            args = {}
            if not is_spatial:
                args['backed'] = True
            adata = ana.get_adata(**args)
    except Exception:
        import traceback

        traceback.print_exc()
        return {"success": -1, "message": "Could not create dataset object using analysis."}

    if projection_id:
        try:
            adata = create_projection_adata(adata, dataset_id, projection_id)
        except PlotError as pe:
            return {
                "success": -1,
                "message": str(pe),
            }

    if "gene_symbol" not in adata.var.columns:
        return {"success": -1, "message": "The h5ad is missing the gene_symbol column."}

    return {
        "success": 1,
        "message": "Validation successful.",
        "adata": adata,
        "ana": ana,
        # Projections color by pattern weights, not expression, so they have no expression scale (#1406)
        "expression_scale": None if projection_id else get_expression_scale(ds.log_transformation),
    }


def filter_adata_genes(adata: "AnnData", gene_symbols: list) -> "AnnData":
    """
    Filters the input AnnData object to retain only the specified gene symbols and returns a new AnnData object
    containing the filtered genes and associated observation metadata.

    Parameters:
        adata (AnnData): The input AnnData object containing gene expression data.
        gene_symbols (list): List of gene symbols to filter for.

    Returns:
        AnnData: A new AnnData object containing only the specified genes and their expression data.

    Raises:
        ValueError: If none of the specified gene symbols are found in the dataset.

    Notes:
        - If the input AnnData object is backed, its file handle will be closed after filtering.
        - The returned AnnData object's .X matrix is converted to a dense matrix if it was originally sparse.
    """
    # Filter genes and slice the adata to get a dataframe
    # with expression and its observation metadata
    gene_filter = adata.var.gene_symbol.isin(gene_symbols)
    if not gene_filter.any():
        message = "The searched gene symbols could not be found in the dataset."
        if len(gene_symbols) == 1:
            message = 'The searched gene symbol "{}" could not be found in the dataset.'.format(
                gene_symbols[0]
            )
        raise ValueError(message)

    # Filter genes and slice the adata to get a dataframe
    # with expression and its observation metadata
    try:
        selected = adata[:, gene_filter].to_memory()
    except ValueError:
        # The "try" may fail for projections as it is already in memory
        selected = adata[:, gene_filter]

    # Close adata so that we do not have a stale opened object
    if adata.isbacked:
        adata.file.close()

    # convert adata.X to a dense matrix if it is sparse
    # This prevents potential downstream issues
    if scipy.sparse.issparse(selected.X):
        selected.X = selected.X.toarray() # type: ignore
    else:
        selected.X = np.asarray(selected.X)

    return selected


def validate_analysis_inputs(
    adata: "AnnData", analysis: str | None, dataset_id: str, x_axis: str, y_axis: str
) -> "AnnData":
    """
    Validates and prepares analysis input data for dimensionality reduction visualizations.

    This function checks that the specified x_axis and y_axis columns are present in the provided AnnData object (`adata`)
    and that the required dimensionality reduction results (tSNE, UMAP, PCA) are available in `adata.obsm` as needed.
    If user-provided columns are selected instead of standard analysis columns, it verifies their presence in `adata.obs`
    and populates the corresponding entries in `adata.obsm`.

    Parameters:
        adata (AnnData): The annotated data matrix.
        analysis (str or None): The analysis identifier or None if not specified.
        dataset_id (str): The identifier for the primary dataset.
        x_axis (str): The name of the column to use for the x-axis.
        y_axis (str): The name of the column to use for the y-axis.

    Returns:
        AnnData: The validated and possibly updated AnnData object.

    Raises:
        ValueError: If the required analysis columns are selected but not present in `adata.obsm`,
                    or if user-provided columns are not present in `adata.obs`.
    """
    # Primary dataset - find tSNE_1 and tSNE_2 in obs and build X_tsne
    if analysis is None or analysis in ["null", "undefined", dataset_id]:
        # Valid analysis column names from api/resources/h5ad.py
        analysis_tsne_columns = ["X_tsne_1", "X_tsne_2"]
        analysis_umap_columns = ["X_umap_1", "X_umap_2"]
        analysis_pca_columns = ["X_pca_1", "X_pca_2"]
        # Safety check to ensure analysis was populated in adata.obsm if user selects those data series
        if x_axis in analysis_tsne_columns and y_axis in analysis_tsne_columns:
            if "X_tsne" not in adata.obsm:
                raise ValueError(
                    "Analysis tSNE columns were selected but values not present in adata.obsm"
                )
        elif x_axis in analysis_umap_columns and y_axis in analysis_umap_columns:
            if "X_umap" not in adata.obsm:
                raise ValueError(
                    "Analysis UMAP was selected but values not present in adata.obsm"
                )
        elif x_axis in analysis_pca_columns and y_axis in analysis_pca_columns:
            if "X_pca" not in adata.obsm:
                raise ValueError(
                    "Analysis PCA was selected but values not present in adata.obsm"
                )
        else:
            # If using user-provided columns, perform safety check and create adata.obsm entry
            for ds in [x_axis, y_axis]:
                if ds not in adata.obs:
                    raise ValueError(
                        "Dataseries {} was selected but not present in adata.obs".format(
                            ds
                        )
                    )
            adata.obsm["X_tsne"] = adata.obs[[x_axis, y_axis]].to_numpy()
            adata.obsm["X_umap"] = adata.obs[[x_axis, y_axis]].to_numpy()
            adata.obsm["X_pca"] = adata.obs[[x_axis, y_axis]].to_numpy()

    return adata


def prepare_adata(
    adata: "AnnData",
    flip_x: bool = False,
    flip_y: bool = False,
    order: dict = {},
    filters: dict = {},
) -> "AnnData":
    """
    Prepares an AnnData object by optionally flipping embedding axes, reordering categorical observation columns, and filtering observations.
    Args:
        adata (AnnData): The AnnData object to be prepared.
        flip_x (bool, optional): If True, flip the x-axis (first dimension) of embeddings in `obsm` (e.g., 'X_tsne', 'X_umap', 'X_pca'). Defaults to False.
        flip_y (bool, optional): If True, flip the y-axis (second dimension) of embeddings in `obsm`. Defaults to False.
        order (dict, optional): Dictionary mapping observation column names to a list specifying the desired order of categories. Only applies to categorical columns. Defaults to None.
        filters (dict, optional): Dictionary mapping observation column names to a list of values to retain. Only observations matching these values are kept. Defaults to None.
    Returns:
        AnnData: The modified AnnData object with updated embeddings, reordered categories, and/or filtered observations.
    Raises:
        PlotError: If a saved order or filter names a column that isn't in adata.obs, or a saved order no longer
            matches a column's categories (the dataset changed after the display was curated).
    """
    # Flip x or y axis if requested
    for key in ["X_tsne", "X_umap", "X_pca"]:
        if key in adata.obsm:
            if flip_x:
                adata.obsm[key][:, 0] = -1 * adata.obsm[key][:, 0]  # type: ignore
            if flip_y:
                adata.obsm[key][:, 1] = -1 * adata.obsm[key][:, 1]  # type: ignore

    # Reorder the categorical values in the observation dataframe
    # Currently in UI only "plot_by_group" has reordering capabilities
    if order:
        for key in order.keys():
            if key not in adata.obs:
                raise PlotError(f"Sort order series {key} not found in observation metadata for dataset. Please update curation.")
            col = adata.obs[key]
            try:
                # Some columns might be numeric, therefore
                # we don't want to reorder these
                reordered_col = col.cat.reorder_categories(order[key], ordered=True)
                adata.obs[key] = reordered_col
            except AttributeError:
                pass
            except ValueError:
                # The saved order lists different categories than the dataset now has
                raise PlotError(f"Sort order for series {key} does not match the categories in the dataset. Please update curation.")

    # Filter by obs filters
    if filters:
        for col, values in filters.items():
            if col not in adata.obs:
                raise PlotError(f"Filter series {col} not found in observation metadata for dataset. Please update curation.")
            selected_filter = adata.obs[col].isin(values)
            adata = adata[selected_filter, :]

    return adata


def modify_genes_found_as_obs_columns(
    adata: "AnnData", gene_symbols: list
) -> "AnnData":
    """
    Modifies the AnnData object to ensure that gene symbols found in observation columns are renamed with an '_orig' suffix.

    Parameters:
        adata (AnnData): The annotated data matrix.
        gene_symbols (list): List of gene symbols to check against observation columns.

    Returns:
        AnnData: The modified AnnData object with '_orig' suffix added to observation columns that match gene symbols.
    """
    # If selected name in adata.var is also an observation column append _orig to the column name
    for selected_gene in gene_symbols:
        if selected_gene in adata.obs.columns:
            adata.obs["{}_orig".format(selected_gene)] = adata.obs[selected_gene]
            # delete the original column
            adata.obs = adata.obs.drop(selected_gene, axis=1)
    return adata


def dedup_genes(adata: "AnnData", ana: "Analysis | SpatialAnalysis") -> dict:
    """
    Removes duplicate gene symbols from the AnnData object's `.var` DataFrame, ensuring that only one Ensembl ID is associated with each gene symbol.
    The function resets the index of `adata.var` to use 'gene_symbol', renames the Ensembl ID column for clarity, and saves a copy of the deduplicated AnnData object if duplicates are found.

    Args:
        adata (AnnData): The AnnData object containing gene expression data, with gene metadata in `.var`.
        ana: An analysis object providing the `dataset_path` method to determine file paths.

    Returns:
        dict: A dictionary containing:
            - 'success' (int): Status code (1 if no duplicates, 2 if duplicates were found and removed).
            - 'message' (str): Informational or warning message.
            - 'adata' (AnnData): The (possibly deduplicated) AnnData object.
            - 'dedup_copy' (str): Path to the deduplicated AnnData file.
    """
    # Drop duplicate gene symbols so that only 1 ensemble ID is used in scanpy
    adata.var = adata.var.reset_index().set_index("gene_symbol")
    # Currently the ensembl_id column is still called 'index', which could be confusing when looking at the new .index
    # Rename to end the confusion
    adata.var = adata.var.rename(columns={adata.var.columns[0]: "ensembl_id"})
    # Modify the AnnData object to not include any duplicated gene symbols (keep only first entry)
    # Swap the suffix rather than replacing ".zarr"/".h5ad": a non-primary SpatialAnalysis is an .h5ad,
    #  and a copy path equal to the dataset path would delete the dataset during cleanup
    dedup_copy = Path(ana.dataset_path).with_suffix(".dups_removed.h5ad")

    success = 1
    message = ""

    if (adata.var.index.duplicated(keep="first")).any():
        success = 2
        message = (
            "WARNING: The dataset contains gene symbols that are duplicated across multiple Ensembl IDs. "
            "The first Ensembl ID will be used for each gene symbol."
        )

        if os.path.exists(dedup_copy):
            os.remove(dedup_copy)

        adata = adata[:, ~adata.var.index.duplicated()].copy(filename=Path(dedup_copy))
    return {
        "success": success,
        "message": message,
        "adata": adata,
        "dedup_copy": dedup_copy,
    }


def generate_tsne_figure(
    adata: "AnnData",
    ana: "Analysis | SpatialAnalysis",
    gene_symbols: list,
    plot_type: str,
    x_axis: str,
    y_axis: str,
    order: dict = {},
    filters: dict = {},
    flip_x: bool = False,
    flip_y: bool = False,
    marker_size: int | None = None,
    colorize_by: str | None = None,
    colors: dict = {},
    colorblind_mode: bool = False,
    center_around_median: bool = False,
    vmax: float | str | None = None,
    vmin: float | str | None = None,
    expression_palette: str = "viridis",
    reverse_palette: bool = False,
    high_dpi: bool = False,
    max_columns: int | None = None,
    horizontal_legend: bool = False,
    expression_min_clip: float | None = None,
    make_zero_gray: bool = True,
    enforce_equal_aspect: bool = False,
    skip_gene_plot=None,
    plot_by_group=None,
    hide_group_nonmembers=False,
    two_way_palette=None,
    expression_scale=None,
) -> dict:
    """
    Generates a t-SNE (or other embedding) figure for single-cell gene expression data.

    This function processes the input AnnData object, applies various filters and transformations,
    and creates a plot visualizing gene expression or categorical metadata on a 2D embedding (e.g., t-SNE, UMAP).
    The plot can be customized with different color palettes, marker sizes, colorization by metadata, and more.
    The resulting figure is encoded as a base64 image string.

    Parameters
    ----------
    adata : AnnData
        The annotated data matrix of shape n_obs × n_vars.
    ana : object
        Analysis object containing metadata such as dataset_id.
    gene_symbols : list
        List of gene symbols (or a single gene symbol) to plot.
    plot_type : str
        Type of embedding plot (e.g., 'tsne', 'umap').
    x_axis : str
        Name of the variable to use for the x-axis.
    y_axis : str
        Name of the variable to use for the y-axis.
    order : dict or None
        Optional ordering for categorical variables.
    filters : dict or None
        Optional filters to apply to the data.
    flip_x : bool
        Whether to flip the x-axis.
    flip_y : bool
        Whether to flip the y-axis.
    marker_size : int or None
        Size of the markers in the plot.
    colorize_by : str or None
        Name of the observation column to colorize by. A continuous column gets its own colormap
        (see annotation_colormap) and is not affected by vmin, vmax, or center_around_median.
    colors : dict or None
        Dictionary mapping category names to colors.
    colorblind_mode : bool
        Whether to use a colorblind-friendly palette.
    center_around_median : bool
        Whether to center the color scale around the median expression.
    vmax: float, str or None
        Maximum expression value for color scaling. Applies to expression panels only.
        A numeric string is accepted; None or "" means unset.
    vmin: float, str or None
        Minimum expression value for color scaling. Applies to expression panels only.
        A numeric string is accepted; None or "" means unset.
    expression_palette : str
        Name of the color palette for gene expression.
    reverse_palette : bool
        Whether to reverse the color palette.
    high_dpi : bool
        Whether to generate a high-DPI image.
    max_columns : int or None
        Maximum number of columns in the plot grid.
    horizontal_legend : bool
        Whether to display the legend horizontally.
    expression_min_clip : float or None
        Minimum expression value to clip.
    make_zero_gray : bool
        Whether to make the zero-value expression color gray or the minimum colorscale color.
    enforce_equal_aspect : bool
        Whether to enforce equal aspect ratio on the plot axes.
    skip_gene_plot : bool or None, optional
        If True, skips plotting the gene expression plot (single-gene mode).
    plot_by_group : str or None, optional
        Name of the group to split plots by.
    hide_group_nonmembers: bool, optional
        Whether to hide data points that are not members of a particular group when using plot_by_group.
    two_way_palette : str or None, optional
        Name of a two-way color palette for special sorting.
    expression_scale : dict or None, optional
        Log scale of the expression values, from gear.expression_scale (#1406). When set, each
        expression colorbar is titled with its "label" ("natural log", "log2" or "log10").

    Returns
    -------
    dict
        A dictionary with the following keys:
        - 'success': int, 1 if successful, -1 if an error occurred.
        - 'message': str, error or status message.
        - 'image': str, base64-encoded image of the plot (if successful).
        - 'expression_scale': dict or None, the scale passed in (if successful).
    """
    # --- Validation and preparation ---

    dataset_id = ana.dataset_id
    if not dataset_id:
        return {"success": -1, "message": "Request needs a dataset id."}

    try:
        vmin, vmax = parse_color_bounds(vmin, vmax)
    except ValueError as ve:
        return {"success": -1, "message": str(ve)}

    try:
        selected = filter_adata_genes(adata, gene_symbols)
        selected = validate_analysis_inputs(
            selected, ana.id, dataset_id, x_axis, y_axis
        )
    except ValueError as ve:
        return {"success": -1, "message": str(ve)}

    # Apply transformations
    if expression_min_clip is not None:
        selected = clip_expression_values(selected, min_clip=expression_min_clip)

    try:
        selected = prepare_adata(
            selected, flip_x=flip_x, flip_y=flip_y, order=order, filters=filters
        )
    except PlotError as pe:
        return {"success": -1, "message": str(pe)}
    selected = modify_genes_found_as_obs_columns(selected, list(gene_symbols))

    dedup = dedup_genes(selected, ana)
    selected = dedup["adata"]
    success = dedup["success"]
    message = dedup["message"]
    dedup_copy = dedup["dedup_copy"]

    # The plot-type registry (www/plot_types.json) gives each embedding plot type its basis
    basis = plot_types.embedding_basis(plot_type)
    if basis is None:
        return {"success": -1, "message": f"{plot_type} was not a valid plot type"}

    if marker_size:
        marker_size = int(marker_size)

    # A missing or null palette (the curator used to send null when the gene plot is skipped) means the default
    if not expression_palette:
        expression_palette = DEFAULT_EXPRESSION_PALETTE

    if reverse_palette:
        expression_palette += "_r"

    plot_sort_order = True
    plot_vcenter = None

    if center_around_median:
        plot_vcenter = np.median(selected[:, list(gene_symbols)].X.squeeze())

    if two_way_palette:
        selected = create_two_way_sorting(selected, gene_symbols[0])
        plot_sort_order = False

    if expression_palette:
        if expression_palette.startswith("bluered"):
            create_bluered_colorscale()
        elif expression_palette.startswith("bublrd"):
            create_bublrd_colorscale()
        elif expression_palette.startswith("multicolor_diverging"):
            create_projection_colorscale()

    expression_color = CONTINUOUS_CMAP if colorblind_mode else expression_palette
    if make_zero_gray:
        # Build from expression_color so colorblind mode keeps cividis with a gray zero
        expression_color = create_colorscale_with_zero_gray(expression_color)

    # --- Plot setup ---
    columns = []
    titles = []
    num_plots = len(gene_symbols)

    # convert max_columns to int
    if max_columns:
        max_columns = int(max_columns)

    if plot_vcenter and vmax is not None and vmax <= plot_vcenter:
        return {
            "success": -1,
            "message": "Median expression value is equal to maximum cap value. Please disable centering or adjust maximum cap.",
        }

    if plot_vcenter and vmin is not None and vmin >= plot_vcenter:
        return {
            "success": -1,
            "message": "Median expression value is equal to minimum cap value. Please disable centering or adjust minimum cap.",
        }

    # Colorize logic (shared, but with some differences for single/multi)
    color_category = False
    if colorize_by:
        num_plots += 1
        color_category = is_categorical(selected.obs[colorize_by])
        if color_category:
            color_idx_name = f"{colorize_by}_colors"
            categories = selected.obs[colorize_by].cat.categories
            # colors provided by user through UI (used only when every category has one)
            if colors and all(category in colors for category in categories):
                selected.uns[color_idx_name] = [colors[category] for category in categories]
            # color column provided by user in adata.obs
            elif color_idx_name in selected.obs:
                grouped = selected.obs.groupby(
                    [colorize_by, color_idx_name], observed=False
                )
                if len(selected.obs[colorize_by].unique()) == len(grouped):
                    color_hex = selected.obs[color_idx_name].unique().tolist()
                    if re.search(COLOR_HEX_PTRN, color_hex[0]):
                        color_map = {name[0]: name[1] for name, group in grouped}
                        selected.uns[color_idx_name] = [
                            color_map[k]
                            for k in selected.obs[colorize_by].cat.categories
                        ]
            if colorblind_mode:
                cb_colors = categorical_colors(len(selected.obs[colorize_by].unique()))
                color_map = {
                    name: cb_colors[idx]
                    for idx, name in enumerate(selected.obs[colorize_by].cat.categories)
                }
                selected.uns[color_idx_name] = [
                    color_map[k] for k in selected.obs[colorize_by].cat.categories
                ]
            num_cols = calculate_num_legend_cols(
                len(selected.obs[colorize_by].unique())
            )
            colorize_by_order = selected.obs[colorize_by].unique().tolist()
        else:
            colorize_by_order = []

        # Multi-gene: always add all gene symbols, then colorize_by
        # Single-gene: may have skip_gene_plot or plot_by_group
        if plot_by_group:
            column_order = selected.obs[plot_by_group].unique()
            num_plots += len(column_order)
            max_cols = num_plots

            if max_columns:
                max_cols = min(max_columns, num_plots)

            # Create a new column in adata.obs to represent this gene's expression.
            gene_idx = list(selected.var.index).index(gene_symbols[0])
            X = np.array(selected.X)
            selected.obs["gene_expression"] = X[:, gene_idx].astype(float)
            max_expression = max(selected.obs["gene_expression"].tolist())
            if order and plot_by_group in order:
                column_order = order[plot_by_group]

            # Use hot-encoding to split the gene expression by group
            # This will create a new column for each group in the plot_by_group
            for _, name in enumerate(column_order):
                group_name = name + "_split_by_group"

                selected.obs[group_name] = selected.obs.apply(
                    lambda row: row["gene_expression"] if row[plot_by_group] == name else np.nan, axis=1
                )

                columns.append(group_name)
                titles.append(name)

            kwargs_ncols = max_cols

            # Set vmax if not provided
            if vmax is None:
                vmax = max_expression
        else:
            kwargs_ncols = max_columns or num_plots

        # Only add gene plot if not skipped (single-gene)
        if skip_gene_plot is None or not skip_gene_plot:
            columns.extend(gene_symbols)
            titles.extend(gene_symbols)
        columns.append(colorize_by)
        titles.append(colorize_by)
    else:
        columns.extend(gene_symbols)
        titles.extend(gene_symbols)
        kwargs_ncols = max_columns or num_plots

    # A continuous colorize_by column is a different measurement than expression,
    # so it gets its own colormap and data range (issue #1091)
    continuous_colorize = bool(colorize_by) and not color_category
    plot_vmin, plot_vmax, plot_vcenters = vmin, vmax, plot_vcenter
    if continuous_colorize:
        # colorize_by is always the last panel; scanpy takes one value per panel
        num_expression_panels = len(columns) - 1
        plot_vmin = [vmin] * num_expression_panels + [None]
        plot_vmax = [vmax] * num_expression_panels + [None]
        plot_vcenters = [plot_vcenter] * num_expression_panels + [None]

    na_color = "none" if hide_group_nonmembers else "lightgray"  # "none" is shorthand for completely transparent

    # --- Plotting ---
    kwargs = {
        "basis": basis,
        "color": columns,
        "color_map": expression_color,
        "na_color": na_color,
        "show": False,
        "use_raw": False,
        "title": titles,
        "size": marker_size,
        "sort_order": plot_sort_order,
        "vcenter": plot_vcenters,
        "vmax": plot_vmax,
        "vmin": plot_vmin,
        "return_fig": True,
        "ncols": kwargs_ncols,
        "edges": False
    }

    # scanpy uses min(ncols, number of panels) columns, so a max_columns larger than the number of
    # panels must not make the sizing assume extra (empty) columns (issue #1358)
    num_plots_wide = min(kwargs_ncols, len(columns))
    num_plots_high = ceil(len(columns) / num_plots_wide)
    # With equal axis scaling, shape the panels like the embedding so it fills them (issue #1358)
    data_aspect = None
    if enforce_equal_aspect and f"X_{basis}" in selected.obsm:
        data_aspect = embedding_data_aspect(selected.obsm[f"X_{basis}"])
    (width, height) = compute_panel_figsize(num_plots_wide, num_plots_high, len(columns), data_aspect)
    dpi=150

    if high_dpi:
        dpi = min(450, max(150, int(selected.shape[0] / 100)))

    fig_params = {
        "figsize":(width, height),
        # always save image and pass encoding to client
        "dpi_save":dpi,
        # Do not use Scanpy's defaults for matplotlib
        "scanpy":False
    }

    # If there are more columns of plots, increase the font size for readability
    label_scale = "medium" if num_plots_wide < 5 else "large"
    title_scale = "large" if num_plots_wide < 5 else "x-large"
    legend_scale = "large" if horizontal_legend else "medium"

    mpl.rcParams.update(
        {
            'axes.edgecolor': '#cccccc', # Light gray spines
            "axes.labelsize": label_scale,
            'axes.labelcolor': '#333333',
            "axes.titlesize": title_scale,
            'axes.unicode_minus': False,    # Use regular minus sign for better readability
            'figure.constrained_layout.use': True,
            'figure.constrained_layout.h_pad': 0.2,
            'figure.constrained_layout.w_pad': 0.2,
            "font.sans-serif":['Roboto'],
            'font.family': 'sans-serif',
            'legend.frameon': False,     # No box around legends
            'legend.fontsize': legend_scale,
            'xtick.color': '#cccccc',
            'ytick.color': '#cccccc',   # Unfortunately changes colorbar ticks
        }
    )

    sc.set_figure_params(**fig_params)

    io_fig: "Figure" = sc.pl.embedding(selected, **kwargs)  # type: ignore

    #io_fig.set_layout_engine("compressed")
    ax = io_fig.get_axes()

    # Override continuous "colorize" panel to have independent cmap from expression panel
    if continuous_colorize:
        shown_palette = CONTINUOUS_CMAP if colorblind_mode else expression_palette
        apply_annotation_colormap(ax, annotation_colormap(shown_palette), na_color)

    # Name the scale above each expression colorbar (#1406). Panel titles already name the gene.
    # A title on top reads more easily than a rotated side label, and uses the axis label size.
    # scanpy adds each colorbar right after its panel, so the colorbars follow the panel order.
    if expression_scale:
        colorbar_axes = [a for a in io_fig.get_axes() if a.get_label() == "<colorbar>"]
        if continuous_colorize:
            # The colorize_by panel is last, and its values are not expression
            colorbar_axes = colorbar_axes[:-1]
        for colorbar_ax in colorbar_axes:
            colorbar_ax.set_title(expression_scale["label"], fontsize=label_scale, color="#333333", pad=8)

    # Axes/legend logic (shared)
    if isinstance(ax, list):
        for f in ax:
            # Fix the gray colorbar text (if it exists for expression plots)
            # This finds the colorbar axis and resets label color to dark
            f.spines[['top', 'right']].set_visible(False)

            # Check if the axes actually contains scatter data.
            # This prevents you from accidentally squishing colorbars or legend axes.
            # TODO: Test this in place of the if f.get_label == "<colorbar>"
            #if not f.collections:
            #    continue

            if f.get_label() == "<colorbar>":
                f.tick_params(labelcolor='#333333')
                continue
            rename_axes_labels(f, x_axis, y_axis)

            # Use equal x/y scaling. "datalim" widens the axis limits instead of shrinking the axes
            # box, so the axes keep their slot and stay level with the colorbar (issue #1358).
            if enforce_equal_aspect:
                f.set_aspect("equal", adjustable="datalim")
            f.margins(0.02) # Reduce from the default margins

        last_ax = ax[-1]  # color axes
        if colorize_by and color_category:
            """
            NOTE: Quick note about legend "loc" and "bbox_to_anchor" attributes:

            bbox_to_anchor is the location of the legend relative to the plot frame.
            If x and y are 0, that is the lower-left corner of the plot.
            If bbox_to_anchor has 4 options, they are x, y, width, and height.  The last two are ratios relative to the plot. And x and y are the lower corner of the bounding box

            loc is the portion of the legend that will be at the bbox_to_anchor point.
            So, if x=0, y=0, and loc = "lower_left", the lower left corner of the legend will be anchored to the lower left corner of the plot
            """

            num_horizontal_cols = min(len(selected.obs[colorize_by].unique()), 12)  # Number of columns in horizontal legend

            (handles, labels) = sort_legend(
                last_ax, colorize_by_order, num_horizontal_cols, horizontal_legend
            )
            legend_kwargs = {
                "loc": "upper left",    # top-left corner of the legend at the top-right corner of the axes
                "bbox_to_anchor": [1, 1],
                "frameon": False,
                "handles": handles,
                "labels": labels,
            }
            last_ax.legend(ncol=num_cols, **legend_kwargs)
            if not horizontal_legend:
                # Add columns if the legend is taller than the plot (issue #1358)
                fitted_cols = fit_legend_columns(io_fig, last_ax, len(labels), num_cols)
                if fitted_cols != num_cols:
                    last_ax.legend(ncol=fitted_cols, **legend_kwargs)
            if horizontal_legend:
                last_ax.get_legend()
                if last_ax.get_legend() is not None:
                    last_ax.get_legend().remove()  # Remove legend added by scanpy
                io_fig.legend(
                    loc="lower center",
                    bbox_to_anchor=(0.5, -0.03), # Place legend below the figure
                    frameon=False,
                    ncol=num_horizontal_cols,
                    handles=handles,
                    labels=labels,
                )
    else:
        ax.spines[['top', 'right']].set_visible(False)
        if ax.get_label() == '<colorbar>':
            # should never happen
            ax.tick_params(labelcolor='#333333')
        else:
            rename_axes_labels(ax, x_axis, y_axis)

            # Use equal x/y scaling without shrinking the axes box (see the multi-panel case above)
            if enforce_equal_aspect:
                ax.set_aspect("equal", adjustable="datalim")
            ax.margins(0.02)

    # Clean up
    if selected.isbacked:
        selected.file.close()
    if os.path.exists(dedup_copy):
        os.remove(dedup_copy)

    image_format = "webp"
    with io.BytesIO() as io_pic:
        if high_dpi:
            image_format = "pdf"
            # Force into a TrueType font for editability in PDF editor software
            plt.rcParams["pdf.fonttype"] = "truetype"
            io_fig.savefig(io_pic, format="pdf")
        else:
            # WebP has a hard limit of 16383 pixels in either dimension
            # Fall back to PNG if the figure size exceeds this limit
            fig_width_px = io_fig.get_figwidth() * dpi
            fig_height_px = io_fig.get_figheight() * dpi
            webp_limit = 16383
            if fig_width_px > webp_limit or fig_height_px > webp_limit:
                image_format = "png"
                io_fig.savefig(io_pic, format="png", bbox_inches="tight")
            else:
                io_fig.savefig(io_pic, format="webp", bbox_inches="tight")
        io_pic.seek(0)
        plt.close()
        image = base64.b64encode(io_pic.read()).decode("utf-8")

    return {
        "success": success,
        "message": message,
        "image": image,
        "image_format": image_format,
        "expression_scale": expression_scale,
    }


# --- Resource classes ---


class MGTSNEData(Resource):
    """
    Flask-RESTful resource for multigene embedding plots.
    """
    def post(self, dataset_id):
        """
        Return a base64-encoded embedding plot for multiple genes.

        Main request params: gene_symbols, analysis, projection_id, plot_type,
        x_axis, y_axis, colorize_legend_by, obs_filters, plus styling options.
        """
        session_id = request.cookies.get("gear_session_id", "")
        args = multi_gene_parser.parse_args()

        gene_symbols = args.get("gene_symbols", [])
        validation = validate_args(
            dataset_id,
            gene_symbols,
            args.get("analysis"),
            session_id,
            args.get("projection_id"),
        )
        if validation["success"] != 1:
            return validation
        return generate_tsne_figure(
            validation["adata"],
            validation["ana"],
            gene_symbols,
            args.get("plot_type", "tsne_static"),
            args.get("x_axis", "tSNE_1"),
            args.get("y_axis", "tSNE_2"),
            args.get("order", {}),
            args.get("obs_filters", {}),
            args.get("flip_x", False),
            args.get("flip_y", False),
            args.get("marker_size", None),
            args.get("colorize_legend_by", None),
            args.get("colors", {}),
            args.get("colorblind_mode", False),
            args.get("center_around_median", False),
            args.get("vmax", None),
            args.get("vmin", None),
            args.get("expression_palette", DEFAULT_EXPRESSION_PALETTE),
            args.get("reverse_palette", False),
            args.get("high_dpi", False),
            args.get("max_columns", None),
            args.get("horizontal_legend", False),
            args.get("expression_min_clip", None),
            args.get("make_zero_gray", True),
            args.get("enforce_equal_aspect", False),
            expression_scale=validation["expression_scale"],
        )


class TSNEData(Resource):
    """
    Flask-RESTful resource for single-gene embedding plots.
    """
    def post(self, dataset_id):
        """
        Return a base64-encoded embedding plot for one gene.

        Main request params: gene_symbol, analysis, projection_id, plot_type, x_axis,
        y_axis, colorize_legend_by, plot_by_group, obs_filters, plus styling options.
        """
        session_id = request.cookies.get("gear_session_id", "")
        args = single_gene_parser.parse_args()
        gene_symbol = args.get("gene_symbol", None)
        validation = validate_args(
            dataset_id,
            gene_symbol,
            args.get("analysis"),
            session_id,
            args.get("projection_id"),
        )
        if validation["success"] != 1:
            return validation
        return generate_tsne_figure(
            validation["adata"],
            validation["ana"],
            [gene_symbol],
            args.get("plot_type", "tsne_static"),
            args.get("x_axis", "tSNE_1"),
            args.get("y_axis", "tSNE_2"),
            args.get("order", {}),
            args.get("obs_filters", {}),
            args.get("flip_x", False),
            args.get("flip_y", False),
            args.get("marker_size", 5),
            args.get("colorize_legend_by", None),
            args.get("colors", {}),
            args.get("colorblind_mode", False),
            args.get("center_around_median", False),
            args.get("vmax", None),
            args.get("vmin", None),
            args.get("expression_palette", DEFAULT_EXPRESSION_PALETTE),
            args.get("reverse_palette", False),
            args.get("high_dpi", False),
            args.get("max_columns", None),
            args.get("horizontal_legend", False),
            args.get("expression_min_clip", None),
            args.get("make_zero_gray", True),
            args.get("enforce_equal_aspect", False),
            # These options are not in the multigene plot args.
            args.get("skip_gene_plot", False),
            args.get("plot_by_group", None),
            args.get("hide_group_nonmembers", False),
            args.get("two_way_palette", False),
            expression_scale=validation["expression_scale"],
        )
