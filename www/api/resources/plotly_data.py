"""
plotly_data.py - Generate single-gene Plotly charts for a dataset.

Serves /plot/<dataset_id> and /plot/<dataset_id>/plotly in www/api/api.py.
"""

import base64
import copy
import json
import numbers
import re
import sys

import geardb
import numpy as np
import pandas as pd
import plotly.express.colors as pxc
import scipy.sparse
from flask import request
from flask_restful import Resource
from gear import plot_types
from gear.colorblind import CONTINUOUS_CMAP, categorical_colors
from gear.expression_scale import expression_scale
from gear.plotting import PlotError, generate_plot, plotly_color_map
from plotly.utils import PlotlyJSONEncoder

from .common import (
    DATASET_LOAD_ERROR,
    clip_expression_values,
    create_projection_adata,
    get_adata_from_analysis,
    get_spatial_adata,
    log_exception,
    order_by_time_point,
    parse_color_bounds,
)

COLOR_HEX_PTRN = r"^#(?:[0-9a-fA-F]{3}){1,2}$"

# Color for the "NA" (missing value) group. Lightgray matches the na_color of the static tSNE plots (tsne_data.py)
NA_COLOR = "#D3D3D3"

# Axis names for analysis embeddings (offered by api/resources/h5ad.py), which live in adata.obsm,
# not adata.obs: name -> (obsm key, column)
ANALYSIS_EMBEDDING_AXES = {
    f"{obsm_key}_{n}": (obsm_key, n - 1)
    for obsm_key in ("X_tsne", "X_umap", "X_pca")
    for n in (1, 2)
}


def embedding_axis(adata, axis: str) -> tuple[str, int] | None:
    """The (obsm key, column) holding an analysis embedding axis, or None if the axis is not one in adata.obsm."""
    if axis in ANALYSIS_EMBEDDING_AXES and ANALYSIS_EMBEDDING_AXES[axis][0] in adata.obsm:
        return ANALYSIS_EMBEDDING_AXES[axis]
    return None


def fill_missing_obs(obs: pd.DataFrame) -> pd.DataFrame:
    """
    Replace missing values in categorical and string obs columns with "NA".

    Plotly silently drops NaN groups (https://github.com/IGS/gEAR/issues/888), and the curator UI
    already lists "NA" as a level for columns with missing values (see h5ad.py), so saved colors,
    orders and filters can refer to it. A "<col>_colors" column is filled with NA_COLOR instead,
    so the NA group still maps to a valid color. Numeric columns are left alone.
    """
    obs = obs.copy()
    for col in obs.columns:
        series = obs[col]
        is_categorical = isinstance(series.dtype, pd.CategoricalDtype)
        if not (is_categorical or pd.api.types.is_object_dtype(series.dtype)) or not series.isna().any():
            continue

        is_color_column = col.endswith("_colors") and col.removesuffix("_colors") in obs.columns
        fill_value = NA_COLOR if is_color_column else "NA"
        # A categorical cannot be filled with a value that is not one of its categories
        if is_categorical and fill_value not in series.cat.categories:
            series = series.cat.add_categories(fill_value)
        obs[col] = series.fillna(fill_value)
    return obs


class PlotlyData(Resource):
    """Resource for retrieving data from h5ad to be used to draw charts on UI.
    Parameters
    ----------
    gene_symbol: str
        Gene to search in adata.
    index: list[str]
        List of column names to index on.
    colors: dict
        Dictionary mapping levels to colors.
    order: dict
        Dictionary mapping order levels.
    plot_type: str
        Plot type (bar, violin, scatter or line)
    Returns
    -------
    dict
        Plot data
    """

    def post(self, dataset_id):
        """
        Build a single-gene Plotly figure (bar, violin, scatter, line, etc.).

        Main request body keys: gene_symbol, plot_type, x_axis, y_axis, color_name,
        colors, order, obs_filters, analysis, projection_id, vmin, vmax, return_image.

        Returns:
            dict: "success", "message", "plot_json" (or a base64 "image" when
            return_image is set), and the plot options that were used.
        """
        session_id = request.cookies.get('gear_session_id')
        req = request.get_json()
        if not req:
            return {
                "success": -1,
                'message': "No JSON body provided."
            }
        gene_symbol = req.get('gene_symbol', None)
        plot_type = req.get('plot_type')

        # tsne/umap_dynamic (and its legacy aliases) is drawn as a scatter plot
        if plot_types.normalize(plot_type) == "tsne/umap_dynamic":
            plot_type = 'scatter'

        x_axis = req.get('x_axis')
        y_axis = req.get('y_axis', "raw_value")
        z_axis = req.get('z_axis')
        label = req.get('point_label')
        hide_x_labels = req.get('hide_x_labels', False)
        hide_y_labels = req.get('hide_y_labels', False)
        hide_z_labels = req.get('hide_z_labels', False)
        hide_legend = req.get('hide_legend', False)
        color_name = req.get('color_name')
        color_map = req.get('colors')
        palette = req.get('color_palette')
        reverse_palette = req.get('reverse_palette')
        facet_row = req.get('facet_row')
        facet_col = req.get('facet_col')
        order = req.get('order', {})
        analysis = req.get('analysis', None)
        size_by_group = req.get('size_by_group')
        markersize = req.get('marker_size', 3)  # 3 is default in lib/gear/plotting.py
        jitter = req.get('jitter', False)
        x_min = req.get('x_min')
        y_min = req.get('y_min')
        z_min = req.get('z_min')
        x_max = req.get('x_max')
        y_max = req.get('y_max')
        z_max = req.get('z_max')
        x_title = req.get('x_title')
        y_title = req.get('y_title')    # Will set later if not provided
        z_title = req.get('z_title')    # Will set later if not provided
        vlines = req.get('vlines', [])    # Array of vertical line dict properties
        filters = req.get('obs_filters', {})   # Dict of lists
        projection_id = req.get('projection_id', None)    # projection id of csv output
        expression_min_clip = req.get('expression_min_clip', None)    # Minimum clip value for expression data
        vmin = req.get('vmin', None)    # User-defined colorscale minimum
        vmax = req.get('vmax', None)    # User-defined colorscale maximum
        colorblind_mode = req.get('colorblind_mode', False)
        return_image = req.get('return_image', False)   # Whether to return a base64 encoded image string in the response for direct use in the frontend
        kwargs = req.get("custom_props", {})    # Dictionary of custom properties to use in plot

        # Only 3-D scatter plots use the z-axis settings. Drop them for other plot types,
        # so they are neither used nor echoed back in the response.
        if plot_type != "scatter3d":
            z_axis = z_min = z_max = z_title = None
            hide_z_labels = False

        # Returning initial values in case plotting errors.
        # This is to help with unpredictable issues in the Vuex config where it expects to set values after the API call is done
        return_dict = {
            "success": None,
            "message": None,
            'gene_symbol': gene_symbol,
            "mapped_gene_symbol": None,
            'plot_json': None,
            "x_axis": x_axis,
            "y_axis": y_axis,
            "z_axis": z_axis,
            "x_min": x_min,
            "y_min": y_min,
            "z_min": z_min,
            "x_max": x_max,
            "y_max": y_max,
            "z_max": z_max,
            "x_title": x_title,
            "y_title": y_title,
            "z_title": z_title,
            "vlines": vlines,
            "point_label": label,
            "size_by_group": size_by_group,
            "marker_size": markersize,
            "jitter": jitter,
            "hide_x_labels": hide_x_labels,
            "hide_y_labels": hide_y_labels,
            "hide_z_labels": hide_z_labels,
            "hide_legend": hide_legend,
            "color_name": color_name,
            "facet_row": facet_row,
            "facet_col": facet_col,
            # only send back colormap for categorical color dimension
            "plot_colors": color_map if isinstance(color_map, dict) else None,
            "plot_palette": palette,
            "reverse_palette":reverse_palette,
            "obs_filters": filters,
            "plot_order": None,
        }

        if not gene_symbol or not dataset_id:
            return_dict["success"] = -1
            return_dict["message"] = "Request needs both dataset id and gene symbol."
            return return_dict

        try:
            vmin, vmax = parse_color_bounds(vmin, vmax)
        except ValueError as pe:
            return_dict["success"] = -1
            return_dict["message"] = str(pe)
            return return_dict

        ds = geardb.get_dataset_by_id(dataset_id)
        if not ds:
            return {
                "success": -1,
                'message': "No dataset found with that ID"
            }
        is_spatial = ds.dtype == "spatial"

        try:
            if is_spatial:
                adata = get_spatial_adata(analysis, dataset_id, session_id)
            else:
                adata = get_adata_from_analysis(analysis, dataset_id, session_id, backed=True)
        except FileNotFoundError:
            return {
                "success": -1,
                'message': "No dataset file found."
            }
        except Exception:
            log_exception(f"Could not load dataset {ds.id} for a plot:")
            return {
                "success": -1,
                'message': DATASET_LOAD_ERROR
            }

        # quick check to ensure x, y, color, facet columns are in the adata.obs
        # (or, for analysis embeddings like X_tsne_1, in adata.obsm)
        if x_axis not in adata.obs.columns and not embedding_axis(adata, x_axis):
            if not x_axis == "raw_value":
                return_dict["success"] = -1
                return_dict["message"] = f"X-axis arg '{x_axis}' not found in observation metadata for dataset. Please update curation."
                return return_dict

        if y_axis not in adata.obs.columns and not embedding_axis(adata, y_axis):
            if not y_axis == "raw_value":
                return_dict["success"] = -1
                return_dict["message"] = f"Y-axis arg '{y_axis}' not found in observation metadata for dataset. Please update curation."
                return return_dict

        # 3-D scatter plots need a z axis.  Other plot types ignore it.
        if plot_type == "scatter3d":
            if not z_axis:
                return_dict["success"] = -1
                return_dict["message"] = "Z-axis is required for 3D scatter plots."
                return return_dict
            if z_axis not in adata.obs.columns and not embedding_axis(adata, z_axis) and not z_axis == "raw_value":
                return_dict["success"] = -1
                return_dict["message"] = f"Z-axis arg '{z_axis}' not found in observation metadata for dataset. Please update curation."
                return return_dict

        if color_name and color_name not in adata.obs.columns:
            if not color_name == "raw_value":
                return_dict["success"] = -1
                return_dict["message"] = f"Color arg '{color_name}' not found in observation metadata for dataset. Please update curation."
                return return_dict

        if facet_row and facet_row not in adata.obs.columns:
            return_dict["success"] = -1
            return_dict["message"] = f"Facet row arg '{facet_row}' not found in observation metadata for dataset. Please update curation."
            return return_dict

        if facet_col and facet_col not in adata.obs.columns:
            return_dict["success"] = -1
            return_dict["message"] = f"Facet column arg '{facet_col}' not found in observation metadata for dataset. Please update curation."
            return return_dict

        if label and label not in adata.obs.columns:
            if not label == "raw_value":
                return_dict["success"] = -1
                return_dict["message"] = f"Label arg '{label}' not found in observation metadata for dataset. Please update curation."
                return return_dict


        if projection_id:
            try:
                adata = create_projection_adata(adata, dataset_id, projection_id)
            except PlotError as pe:
                return {
                    'success': -1,
                    'message': str(pe),
                }

        # Apply transformations
        if expression_min_clip is not None:
            adata = clip_expression_values(adata, min_clip=expression_min_clip)

        adata.obs = order_by_time_point(adata.obs)

        # Must happen before reordering and filtering, which may refer to the "NA" group
        adata.obs = fill_missing_obs(adata.obs)

        # Reorder the categorical values in the observation dataframe
        try:
            if order:
                obs_keys = order.keys()
                for key in obs_keys:
                    if key not in adata.obs:
                        raise PlotError(f"Sort order series '{key}' not found in observation metadata for dataset ID {dataset_id}.")

                    col = adata.obs[key]
                    try:
                        # Some columns might be numeric, therefore
                        # we don't want to reorder these
                        # Categories missing from the saved order (i.e. "NA") are placed last
                        full_order = list(order[key]) + [c for c in col.cat.categories if c not in order[key]]
                        reordered_col = col.cat.reorder_categories(
                            full_order, ordered=True)
                        adata.obs[key] = reordered_col
                    except Exception:
                        pass

            # get a map of all levels for each column
            columns = adata.obs.select_dtypes(include="category").columns.tolist()

            if 'replicate' in columns:
                columns.remove('replicate')


            gene_symbols = (gene_symbol,)

            if 'gene_symbol' not in adata.var.columns:
                return_dict["success"] = -1
                return_dict["message"] = "The h5ad is missing the gene_symbol column."
                return return_dict

            # Filter genes and slice the adata to get a dataframe
            # with expression and its observation metadata
            gene_filter = adata.var.gene_symbol.isin(gene_symbols)
            if not gene_filter.any():
                return_dict["success"] = -1
                return_dict["message"] = "The searched gene symbol could not be found in the dataset."
                return return_dict

            try:
                selected = adata[:, gene_filter].to_memory()
            except Exception:
                # The "try" may fail for projections as it is already in memory
                selected = adata[:, gene_filter]

            # convert adata.X to a dense matrix if it is sparse
            # This prevents potential downstream issues
            if scipy.sparse.issparse(selected.X):
                selected.X = selected.X.toarray() # type: ignore
            else:
                selected.X = np.asarray(selected.X)


            # Filter by obs filters
            if filters:
                for col, values in filters.items():
                    if col not in selected.obs:
                        raise PlotError(f"Filter series '{col}' not found in observation metadata for dataset ID {dataset_id}.")

                    selected_filter = selected.obs[col].isin(values)
                    selected = selected[selected_filter, :]
        except PlotError as pe:
            return {
                'success': -1,
                'message': str(pe),
            }

        order_res = dict()
        for col in columns:
            try:
                # Some columns might be numeric, therefore
                # we don't want to reorder these
                if col in [x_axis, color_name, facet_col, facet_row]:
                    order_res[col] = selected.obs[col].cat.categories.tolist()
            except Exception:
                pass

        # Close adata so that we do not have a stale opened object
        if adata.isbacked:
            adata.file.close()

        success = 1
        message = ""

        # If there are multiple rows with the same gene symbol, we will only use the first one
        # But throw a warning message
        if len(selected.var) > 1:
            success = 2
            message = "WARNING: Multiple Ensemble IDs found for gene symbol '{}'.  Using the first stored Ensembl ID.".format(gene_symbol)
            selected = selected[:, 0]

        # Rename the single selected.var index label to "raw_value"
        # This resolves https://github.com/IGS/gEAR/issues/878 where the gene_symbol index may be the same as a observation column (i.e. projections)
        selected.var.index = pd.Index(["raw_value"])

        dataframe = selected.to_df()
        dataframe = pd.concat([dataframe,selected.obs], axis=1)

        # If analysis was performed on dataset, get embedding coordinates from the obsm table
        for axis in dict.fromkeys([x_axis, y_axis, z_axis]):
            obsm_axis = embedding_axis(selected, axis)
            if obsm_axis:
                obsm_key, column = obsm_axis
                # A filtered AnnData object is an 'ArrayView' object and must
                # be accessed as selected.obsm["X_tsne"] rather than selected.obsm.X_tsne
                dataframe[axis] = np.asarray(selected.obsm[obsm_key])[:, column]

        # Close adata so that we do not have a stale opened object
        if selected.isbacked:
            selected.file.close()

        if color_map and color_name:
            # If the saved color map has no "NA" entry, give the NA group NA_COLOR so that
            # the remapping below does not shift the curator's colors onto other groups
            if isinstance(color_map, dict) and "NA" not in color_map and (dataframe[color_name] == "NA").any():
                color_map = {**color_map, "NA": NA_COLOR}

            # Validate if all color map keys are in the dataframe columns
            # Ran into an issue where the color map keys were truncated compared to the dataframe column values
            col_values = set(dataframe[color_name].unique())
            diff = col_values.difference(color_map.keys())
            if diff:
                message =  "WARNING: Color map has values not in the dataframe column '{}': {}\n".format(color_name, diff)
                message += "Will set color map key values to the unique values in the dataframe column."
                print(message, file=sys.stderr)

                # Sort both the colormap and dataframe column alphabetically
                # Check for mixed types before sorting for efficiency
                if len(set(type(x) for x in col_values)) > 1:
                    # If there are mixed types, convert all to string for sorting
                    sorted_column_values = sorted(col_values, key=lambda x: str(x))
                else:
                    sorted_column_values = sorted(col_values)

                updated_color_map = {}
                # Replace all the colormap values with the dataframe column values
                # There is a good chance that the dataframe column values will be in the same order as the colormap values
                for idx, val in enumerate(sorted(color_map.keys())):
                    col_val = sorted_column_values[idx]
                    updated_color_map[col_val] = color_map[val]

                color_map = updated_color_map

        if color_name and not (color_map or palette):
            # For numerical color dimensions, we want to use
            # one of plotly's baked in scales.
            if isinstance(dataframe[color_name].iloc[0], numbers.Number):
                purples = [
                    [0, 'rgb(218, 183, 193)'],
                    [0.35, 'rgb(194, 137, 166)'],
                    [0.5, 'rgb(169, 98, 151)'],
                    [0.6, 'rgb(145, 66, 143)'],
                    [0.7, 'rgb(105, 39, 122)'],
                    [1, 'rgb(63, 19, 98)']
                ]
                color_map = purples
            else:
                names = dataframe[color_name].unique().tolist()
                color_map = plotly_color_map(names)
                if "NA" in color_map:
                    color_map["NA"] = NA_COLOR

                # Check if color hexcodes exist and use if validated
                color_code = "{}_colors".format(color_name)
                if color_code in dataframe.columns:
                    grouped = dataframe.groupby([color_name, color_code], observed=True)
                    # Ensure one-to-one mapping of color names to codes
                    if len(grouped) == len(names):
                        # Test if names are color hexcodes and use those if applicable
                        color_hex = dataframe[color_code].unique().tolist()
                        if all(re.search(COLOR_HEX_PTRN, str(code)) for code in color_hex):
                            color_map = {name[0]:name[1] for name, group in grouped}

        # Save original passed-in colormap or palette, so that it is not written by the colorblind version
        chosen_color_map = color_map if color_map else None
        chosen_palette = palette if palette else None

        # NOTE: If no color_name category, just leave color as "purple"
        # Using the reversed cividis scale so that higher expression values are darker
        if colorblind_mode:
            # Discrete scales = colorblind categorical palette (gear.colorblind)
            # Continuous scales = Reversed Cividis
            if palette:
                palette = CONTINUOUS_CMAP
            elif color_map:
                if isinstance(color_map, list):
                    color_map = pxc.get_colorscale(CONTINUOUS_CMAP)
                elif isinstance(color_map, dict):
                    # The "NA" group stays gray, as in normal mode, rather than taking a palette color
                    groups = [key for key in color_map if key != "NA"]
                    colorblind_map = dict(zip(groups, categorical_colors(len(groups))))
                    if "NA" in color_map:
                        colorblind_map["NA"] = NA_COLOR
                    color_map = colorblind_map

        if 'replicate' in dataframe and plot_type in ['scatter', 'scatter3d']:
            dataframe = dataframe.drop(['replicate'], axis=1)

        # kwargs will equal various options that should be passed to various plotly update functions
        # keys for kwargs: 'annotations', 'coloraxes', 'layout', 'traces', 'xaxes', 'yaxes'
        for k in ['annotations', 'coloraxes', 'layout', 'traces', 'xaxes', 'yaxes']:
            kwargs.setdefault(k, {})
        kwargs['traces']['marker'] = dict()

        # Assign custom marker size for scatter plot if passed
        if plot_type in ["scatter", "scatter3d"]:
            # Strip plots can only accept integer sizes
            if not jitter and size_by_group:
                # Dataframe series-based sizes
                kwargs['traces']['marker']['size'] = size_by_group
                kwargs['traces']['marker']['sizemin'] = markersize
            elif markersize:
                # Constant size
                kwargs['traces']['marker']['size'] = int(markersize)


        # Scale of the plotted expression values, named in the default titles (#1406).
        # Projections plot pattern weights, not expression, so they have no expression scale.
        scale = None if projection_id else expression_scale(ds.log_transformation)
        scale_suffix = f" ({scale['label']})" if scale else ""

        x_title = x_title if x_title else x_axis

        # Modification to y_axis title if title not provided
        if not y_title:
            y_title = y_axis
            if y_axis == "raw_value":
                y_title = "expression of {}{}".format(gene_symbol, scale_suffix)
                if projection_id is not None:
                    y_title = "relative " + y_title

        # Modification to z_axis title if title not provided (same as y_axis)
        if plot_type == "scatter3d" and not z_title:
            z_title = z_axis
            if z_axis == "raw_value":
                z_title = "expression of {}{}".format(gene_symbol, scale_suffix)
                if projection_id is not None:
                    z_title = "relative " + z_title

        # Coloring by expression: title the colorbar with the gene and scale instead of "raw_value"
        if color_name == "raw_value" and projection_id is None:
            colorbar = kwargs["coloraxes"].setdefault("colorbar", {})
            colorbar.setdefault("title", {"text": gene_symbol + scale_suffix})

        # Create plot
        try:
            fig = generate_plot(
                dataframe,
                x=x_axis,
                y=y_axis,
                z=z_axis,
                color_name=color_name,
                facet_row=facet_row,
                facet_col=facet_col,
                # function has side effects and mutates colormap,
                # so we make a deepcopy so we can return the original
                # in response
                colormap=copy.deepcopy(color_map),
                palette=palette,    # NOTE: Maybe pass in colormap option and determine based on type?
                reverse_palette=True if reverse_palette else False,
                category_orders=order_res,
                plot_type=plot_type,
                text_name=label,
                jitter=jitter,
                hide_x_labels=hide_x_labels,
                hide_y_labels=hide_y_labels,
                hide_z_labels=hide_z_labels,
                hide_legend=hide_legend,
                x_range=[x_min, x_max],
                y_range=[y_min, y_max],
                z_range=[z_min, z_max],
                x_title=x_title,
                y_title=y_title,
                z_title=z_title,
                vlines=vlines,
                is_projection=projection_id is not None,
                non_interactive=return_image,
                vmin=vmin,
                vmax=vmax,
                **kwargs
            )
        except PlotError as pe:
            return_dict["success"] = -1
            return_dict["message"] = str(pe)
            return return_dict
        except Exception:
            log_exception(f"Could not build a plot for dataset {ds.id}:")
            return_dict["success"] = -1
            return_dict["message"] = "Could not build this plot."
            return return_dict

        # Return image as base-encoded PDF if requested
        if return_image:
            image_format = "pdf"
            img_bytes = fig.to_image(format=image_format)
            img_b64 = base64.b64encode(img_bytes).decode('utf-8')
            return {
                "success": success
                , "message": message
                , "image": img_b64
                , "image_format": image_format
            }

        plot_json = json.dumps(fig, cls=PlotlyJSONEncoder)

        # Modify y-title so that gene display results plot is not misleading
        # This only affects JSON return value, not the plot itself
        if "expression of {}".format(gene_symbol) in y_title:
            y_title = None
        if z_title and "expression of {}".format(gene_symbol) in z_title:
            z_title = None

        return {
            "success": success,
            "message": message,
            'gene_symbol': gene_symbol,
            'plot_json': json.loads(plot_json),
            "x_axis": x_axis,
            "y_axis": y_axis,
            "z_axis": z_axis,
            "x_min": x_min,
            "y_min": y_min,
            "z_min": z_min,
            "x_max": x_max,
            "y_max": y_max,
            "z_max": z_max,
            "x_title": x_title,
            "y_title": y_title,
            "z_title": z_title,
            "vlines": vlines,
            "point_label": label,
            "size_by_group": size_by_group,
            "marker_size": markersize,
            "jitter": jitter,
            "hide_x_labels": hide_x_labels,
            "hide_y_labels": hide_y_labels,
            "hide_z_labels": hide_z_labels,
            "hide_legend": hide_legend,
            "color_name": color_name,
            "facet_row": facet_row,
            "facet_col": facet_col,
            # only send back colormap for categorical color dimension
            "plot_colors": chosen_color_map if isinstance(chosen_color_map, dict) else None,
            "plot_palette": chosen_palette,
            "reverse_palette":reverse_palette,
            "obs_filters": filters,
            "plot_order": order_res,
            "expression_scale": scale,
        }
