"""
mg_plotly_data.py - Generate multigene Plotly charts for a dataset.

Serves /plot/<dataset_id>/mg_plotly in www/api/api.py. Supports dotplot,
heatmap, mg_violin, volcano, and quadrant plots.
"""

import base64
import json
import sys  # for debug prints

import gear.metadata_fields as mf
import gear.mg_plotting as mg
import geardb
import numpy as np
import pandas as pd
import scipy.sparse
from flask import request
from flask_restful import Resource
from gear.colorblind import CONTINUOUS_CMAP
from gear.mg_plotting import PlotError
from gear.utils.resource_limits import catch_memory_error
from plotly.utils import PlotlyJSONEncoder

from .common import (
    clip_expression_values,
    create_projection_adata,
    get_adata_from_analysis,
    get_spatial_adata,
    order_by_time_point,
    parse_color_bounds,
)

# SAdkins - 2/15/21 - This is a list of datasets already log10-transformed where if selected will use log10 as the default dropdown option
# This is meant to be a short-term solution until more people specify their data is transformed via the metadata
# Since #390 the transformation is stored in dataset.log_transformation; this list is only used for
#  datasets that don't have it yet (NULL), and goes away once those are backfilled (#1385).
LOG10_TRANSFORMED_DATASETS = [
"320ca057-0119-4f32-8397-7761ea084ed1"
, "df726e89-b7ac-d798-83bf-2bd69d7f3b52"
, "bad48d04-db27-26bc-2324-e88506f751fd"
, "dbd715bf-778a-4923-6fe7-c587987cdb00"
, "c8d99d13-394f-a87f-5d3a-395968fdb619"
, "bee735e5-d180-332c-7892-dd751dd76bb8"
, "c4f16a12-9e98-47be-4335-b8321282919e"
, "17a07bf4-b41a-d9c3-9aa7-b4729390f57a"
, "6a0a2bca-0f86-59d0-4e3d-4457be3a71ff"
, "39e01b71-415f-afa7-0c64-f0e996be0fb7"
, "6482c608-a6bd-d8b1-6bc1-5b53c34ed61c"
, "0c5a4c18-c2a9-930c-6e52-ef411f54eb67"
, "3c02d449-61ab-4bcd-f100-5f5937b1794e"
, "23e3797f-3016-8142-cbe8-69b03131ad95"
, "b16eeb8d-d68e-c7c9-9dc9-a3f4821e9192"
, "b96f448a-315d-549d-6e8a-83cdf1ce1b5c"
, "b0420910-a0fa-e920-152d-420b6275d3af"
, "f1ce4e63-3577-8020-8307-e88f1fb98953"
, "2f79f784-f7f7-7dc3-9b3e-4c87a4346d91"
, "c32835d3-cac4-bb0e-a90a-0b41dec6617a"
, "48bab518-439e-4a17-b868-6b225abf2c73"    # Carlo dataset
, "1b12dde9-1762-7564-8fbd-1b07b750505f"
, "a2dd9f06-5223-0779-8dfc-8dce7a3897e1"
, "f7de7db2-b4cb-ebe3-7f1f-b278f46f1a7f"
, "e34fa5c6-1083-cacb-eedf-23f59f2e005f"
, "0c5fb6b0-31ab-6bfc-075d-76756ccd56b4"
, "a183b2e6-ab38-458a-52a6-5eb014d073da"
, "c4f16a12-9e98-47be-4335-b8321282919e"
, "2a25e445-2776-8913-076f-9a147a43e8b4"
, "2786d849-f11c-2de6-b22e-12c940aafe07"
, "2e3423b3-74db-d436-8357-abb3031d47e9"
, "4cb2ac62-c283-86a9-83cb-2c1b381948f2"
, "d0659d69-1a33-8b84-252c-f7ded46aa3d6"
, "cee5325d-434f-fefe-d2e6-e0be39421951"    # Unsure if log2 or log10 but necessary for correct output
, "34f8f131-8158-db83-7df9-db9003797dff"    # same as above
, "7ddb4965-e710-faf7-ee26-4ce95d7602a8"    # same as above
, "f122cac5-c79f-8ea2-166e-42415916db11"    # ""
, "173ab634-a2b1-87bc-f1ef-d288de0bcd1a"    # ""
, "80eadbe6-49ac-8eaf-f2fb-e07706cf117b"    # HRP dataset
]

CLUSTER_LIMIT = 5000

def _number_param(req: dict, name: str, default: float) -> float:
    """
    Read a numeric request option. An empty value (the curator sends "" for a blank field, and null for
    one that is not a number) uses the default; anything else that is not a number raises PlotError.
    """
    value = req.get(name)
    if value is None or value == "":
        return default
    try:
        return float(value)
    except (TypeError, ValueError):
        raise PlotError(f"Option '{name}' must be a number, not '{value}'.")


class MGPlotlyData(Resource):
    """Resource for retrieving data from h5ad to be used to draw charts on UI.
    Parameters
    ----------
    gene_symbols: str
        Genes to search in adata.
    plot_type: str
        Plot type (heatmap, mg_violin, volcano)
    Returns
    -------
    dict
        Plot data
    """

    @catch_memory_error()
    def post(self, dataset_id):
        """
        Build a multigene Plotly figure from the request options.

        Main request body keys: plot_type, gene_symbols, analysis, obs_filters,
        primary_col, secondary_col, sort_order, colorscale, vmin, vmax, plus plot-type-specific
        options (heatmap clustering, volcano/quadrant comparison conditions and cutoffs).

        Returns:
            dict: "success" and "message", plus "plot_json" (Plotly figure) or, when
            return_image is set, a base64 "image" and "image_format".
        """
        session_id = request.cookies.get('gear_session_id')
        req = request.get_json()
        if not req:
            return {
                "success": -1,
                'message': "No JSON body provided."
            }
        analysis = req.get('analysis', None)
        plot_type = req.get('plot_type')
        gene_symbols = req.get('gene_symbols', [])
        filters = req.get('obs_filters', {})    # Dict of lists
        primary_col = req.get('primary_col', None)
        secondary_col = req.get('secondary_col', None)
        sort_order = req.get('sort_order', {})
        colorscale = req.get('colorscale', None)    # If None, this can override the "reverse_colorscale" param by using defaults.
        reverse_colorscale = req.get('reverse_colorscale', False)
        vmin = req.get('vmin', None)    # User-defined colorscale minimum (dotplot and heatmap)
        vmax = req.get('vmax', None)    # User-defined colorscale maximum (dotplot and heatmap)
        # Heatmap opts
        clusterbar_fields = req.get('clusterbar_fields', [])
        subsample_limit = req.get('subsample_limit', 0)
        matrixplot = req.get('matrixplot', False)
        center_around_zero = req.get('center_around_zero', False)
        cluster_obs = req.get('cluster_obs', False)
        cluster_genes = req.get('cluster_genes', False)
        flip_axes = req.get('flip_axes', False)
        distance_metric = req.get('distance_metric', "euclidean")
        hide_obs_labels = req.get('hide_obs_labels', False)
        hide_gene_labels = req.get('hide_gene_labels', False)
        # Quadrant plot options
        compare_group1 = req.get("compare1_condition", None)
        compare_group2 = req.get("compare2_condition", None)
        include_zero_fc = req.get("include_zero_fc", True)
        try:
            fc_cutoff = _number_param(req, "fold_change_cutoff", 2)
            fdr_cutoff = _number_param(req, "fdr_cutoff", 0.05)
            # Volcano plot options
            pval_threshold = _number_param(req, "pvalue_threshold", 0.05)
            lower_logfc_threshold = _number_param(req, "lower_logfc_threshold", -1)
            upper_logfc_threshold = _number_param(req, "upper_logfc_threshold", 1)
        except PlotError as pe:
            return {
                'success': -1,
                'message': str(pe),
            }
        try:
            vmin, vmax = parse_color_bounds(vmin, vmax)
        except ValueError as ve:
            return {
                'success': -1,
                'message': str(ve),
            }
        query_condition = req.get('query_condition', None)
        ref_condition = req.get('ref_condition', None)
        de_test_algo = req.get("de_test_algo", "t-test")
        use_adj_pvals = req.get('adj_pvals', True)
        annotate_nonsignificant = req.get('annotate_nonsignificant', True)
        # Violin plot options
        stacked_violin = req.get('stacked_violin', False)
        violin_add_points = req.get('violin_add_points', False)
        # Misc options
        title = req.get('plot_title', None)
        legend_title = req.get('legend_title', None)
        projection_id = req.get('projection_id', None)    # projection id of csv output
        expression_min_clip = req.get('expression_min_clip', None)
        colorblind_mode = req.get('colorblind_mode', False)
        return_image = req.get('return_image', False)   # Whether to return a base64 encoded image string in the response for direct use in the frontend

        kwargs = req.get("custom_props", {})    # Dictionary of custom properties to use in plot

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
        except Exception as e:
            return {
                "success": -1,
                'message': str(e)
            }

        # Apply transformations
        if expression_min_clip is not None:
            adata = clip_expression_values(adata, min_clip=expression_min_clip)

        adata.obs = order_by_time_point(adata.obs)

        # get a map of all levels for each column
        columns = adata.obs.select_dtypes(include="category").columns.tolist()

        if 'replicate' in columns:
            columns.remove('replicate')

        # remove _colors columns
        columns = [col for col in columns if not col.endswith('_colors')]

        # Remove any columns that are have more than 50 unique values
        # These are likely not categorical columns (i.e. barcodes) and can cause issues with the composite index
        for col in columns:
            if len(adata.obs[col].unique()) > 50:
                columns.remove(col)

        if not columns:
            return {
                "success": -1,
                "message": "There are no categorical-datatype conditions found in this dataset."
            }

        # Ensure datasets are not doubly log-transformed (#1385). log_base is the log scale the values
        #  are already on ("e", "2" or "10"), or None for unlogged values, which the plots log2(x+1)-transform.
        log_base = mf.LOG_BASE_NAMES.get(ds.log_transformation)
        if ds.log_transformation is None and dataset_id in LOG10_TRANSFORMED_DATASETS:
            log_base = "10"
        de_log_base = log_base

        # Projected pattern weights aren't expression values, so they are never transformed. They keep
        #  their earlier treatment: labeled as log10 in the plots, and passed to the differential
        #  expression tests as they are ("e" needs no conversion to natural log).
        if projection_id:
            log_base = "10"
            de_log_base = "e"

        success = 1
        message = ""

        if projection_id:
            try:
                adata = create_projection_adata(adata, dataset_id, projection_id)
                # For plots where var.index is used, we need to assign that a name (currently empty)
                adata.var.index = adata.var.index.rename("index")
            except PlotError as pe:
                return {
                    'success': -1,
                    'message': str(pe),
                }

        # Success levels
        # -1 Failure
        # 1 Success
        # 2 Warning - duplicate genes found
        # 3 Warning - One or more genes could not be processed
        # NOTE: The success level in a warning can be overridden by another warning or error

        # delete all "None" values from the gene_symbols list
        # These are genes that did not map in the orthology mapping
        gene_symbols = [gene for gene in gene_symbols if gene]

        # TODO: How to deal with a gene mapping to multiple Ensemble IDs
        try:
            if not gene_symbols and plot_type in ["dotplot", "heatmap", "mg_violin"]:
                raise PlotError('Must pass in some genes before creating a plot of type {}'.format(plot_type))

            if len(gene_symbols) == 1 and plot_type == "heatmap":
                raise PlotError('Heatmaps require 2 or more genes from the input to be directly found or mapped to orthologs in the dataset.')

            # Some datasets have multiple ensemble IDs mapped to the same gene.
            # Drop dups to prevent out-of-bounds index errors downstream
            gene_filter, success, message = mg.create_dataframe_gene_mask(adata.var, gene_symbols)
        except PlotError as pe:
            return {
                'success': -1,
                'message': str(pe),
            }

        # ADATA - Observations are rows, genes are columns
        try:
            selected = adata.to_memory()
        except Exception:
            # The "try" may fail for projections as it is already in memory
            selected = adata

        # convert adata.X to a dense matrix if it is sparse
        # This prevents potential downstream issues
        if scipy.sparse.issparse(selected.X):
            selected.X = selected.X.toarray() # type: ignore
        else:
            selected.X = np.asarray(selected.X)


        # These plot types filter to only the specific genes.
        # The other plot types use all genes and rather annotate the specific ones.
        if plot_type in ['dotplot', 'heatmap', 'mg_violin'] and gene_filter is not None:
            selected = selected[:, gene_filter]

            try:
                if plot_type == "heatmap" and len(selected.var) == 1:
                    raise PlotError("Only one gene from the searched gene symbol was found in dataset.  The heatmap option requires at least 2 genes to plot.")
            except PlotError as pe:
                return {
                    "success": -1,
                    "message": str(pe)
                }
            # Get a list of sorted ensembld IDs based on the specified gene symbol order
            ensm_to_gene = selected.var.to_dict()["gene_symbol"]
            # Since genes were restricted to one Ensembl ID we can invert keys and vals
            gene_to_ensm = {y:x for x,y in ensm_to_gene.items()}

            # Collect all genes from the unfiltered dataset
            dataset_genes = adata.var['gene_symbol'].unique().tolist()
            # Gene symbols list may have genes not in the dataset.
            normalized_genes_list, _found_genes = mg.normalize_searched_genes(dataset_genes, gene_symbols)

            # deduplicate normalized_genes_list
            normalized_genes_list = list(dict.fromkeys(normalized_genes_list))

            # Sort ensembl IDs based on the gene symbol order
            sorted_ensm = map(lambda x: gene_to_ensm[x], normalized_genes_list)

        try:
            # Reorder the categorical values in the observation dataframe
            sort_fields = []
            if sort_order:
                # Ensure selected primary and secondary columns are in the correct order
                if primary_col:
                    sort_fields.append(primary_col)
                if secondary_col and secondary_col != primary_col:
                    sort_fields.append(secondary_col)

                # Now reorder the dataframe
                for key in sort_fields:
                    if key not in selected.obs:
                        raise PlotError(f"Sort order series {key} not found in observation metadata for dataset. Please update curation.")

                    col = selected.obs[key]
                    try:
                        # Some columns might be numeric, therefore
                        # we don't want to reorder these
                        # ! This will pass on cases where the sort value is not in the column. Will be handled in the "filter" section
                        reordered_col = col.cat.reorder_categories(
                            sort_order[key], ordered=True)
                        selected.obs = selected.obs.copy()
                        selected.obs[key] = reordered_col
                    except Exception:
                        pass

            # Filter dataframe on the chosen observation filters
            if filters:
                # Levels each sort column has before filtering, to tell a stale curation (level not in the
                # dataset) from a level that the filters left with no data
                dataset_levels = {
                    key: set(selected.obs[key].cat.categories)
                    for key in sort_fields
                    if isinstance(selected.obs[key].dtype, pd.CategoricalDtype)
                }

                for field in filters.keys():
                    values = filters[field]

                    if field not in selected.obs:
                        raise PlotError(f"Filter series {field} not found in observation metadata for dataset. Please update curation")

                    # The curator lists missing values as an "NA" level (see h5ad.py), so fill them with "NA"
                    # to let the filter select them
                    col = selected.obs[field]
                    if "NA" in values and col.isna().any():
                        if isinstance(col.dtype, pd.CategoricalDtype) and "NA" not in col.cat.categories:
                            col = col.cat.add_categories("NA")
                        obs = selected.obs.copy()
                        obs[field] = col.fillna("NA")
                        selected.obs = obs

                    mask = selected.obs[field].isin(values)
                    selected = selected[mask, :]

                    # Put the chosen levels in the saved sort order (levels not in it go last)
                    # Mostly for fixing the order of the heatmap clusterbars
                    if sort_order and field in sort_order:
                        ordered = [val for val in sort_order[field] if val in values]
                        filters[field] = ordered + [val for val in values if val not in ordered]

                # if the filters are empty, return an empty dataframe
                if selected.shape[0] == 0:
                    return {
                        "success": -1,
                        "message": "No data found for the selected filters."
                    }

                # Do another sort, this time by the filters
                # Filtering the dataset may unsort the original sort we did.
                # This is in case the filter key has less categories than the provided sort key
                for key in sort_fields:
                    # Only filtered columns need re-sorting; the UI only sends filters for the columns the user filtered on.
                    # Unfiltered sort columns keep the order set above.
                    if key not in filters:
                        continue

                    col = selected.obs[key]
                    if not isinstance(col.dtype, pd.CategoricalDtype):
                        continue

                    missing = [val for val in filters[key] if val not in col.cat.categories]
                    # A level not in the dataset at all means the curation was made before the dataset was
                    # reloaded with different labels
                    if any(val not in dataset_levels.get(key, set()) for val in missing):
                        raise PlotError(f"At least one value for filter series {key} is not found in the observation metadata in the dataset. Please update curation.")
                    # Otherwise the other filters left a chosen level with no data
                    if missing:
                        raise PlotError("No data found for the selected filters ({}: {}). Try removing some filters.".format(
                            key, ", ".join(str(val) for val in missing)))

                    reordered_col = col.cat.reorder_categories(
                        filters[key], ordered=True)
                    selected.obs = selected.obs.copy()
                    selected.obs[key] = reordered_col
        except PlotError as pe:
            return {
                'success': -1,
                'message': str(pe),
            }

        var_index = selected.var.index.name

        if plot_type == "volcano":
            try:
                key, query_val, ref_val = mg.validate_volcano_conditions(selected.obs, query_condition, ref_condition)
                df = mg.prep_volcano_dataframe(selected
                    , key
                    , query_val
                    , ref_val
                    , de_test_algo
                    , de_log_base
                    , use_adj_pvals
                    , pval_threshold
                    , [lower_logfc_threshold, upper_logfc_threshold]
                    )
            except PlotError as pe:
                return {
                    'success': -1,
                    'message': str(pe),
                }

            downcolor = None
            upcolor = None
            # Use reversed "cividis" colorscheme
            if colorblind_mode:
                downcolor = "rgb(254, 232, 56)"
                upcolor = "rgb(0, 34, 78)"

            # Volcano plot expects specific parameter names (unless we wish to change the options)
            fig = mg.create_volcano_plot(df
                , query_val
                , ref_val
                , pval_threshold
                , [lower_logfc_threshold, upper_logfc_threshold]
                , use_adj_pvals
                , downcolor
                , upcolor
                )

            if gene_symbols:
                dataset_genes = df['gene_symbol'].unique().tolist()
                normalized_genes_list, _found_genes = mg.normalize_searched_genes(dataset_genes, gene_symbols)
                mg.add_gene_annotations_to_volcano_plot(fig, normalized_genes_list, annotate_nonsignificant)

        elif plot_type == "quadrant":
            # Get list of normalized genes before dataframe filtering takes place
            if gene_symbols:
                dataset_genes = adata.var['gene_symbol'].unique().tolist()
                normalized_genes_list, _found_genes = mg.normalize_searched_genes(dataset_genes, gene_symbols)
            try:
                key, control_val, compare1_val, compare2_val = mg.validate_quadrant_conditions(selected.obs, ref_condition, compare_group1, compare_group2)
                df = mg.prep_quadrant_dataframe(selected
                        , key
                        , control_val
                        , compare1_val
                        , compare2_val
                        , de_test_algo
                        , fc_cutoff
                        , fdr_cutoff
                        , include_zero_fc
                        , de_log_base
                        )
            except PlotError as pe:
                return {
                    'success': -1,
                    'message': str(pe),
                }

            colorscale = mg.COLORBLIND_SWATCH if colorblind_mode else None

            fig = mg.create_quadrant_plot(df, control_val, compare1_val, compare2_val, colorscale)
            # Annotate selected genes
            if gene_symbols:
                genes_not_found, genes_none_none = mg.add_gene_annotations_to_quadrant_plot(fig, normalized_genes_list)
                if genes_not_found:
                    success = 2
                    message += "<li>One or more genes did not pass cutoff filters to be in the plot: {}</li>".format(', '.join(genes_not_found))
                if genes_none_none:
                    success = 2
                    message += "<li>One or more genes had no fold change in both comparisons and will not be annotated: {}</li>".format(', '.join(genes_none_none))

        elif plot_type == "dotplot":
            df = selected.to_df()

            # Sort Ensembl ID columns by the gene symbol order
            df = df[sorted_ensm]

            if not primary_col:
                return {
                    'success': -1,
                    'message': "The 'primary_col' option required for dot plots."
                }

            groupby_filters = [primary_col]
            if secondary_col and not primary_col == secondary_col:
                groupby_filters.append(secondary_col)

            for gb in groupby_filters:
                df[gb] = selected.obs[gb]

            # 1) Flatten to long-form
            # 2) Create a gene symbol column by mapping to the Ensembl IDs
            df = df.melt(id_vars=groupby_filters)

            # Add "gene_symbol" as a column, make it categorical to ensure the sort order is preserved when melted
            df["gene_symbol"] = df[var_index].map(ensm_to_gene).astype('category')
            df["gene_symbol"] = df["gene_symbol"].cat.reorder_categories(
                        normalized_genes_list, ordered=True)
            df = df.sort_values(by=["gene_symbol"])

            # Percent of all cells in this group where the gene has expression
            def percent(row):
                return round(len([num for num in row if num > 0]) / len(row) * 100, 2)

            groupby = ["gene_symbol"]
            groupby.extend(groupby_filters)

            # drop Ensembl ID index since it may not aggregate and throw warnings
            df = df.drop(columns=[var_index])

            grouped = df.groupby(groupby, observed=True)
            df = grouped.agg({
                'value': ['mean', 'count', percent]
            }).fillna(0).reset_index()
            # Rename the columns for clarity (reduces multi-column index to single level)
            df.columns = ['_'.join(filter(None, col)).strip('_') for col in df.columns.to_numpy()]
            df = df.rename(columns={'value_mean': 'mean', 'value_count': 'count', 'value_percent': 'percent'})

            # Reverse Cividis so that dark is higher expression
            if colorblind_mode:
                colorscale = CONTINUOUS_CMAP

            try:
                fig = mg.create_dot_plot(df, groupby_filters, log_base, title, colorscale, reverse_colorscale,
                                         non_interactive=return_image, vmin=vmin, vmax=vmax)
            except PlotError as pe:
                return {
                    'success': -1,
                    'message': str(pe),
                }

        elif plot_type == "heatmap":

            # Filter genes and slice the adata to get a dataframe
            # with expression and its observation metadata
            df = selected.to_df()

            # Sort Ensembl ID columns by the gene symbol order
            df = df[sorted_ensm]

            # Enabling subsampling to deal with potential memory issues for clustering.
            # If clustering on observations, limit samples to CLUSTER_LIMIT or fewer
            # If a subsampling limit was set, sample based on the min of these two values
            if subsample_limit > len(df) or subsample_limit == 0:
                subsample_limit = len(df)
            if cluster_obs and len(df) > CLUSTER_LIMIT:
                subsample_limit = min(subsample_limit, CLUSTER_LIMIT)
            df = df.sample(subsample_limit, random_state=1)

            # Preserve per-observation identity through the melt/pivot below so that
            # individual samples sharing the same groupby/clusterbar values are not
            # averaged together (that aggregation should only happen for matrixplots).
            obs_id_col = "__obs_id__"
            df[obs_id_col] = df.index.astype(str)

            groupby_filters = []
            if primary_col:
                groupby_filters.append(primary_col)
            if secondary_col and not primary_col == secondary_col:
                groupby_filters.append(secondary_col)

            # Clusterbar field handling
            if matrixplot:
                # In matrixplots, only primary/secondary groups can have clusterbars
                # These will be added to the dataframe later
                for field in clusterbar_fields:
                    if field not in groupby_filters:
                        return {
                            'success': -1,
                            'message': f"Clusterbar field '{field}' must be included in the primary or secondary groupings."
                        }
            else:
                # Add clusterbar fields to the dataframe
                for cf in clusterbar_fields:
                        df[cf] = selected.obs[cf]

            for gb in groupby_filters:
                if gb not in df:
                    df[gb] = selected.obs[gb]

            id_vars = groupby_filters + clusterbar_fields
            id_vars = list(set(id_vars))
            melt_id_vars = list(set(id_vars + [obs_id_col]))

            # 1) Flatten to long-form
            # 2) Create a gene symbol column by mapping to the Ensembl IDs
            df = df.melt(id_vars=melt_id_vars)

            # Add "gene_symbol" as a column, make it categorical to ensure the sort order is preserved when melted
            df["gene_symbol"] = df[var_index].map(ensm_to_gene).astype('category')
            df["gene_symbol"] = df["gene_symbol"].cat.reorder_categories(
                        normalized_genes_list, ordered=True)
            df = df.sort_values(by=["gene_symbol"])

            # drop Ensembl ID index since it may not aggregate and throw warnings
            df = df.drop(columns=[var_index])

            # Groupby to remove the replicates
            if matrixplot:
                if not primary_col:
                    return {
                        'success': -1,
                        'message': "A primary grouping is required for matrixplots. Please update this curation"
                    }
                df = df.drop(columns=[obs_id_col])
                groupby = ["gene_symbol"]
                groupby.extend(groupby_filters)
                grouped = df.groupby(groupby, observed=True)
                df = grouped.mean() \
                    .dropna() \
                    .reset_index()
            # Sort based on the specified sort order
            df = df.sort_values(by=id_vars)

            # Reverse Cividis so that dark is higher expression
            if colorblind_mode:
                colorscale = "cividis"
                reverse_colorscale = True   # Adding _r to colorscale also works, but this plays on the trace options already added.

            # "df" must be obs label for rows and genes for cols only
            try:
                fig = mg.create_heatmap(df
                    , groupby_filters
                    , clusterbar_fields
                    , log_base
                    , cluster_obs
                    , cluster_genes
                    , flip_axes
                    , center_around_zero
                    , distance_metric
                    , colorscale
                    , reverse_colorscale
                    , title
                    , hide_obs_labels
                    , hide_gene_labels
                    , None if matrixplot else obs_id_col
                    , colorblind=bool(colorblind_mode)
                    , vmin=vmin
                    , vmax=vmax
                    )
            except PlotError as pe:
                return {
                    'success': -1,
                    'message': str(pe),
                }

        elif plot_type == "mg_violin":
            df = selected.to_df()

            # Sort Ensembl ID columns by the gene symbol order
            df = df[sorted_ensm]

            if not primary_col:
                return {
                    'success': -1,
                    'message': "The 'primary_col' option required for violin plots."
                }

            groupby_filters = [primary_col]
            if secondary_col and not primary_col == secondary_col:
                groupby_filters.append(secondary_col)

            for gb in groupby_filters:
                df[gb] = selected.obs[gb]

            # 1) Flatten to long-form
            # 2) Create a gene symbol column by mapping to the Ensembl IDs
            df = df.melt(id_vars=groupby_filters)

            # Add "gene_symbol" as a column, make it categorical to ensure the sort order is preserved when melted
            df["gene_symbol"] = df[var_index].map(ensm_to_gene).astype('category')
            df["gene_symbol"] = df["gene_symbol"].cat.reorder_categories(
                        normalized_genes_list, ordered=True)

            # This is a bit redundant for regular violin plots, which sort correctly without sorting by the "groupby_fields"
            # But the stacked violin plot does not respect the sorted order of the categories after melting, so we need to sort again
            sortby_fields = ["gene_symbol"]
            sortby_fields.extend(groupby_filters)
            df = df.sort_values(by=sortby_fields)

            violin_func = mg.create_stacked_violin_plot if stacked_violin else mg.create_violin_plot

            # One distinct colorblind-friendly color per gene/group (gear.colorblind)
            if colorblind_mode:
                colorscale = mg.COLORBLIND_SWATCH

            fig = violin_func(df
                , groupby_filters
                , log_base
                , colorscale
                , reverse_colorscale
                , non_interactive=return_image
                )

            # Add jitter-based args (to make beeswarm plot)
            if violin_add_points:
                fig.update_traces(
                    jitter=0.25
                    , points="all"
                    , pointpos=0
                    , marker=dict(
                        color="#000000"
                        , size = 6 if len(groupby_filters) == 1 else 3
                    )
                )
        else:
            return {
                'success': -1,
                'message': "Plot type {} is not a valid multi-gene plot option".format(plot_type)
            }

        # Close adata so that we do not have a stale opened object
        if adata.isbacked:
            adata.file.close()

        fig.update_layout(autosize=True)

        # change background to pure white
        # Heatmap/Clustergram already does this, but this option adds extra ticks
        if not plot_type == "heatmap":
            fig.update_layout(
                template="simple_white"
            )

        # Title is addressed in the creation of dotplot subplots
        # But we can add it here for other plots
        if title and plot_type not in ["heatmap", "dotplot"]:
            fig.update_layout(
                title={
                    "text":title
                    ,"x":0.5
                    ,"xref":"paper"
                    ,"y":0.9
                }
            )

        if legend_title:
            fig.update_layout(
                legend={
                    "title":{
                        "text":legend_title
                    }
                }
            )

        # Change plot elements to indicuate projections instead of genes
        if projection_id:
            fig.update_layout(
                legend_title_text=fig.layout.legend.title.text.replace("gene", "projection").replace("Gene", "Projection") if fig.layout.legend.title.text else None
                , title_text=fig.layout.title.text.replace("gene", "projection").replace("Gene", "Projection") if fig.layout.title.text else None
            )
            fig.for_each_xaxis(
                lambda a: a.update(
                    title={
                        "text": a.title.text.replace("gene", "projection").replace("Gene", "Projection") if a.title.text else None

                    }
                )
            )
            fig.for_each_yaxis(
                lambda a: a.update(
                    title={
                        "text": a.title.text.replace("gene", "projection").replace("Gene", "Projection") if a.title.text else None

                    }
                )
            )

        # Pop any default height and widths being added
        fig["layout"].pop("height", None)   # type: ignore
        fig["layout"].pop("width", None)    # type: ignore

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

        # NOTE: With volcano plots, the Chrome "devtools" cannot load the JSON response occasionally
        return {
            "success": success
            , "message": message
            , 'plot_json': json.loads(plot_json)
        }
