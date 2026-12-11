/**
 * curator-config-defaults.js - The API's default for each curator setting that may be left out of a saved display (#1380).
 *
 * When a curator setting still has the value the API would use anyway, pruneDefaultConfig() in curator_common.js
 * drops it, so saved displays (dataset_display.plotly_config) only keep the choices that matter.
 *
 * Rules for these maps:
 * - List a key only if the API treats a missing key exactly like this value, AND the curator's own control starts
 *   at this value (reopening a display leaves a missing key at the control's default).
 * - null means "no value": a null or empty value is dropped.
 * - Leave out keys that must always be saved: axes, colorscale, the volcano/quadrant conditions, gene symbols,
 *   and settings whose curator default differs from the API default (e.g. heatmap "matrixplot": checked in the
 *   curator, false in the API).
 *
 * Each map is written as plain JSON, so tests/python/test_curator_config_defaults.py can read it and check it
 * against the API's defaults and the curator HTML.
 */

// Single-gene tSNE/UMAP/PCA static plots. API: single_gene_parser in www/api/resources/tsne_data.py
export const SINGLE_GENE_SCANPY_DEFAULTS = {
    "flip_x": false,
    "flip_y": false,
    "colorize_legend_by": null,
    "plot_by_group": null,
    "hide_group_nonmembers": false,
    "enforce_equal_aspect": false,
    "max_columns": null,
    "skip_gene_plot": false,
    "horizontal_legend": false,
    "marker_size": null,
    "expression_palette": "YlOrRd",
    "reverse_palette": false,
    "make_zero_gray": true,
    "two_way_palette": false,
    "center_around_median": false,
    "vmin": null,
    "vmax": null,
    "colors": {},
    "order": {},
    "obs_filters": {}
};

// Multigene tSNE/UMAP/PCA static plots. API: multi_gene_parser in www/api/resources/tsne_data.py
export const MULTIGENE_SCANPY_DEFAULTS = {
    "flip_x": false,
    "flip_y": false,
    "colorize_legend_by": null,
    "enforce_equal_aspect": false,
    "max_columns": null,
    "horizontal_legend": false,
    "marker_size": null,
    "expression_palette": "YlOrRd",
    "reverse_palette": false,
    "make_zero_gray": true,
    "center_around_median": false,
    "vmin": null,
    "vmax": null,
    "colors": {},
    "order": {},
    "obs_filters": {}
};

// Dotplot, heatmap and multigene violin plots. API: MGPlotlyData in www/api/resources/mg_plotly_data.py
export const GENES_AS_AXIS_DEFAULTS = {
    "secondary_col": null,
    "reverse_colorscale": false,
    "vmin": null,
    "vmax": null,
    "clusterbar_fields": [],
    "subsample_limit": 0,
    "center_around_zero": false,
    "cluster_obs": false,
    "cluster_genes": false,
    "flip_axes": false,
    "distance_metric": "euclidean",
    "hide_obs_labels": false,
    "hide_gene_labels": false,
    "stacked_violin": false,
    "violin_add_points": false,
    "plot_title": null,
    "legend_title": null,
    "sort_order": {},
    "obs_filters": {}
};

// Quadrant and volcano plots. API: MGPlotlyData in www/api/resources/mg_plotly_data.py
export const GENES_AS_DATA_DEFAULTS = {
    "de_test_algo": "t-test",
    "fold_change_cutoff": 2,
    "fdr_cutoff": 0.05,
    "include_zero_fc": true,
    "pvalue_threshold": 0.05,
    "lower_logfc_threshold": -1,
    "upper_logfc_threshold": 1,
    "adj_pvals": true,
    "annotate_nonsignificant": true,
    "plot_title": null,
    "legend_title": null
};
