#!/opt/bin/python3

"""
h5ad_identify_variable_genes.cgi - Normalize, log-transform and flag highly variable genes for an analysis.

Data that are already logged are not normalized or logged again (#1407): either the dataset is stored
logged (dataset.log_transformation), or gEAR logged it earlier (scanpy's adata.uns["log1p"] marker, left
by a spatial upload or an earlier run of this step).

The suggested genes (top_genes) are the most variable genes detected in at least 1% of cells, so genes
high in only a handful of cells (e.g. hemoglobin) aren't suggested for coloring the PCA and UMAP.

Input: analysis_id, analysis_type, dataset_id, session_id, norm_counts_per_cell, flavor, n_top_genes, min_mean,
       max_mean, min_dispersion, save_dataset (0/1).
Output: JSON {success, n_obs, n_genes, top_genes, normalized_and_logged (0/1), expression_scale};
        writes highly-variable-genes PNG.
"""

import cgi
import json
import os
import sys

import matplotlib
import numpy as np
import scanpy as sc

original_stdout = sys.stdout
sys.stdout = open(os.devnull, 'w')

lib_path = os.path.abspath(os.path.join('..', '..', 'lib'))
sys.path.append(lib_path)
import geardb
from gear import metadata_fields as mf
from gear.analysis import get_analysis
from gear.expression_scale import expression_scale

# this is needed so that we don't get TclError failures in the underlying modules
matplotlib.use('Agg')

sc.settings.verbosity = 0

# Suggested genes must be detected (expression above 0) in at least this fraction of cells
MIN_SUGGESTED_DETECTION = 0.01
N_SUGGESTED_GENES = 5

def main():
    form = cgi.FieldStorage()
    analysis_id = form.getfirst('analysis_id')
    analysis_type = form.getfirst('analysis_type')
    dataset_id = form.getfirst('dataset_id')
    session_id = form.getfirst('session_id')

    result = {"success": 0, "top_genes":""}

    ds = geardb.get_dataset_by_id(dataset_id)
    if not ds:
        print("No dataset found with that ID.", file=sys.stderr)
        result['success'] = 0
        sys.stdout = original_stdout
        print('Content-Type: application/json\n\n')
        print(json.dumps(result))
        return
    is_spatial = ds.dtype == "spatial"

    analysis_obj = None
    if analysis_id or analysis_type:
        analysis_obj = {
            'id': analysis_id if analysis_id else None,
            'type': analysis_type if analysis_type else None,
        }

    try:
        ana = get_analysis(analysis_obj, dataset_id, session_id, is_spatial=is_spatial)
    except Exception:
        print("Analysis for this dataset is unavailable.", file=sys.stderr)
        result['success'] = 0
        sys.stdout = original_stdout
        print('Content-Type: application/json\n\n')
        print(json.dumps(result))
        return

    norm_counts_per_cell = float(form.getfirst('norm_counts_per_cell'))
    flavor = form.getfirst('flavor')
    n_top_genes = form.getfirst('n_top_genes', None)
    min_mean = float(form.getfirst('min_mean'))
    max_mean = float(form.getfirst('max_mean'))
    min_dispersion = float(form.getfirst('min_dispersion'))
    save_dataset = int(form.getfirst('save_dataset'))

    adata = ana.get_adata()

    if n_top_genes:
        n_top_genes = int(n_top_genes)

    # primary or public analysis should not be overwritten
    # this will alter the analysis object save destination
    if ana.type == 'primary' or ana.type == 'public':
        ana.type = 'user_unsaved'

    dest_datafile_path = ana.dataset_path
    dest_directory = os.path.dirname(dest_datafile_path)

    if not os.path.exists(dest_directory):
        os.makedirs(dest_directory)

    # Per-cell normalize the data matrix and take the natural log, unless the data are already logged
    stored_logged = ds.log_transformation in mf.LOG_BASE_NAMES
    logged_by_gear = "log1p" in adata.uns
    normalized_and_logged = not (stored_logged or logged_by_gear)
    if normalized_and_logged:
        sc.pp.normalize_total(adata, target_sum=norm_counts_per_cell)
        sc.pp.log1p(adata)
    # scanpy records the base it logged with; None means the natural log
    log1p_base = adata.uns["log1p"].get("base") if "log1p" in adata.uns else None
    applied_log_base = "e" if log1p_base is None else f"{log1p_base:g}"
    adata.raw = adata

    # The "seurat" flavor un-logs the data to measure dispersion, using the base in scanpy's log1p marker
    # (natural log without one). For data stored as log2 or log10, give it the stored base for the call
    # only: the marker otherwise means gEAR logged the data.
    temporary_log_marker = False
    stored_base = mf.LOG_BASE_NAMES.get(ds.log_transformation)
    if stored_base in ("2", "10") and not logged_by_gear:
        base = mf.LOG_BASES[stored_base]
        dtype = adata.X.dtype if np.issubdtype(adata.X.dtype, np.floating) else np.float64
        # Values too high to un-log in this base (it would overflow) can't be logs in it, so they keep
        #  scanpy's natural-log default rather than crash
        if float(adata.X.max()) * np.log(base) < np.log(np.finfo(dtype).max):
            adata.uns["log1p"] = {"base": base}
            temporary_log_marker = True
        else:
            print(f"Values too high for the stored {ds.log_transformation}; dispersions assume a natural log",
                  file=sys.stderr)

    # SAdkins - For some reason, if adata is backed these will fail when a copy of adata.X is made by the function.
    try:
        if n_top_genes:
            sc.pp.highly_variable_genes(
                adata, flavor=flavor, n_top_genes=n_top_genes)
        else:
            sc.pp.highly_variable_genes(
                adata, flavor=flavor, min_mean=min_mean, max_mean=max_mean, min_disp=min_dispersion)
    finally:
        if temporary_log_marker:
            del adata.uns["log1p"]

    # Share of cells detecting each highly variable gene
    hvg_mask = adata.var['highly_variable'].to_numpy()
    detected = np.asarray((adata[:, hvg_mask].X > 0).sum(axis=0)).ravel()
    hvg_detection = dict(zip(adata.var_names[hvg_mask], detected / adata.n_obs))

    ## I don't see how to get the save options to specify a directory
    os.chdir(os.path.dirname(dest_datafile_path))
    sc.pl.highly_variable_genes(adata, save=".png")

    if save_dataset:
        adata.write(dest_datafile_path)

    ## actually do the filter so we can get the shape
    adata = adata[:, adata.var['highly_variable']]

    (n_obs, n_genes) = adata.shape

    # Suggest the most variable genes (best normalized dispersion) that enough cells detect to show
    #  up when they color a plot
    highly_variable = adata.var[adata.var.highly_variable]
    widely_detected = np.array([hvg_detection[name] >= MIN_SUGGESTED_DETECTION for name in highly_variable.index],
                               dtype=bool)
    highly_variable_genes = (highly_variable[widely_detected]
                             .sort_values('dispersions_norm', ascending=False)
                             .gene_symbol[:N_SUGGESTED_GENES])

    top_genes = ", ".join(highly_variable_genes)

    result["success"] = 1
    result["n_obs"] = n_obs
    result["n_genes"] = n_genes
    result["top_genes"] = top_genes
    result["normalized_and_logged"] = int(normalized_and_logged)
    result["expression_scale"] = expression_scale(ds.log_transformation, applied_log_base=applied_log_base)

    sys.stdout = original_stdout
    print('Content-Type: application/json\n\n')
    print(json.dumps(result))


if __name__ == '__main__':
    main()
