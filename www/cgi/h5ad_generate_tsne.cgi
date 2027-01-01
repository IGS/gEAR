#!/opt/bin/python3

"""
h5ad_generate_tsne.cgi - Compute neighbors/tSNE/UMAP for an analysis and render the requested plots.

Input: analysis_id, analysis_type, dataset_id, session_id, n_pcs, n_neighbors, random_state, genes_to_color,
       compute_neighbors, compute_tsne, compute_umap, plot_tsne, plot_umap (0/1 flags).
Output: JSON {success, missing_gene} plus "error" when a computation fails and "warning" when the
        tSNE perplexity was lowered to fit a small dataset; writes tSNE/UMAP PNGs.
"""

import cgi
import json
import os
import re
import sys
import traceback

import matplotlib
import scanpy as sc

original_stdout = sys.stdout
sys.stdout = open(os.devnull, 'w')

lib_path = os.path.abspath(os.path.join('..', '..', 'lib'))
sys.path.append(lib_path)
import geardb
from gear.analysis import get_analysis
from gear.colorblind import CONTINUOUS_CMAP, is_enabled, remove_colorblind_copies
from gear.expression_scale import (
    analysis_expression_scale,
    expression_color_map,
    index_raw_by_gene_symbol,
    save_figure,
    title_colorbars,
)
from gear.utils.embeddings import prefer_computed_embedding

# this is needed so that we don't get TclError failures in the underlying modules

matplotlib.use('Agg')

sc.settings.verbosity = 0

# scanpy's (and scikit-learn's) default tSNE perplexity
DEFAULT_TSNE_PERPLEXITY = 30


def respond(result):
    sys.stdout = original_stdout
    print('Content-Type: application/json\n\n')
    print(json.dumps(result))


def tsne_perplexity(n_obs):
    """scikit-learn requires perplexity < n_samples, so lower the default for very small datasets (e.g. bulk)."""
    return min(DEFAULT_TSNE_PERPLEXITY, max(n_obs - 1, 1))


def compute_error_message(step, n_obs, err):
    """User-facing message for a failed neighbors/tSNE/UMAP computation."""
    message = f"Could not compute {step} for this dataset ({n_obs} observations): {str(err).rstrip('.')}."
    if n_obs <= DEFAULT_TSNE_PERPLEXITY:
        message += (" tSNE and UMAP are meant for single-cell data with many cells, and may not work on"
                    " datasets with only a few samples, such as bulk RNA-seq.")
    return message


def normalize_genes_to_color(gene_list, chosen_genes):
    """Convert to case-insensitive.  Also will not add chosen gene if not in gene list."""
    case_insensitive_genes = [g for cg in chosen_genes for g in gene_list if cg.lower() == g.lower()]
    return case_insensitive_genes


def main():
    form = cgi.FieldStorage()
    analysis_id = form.getfirst('analysis_id')
    analysis_type = form.getfirst('analysis_type')
    dataset_id = form.getfirst('dataset_id')
    session_id = form.getfirst('session_id')

    n_pcs = int(form.getfirst('n_pcs'))
    n_neighbors = int(form.getfirst('n_neighbors'))
    random_state = int(form.getfirst('random_state'))
    genes_to_color = form.getfirst('genes_to_color')

    compute_neighbors = int(form.getfirst('compute_neighbors'))
    compute_tsne = int(form.getfirst('compute_tsne'))
    compute_umap = int(form.getfirst('compute_umap'))

    plot_tsne = int(form.getfirst('plot_tsne'))
    plot_umap = int(form.getfirst('plot_umap'))
    colorblind_mode = is_enabled(form.getfirst('colorblind_mode', ''))

    result = {"success": 0}

    ds = geardb.get_dataset_by_id(dataset_id)
    if not ds:
        print("No dataset found with that ID.", file=sys.stderr)
        respond(result)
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
        respond(result)
        return

    if genes_to_color:
        genes_to_color = genes_to_color.replace(' ', '')

        if ',' in genes_to_color:
            genes_to_color = genes_to_color.split(',')
        else:
            genes_to_color = [genes_to_color]

    adata = ana.get_adata()

    # primary or public analysis should not be overwritten
    # this will alter the analysis object save destination
    if ana.type == 'primary' or ana.type == 'public':
        ana.type = 'user_unsaved'

    dest_datafile_path = ana.dataset_path

    warning = None
    step = None
    try:
        if compute_neighbors == 1:
            step = "neighbors"
            sc.pp.neighbors(adata, n_pcs=n_pcs, n_neighbors=n_neighbors)

        if compute_tsne == 1:
            step = "tSNE"
            perplexity = tsne_perplexity(adata.n_obs)
            if perplexity < DEFAULT_TSNE_PERPLEXITY:
                warning = (f"tSNE perplexity was lowered from {DEFAULT_TSNE_PERPLEXITY} to {perplexity} because"
                           f" this dataset only has {adata.n_obs} observations.")
            sc.tl.tsne(adata, n_pcs=n_pcs, random_state=random_state, perplexity=perplexity)

        if compute_umap == 1:
            step = "UMAP"
            sc.tl.umap(adata, maxiter=500)
    except Exception as err:
        traceback.print_exc(file=sys.stderr)
        result['error'] = compute_error_message(step, adata.n_obs, err)
        respond(result)
        return

    # If any of the above steps were done, save the adata object
    if compute_neighbors == 1 or compute_tsne == 1 or compute_umap == 1:
        adata.write(dest_datafile_path)
    else:
        # Get from the dest_datafile_path
        adata = ana.get_adata()

    ## I don't see how to get the save options to specify a directory
    # sc.settings.figdir = 'whateverpathyoulike' # scanpy issue #73
    os.chdir(os.path.dirname(dest_datafile_path))

    missing_gene = None
    # Only gene colors show expression
    expression_scale = None

    def plot_embeddings(color_map, suffix=""):
        """Plot the requested embeddings, saved as figures/{tsne,umap}{suffix}.png"""
        plot_kwargs = {'color_map': color_map, 'show': False, 'return_fig': True}
        if genes_to_color:
            plot_kwargs['color'] = genes_to_color

        for name, plotter, plotted in (('tsne', sc.pl.tsne, plot_tsne), ('umap', sc.pl.umap, plot_umap)):
            if plotted == 1:
                prefer_computed_embedding(adata, name)
                fig = plotter(adata, **plot_kwargs)
                title_colorbars(fig, expression_scale)
                save_figure(fig, f"{name}{suffix}")

    # Only gene coloring uses a colormap, so that is the only case that gets a colorblind copy
    make_colorblind_copy = colorblind_mode and bool(genes_to_color)

    if genes_to_color:
        # Catch the error if any gene names are passed which aren't in the dataset
        try:
            adata.var = adata.var.reset_index().set_index('gene_symbol')
            # adata.raw must be indexed by gene symbol too, keeping its (unscaled) values
            index_raw_by_gene_symbol(adata)

            gene_symbols = adata.var.index.tolist()
            genes_to_color = normalize_genes_to_color(gene_symbols, genes_to_color)

            # Gene colors come from adata.raw (the logged values, before any scaling) when there is one;
            #  each colorbar names their scale (#1407)
            expression_scale = analysis_expression_scale(ds.log_transformation, adata,
                                                         use_raw=adata.raw is not None)

            # This can error like: ValueError: key "RFX7" is invalid! specify valid sample annotation
            # original color map: RdBu_r
            # Cells that don't express a gene are gray, as in the tSNE curations
            plot_embeddings(expression_color_map('YlOrRd', expression_scale))
            if make_colorblind_copy:
                plot_embeddings(expression_color_map(CONTINUOUS_CMAP, expression_scale), suffix="_colorblind")
        except ValueError as err:
            # scanpy seems to change this error string every release
            #print("DEBUG: error string:{0}".format(str(err)), file=sys.stderr)
            # DEBUG: error string:Given 'color': foobar is not a valid observation or var. Valid observations are: Index(['n_genes', 'n_counts'], dtype='object')
            m = re.search("\: (.+?) is not a valid", str(err))
            if m:
                missing_gene = m.group(1)   # group(1) is the name; groups() returned a tuple
            else:
                missing_gene = 'Unknown'
    else:
        plot_embeddings('YlOrRd')

    # Drop colorblind copies left from an earlier run, so they never show an outdated plot
    if not make_colorblind_copy:
        replotted = [name for name, plotted in (('tsne', plot_tsne), ('umap', plot_umap)) if plotted == 1]
        remove_colorblind_copies('figures', replotted)

    if missing_gene is None:
        result = {'success': 1, 'missing_gene': '', 'expression_scale': expression_scale}
    else:
        result = {'success': 0, 'missing_gene': missing_gene}

    if warning:
        result['warning'] = warning

    respond(result)


if __name__ == '__main__':
    main()

