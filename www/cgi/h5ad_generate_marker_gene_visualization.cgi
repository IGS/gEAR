#!/opt/bin/python3

"""
h5ad_generate_marker_gene_visualization.cgi - Plot a dotplot and stacked violin for chosen marker genes.

Input: analysis_id, analysis_type, dataset_id, session_id, marker_genes (JSON list of gene symbols).
Output: JSON {success}; writes dotplot/stacked-violin 'goi.png' images next to the analysis file.
"""

import cgi
import json
import os
import sys

import matplotlib
import scanpy as sc

original_stdout = sys.stdout
sys.stdout = open(os.devnull, 'w')

lib_path = os.path.abspath(os.path.join('..', '..', 'lib'))
sys.path.append(lib_path)
import geardb
from gear.analysis import get_analysis
from gear.colorblind import CONTINUOUS_CMAP, is_enabled, remove_colorblind_copies
from gear.expression_scale import analysis_expression_scale, with_scale

# this is needed so that we don't get TclError failures in the underlying modules

matplotlib.use('Agg')
sc.settings.verbosity = 0

def normalize_marker_genes(gene_list, chosen_genes):
    """Convert to case-insensitive.  Also will not add chosen gene if not in gene list."""
    case_insensitive_genes = [g for cg in chosen_genes for g in gene_list if cg.lower() == g.lower()]
    return case_insensitive_genes

def main():
    form = cgi.FieldStorage()
    analysis_id = form.getfirst('analysis_id')
    analysis_type = form.getfirst('analysis_type')
    dataset_id = form.getfirst('dataset_id')
    session_id = form.getfirst('session_id')
    result = {"success": 0}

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

    marker_genes = json.loads(form.getfirst('marker_genes'))
    colorblind_mode = is_enabled(form.getfirst('colorblind_mode', ''))

    # client may send empty string when generating marker
    # gene visualizations more than once
    marker_genes = list(filter(lambda x: x != '', marker_genes))

    adata = ana.get_adata()
    cluster_method = 'louvain'

    if ana.type == 'primary':
        ## dirty hack for BICCN dataset customization
        # BICCN Mini-Atlas (Integrated)
        if dataset_id in ['4fbd43e2-f301-42d8-a61d-a5dd5bf720e7',
                          '7feba96b-816f-4154-8a3d-9f578acdf6c7',
                          'f70f6499-a319-4346-aca5-79d88e48744e',
                          '9682c015-9bb7-4307-bd7f-05abcd5d82b4']:
            cluster_method = 'joint_cluster_round4_annot'
                            # BICCN Mini-Atlas (Transcript)
        elif dataset_id in ['495d68ba-9c05-4f5a-8b39-fb62291ae205',
                            'bf902ed4-b163-4495-85fa-eea46e4d5670',
                            '0de50971-6518-4bee-a860-fc12cac8e623',
                            '72b8e735-6ac2-4e0d-919a-c989994f8be1',
                            '8eb9cd46-a5c8-40e6-983b-8809eb1201cc',
                            # Motor Cortex Cross Species
                            'aab7a4ac-a569-4d6e-9173-23a48950231f',
                            '4dffa5fd-e369-407c-abd1-d18b9f99a039',
                            'c4435959-a774-4689-865e-5ed0678aacdd',
                            '12545384-48b1-454b-a210-8781ca3e2230',
                            'dd7e9b4b-b127-4447-8d41-9fd16c954119',
                            'fcd8186e-f26f-493e-acc2-19e49edae191',
                            # Motor Cortex Merged Species
                            '071f042d-1b2c-4c2f-b330-248c9f5b58a1',
                            '2d7d38a6-7e17-40a7-bbc1-016afd2e5ec9',
                            'debbff92-dbe4-4b61-8cc8-b19d45ddf1d4'
        ]:
            cluster_method = 'subclass_label'

    if ana.type == 'primary' or ana.type == 'public':
        ana.type = 'user_unsaved'

    dest_datafile_path = ana.dataset_path
    dest_datafile_dir = os.path.dirname(dest_datafile_path)

    if not os.path.exists(dest_datafile_dir):
        os.makedirs(dest_datafile_dir)

    ## I don't see how to get the save options to specify a directory
    # sc.settings.figdir = 'whateverpathyoulike' # scanpy issue #73
    os.chdir(dest_datafile_dir)

    # Reset index to gene symbol to ensure gene names are the plot labels
    adata.var.reset_index(inplace=True)
    adata.var.set_index('gene_symbol', inplace=True)

    # Deduplicate gene_symbols
    adata = adata[:, ~adata.var.index.duplicated()]

    adata.var_names_make_unique()
    gene_symbols = adata.var.index.tolist()
    marker_genes = normalize_marker_genes(gene_symbols, marker_genes)

    # Both plots show adata.X (use_raw=False); their colorbar titles name its scale (#1407)
    expression_scale = analysis_expression_scale(ds.log_transformation, adata)
    dotplot_title = with_scale("Mean expression\nin group", expression_scale)
    violin_title = with_scale("Median expression\nin group", expression_scale)

    sc.pl.dotplot(adata, marker_genes, groupby=cluster_method, use_raw=False, colorbar_title=dotplot_title,
                  save='goi.png')
    sc.pl.stacked_violin(adata, marker_genes, groupby=cluster_method, use_raw=False, colorbar_title=violin_title,
                         save='goi.png')

    # Colorblind copies are dotplot_goi_colorblind.png and stacked_violin_goi_colorblind.png
    if colorblind_mode:
        sc.pl.dotplot(adata, marker_genes, groupby=cluster_method, use_raw=False, cmap=CONTINUOUS_CMAP,
                      colorbar_title=dotplot_title, save='goi_colorblind.png')
        sc.pl.stacked_violin(adata, marker_genes, groupby=cluster_method, use_raw=False, cmap=CONTINUOUS_CMAP,
                             colorbar_title=violin_title, save='goi_colorblind.png')
    else:
        remove_colorblind_copies('figures', ['dotplot_goi', 'stacked_violin_goi'])

    result["success"] = 1
    result["expression_scale"] = expression_scale

    sys.stdout = original_stdout
    print('Content-Type: application/json\n\n')
    print(json.dumps(result))


if __name__ == '__main__':
    main()

