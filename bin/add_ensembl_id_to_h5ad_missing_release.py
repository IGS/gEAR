#!/opt/bin/python3

"""
Given an h5ad file indexed on gene symbols, re-index its genes on Ensembl IDs.

By default the symbols are looked up in the gEAR gene table: every Ensembl release
loaded for the organism is tried and the best-matching one is used (see
gear.utils.gene_mapping.update_adata_with_ensembl_ids). Genes whose symbols don't map
get a fake ID made from --id_prefix plus the symbol.

If the file already has a column of Ensembl IDs it just isn't indexed on, pass its
name with --use_ensembl_column (-uec) to re-index on that column instead. No database
lookup is made then.

Either way, duplicate gene symbols are dropped first and the original symbols are kept
in a gene_symbol column.

Usage (from the bin/ directory):

./add_ensembl_id_to_h5ad_missing_release.py -i in.h5ad -o out.h5ad -org 6 -idp UNMAPPED_
./add_ensembl_id_to_h5ad_missing_release.py -i in.h5ad -o out.h5ad -org 6 -idp UNMAPPED_ -uec ensembl_id
"""

import argparse
import os
import sys

import scanpy as sc

lib_path = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
sys.path.append(lib_path)

from gear.utils.gene_mapping import update_adata_with_ensembl_ids


def main():
    parser = argparse.ArgumentParser(
        description='Re-index an h5ad file on Ensembl IDs, from the gEAR gene table or an existing column.')
    parser.add_argument('-i', '--input_file', type=str,
                        required=True, help='Path to an h5ad file to be read.')
    parser.add_argument('-o', '--output_file', type=str,
                        required=True, help='Output file to be written.')
    parser.add_argument('-org', '--organism', type=int,
                        required=True, help='Organism ID.')
    parser.add_argument('-r', '--read_only', action='store_true',
                        help='Only print the result; do not write the output file.')
    parser.add_argument('-idp', '--id_prefix', type=str,
                        required=True, help="Fake Ensembl IDs will be generated for any rows whose gene symbols don't match, using this prefix.")
    parser.add_argument('-uec', '--use_ensembl_column', type=str,
                        help="If the file already has a column of Ensembl IDs it isn't indexed on, re-index on this column instead of looking symbols up.")

    args = parser.parse_args()

    adata = sc.read(args.input_file)

    print('############################################################')
    print(f"File: {args.input_file}")

    if args.use_ensembl_column:
        if args.use_ensembl_column not in adata.var.columns:
            sys.exit(f"ERROR: --use_ensembl_column '{args.use_ensembl_column}' is not a column of var. "
                     f"Columns found: {', '.join(map(str, adata.var.columns))}")
        adata = reindex_on_ensembl_column(adata, args.use_ensembl_column)
    else:
        adata = update_adata_with_ensembl_ids(adata, args.organism, args.id_prefix)

    print("FINAL ADATA")
    print(adata)
    print('VAR\n')
    print(adata.var)
    print("OBS\n")
    print(adata.obs)

    if not args.read_only:
        adata.write(args.output_file)
    print('############################################################')


def reindex_on_ensembl_column(adata, column):
    """
    Re-indexes var on an existing column of Ensembl IDs.

    Duplicate gene symbols are dropped first, as update_adata_with_ensembl_ids does. The old
    symbol index is kept as gene_symbol; a gene_symbol column already in var is renamed to
    gene_symbol_original first.
    """
    duplicated_genes = adata.var.index.duplicated()
    print(f"Duplicated Genes: {duplicated_genes.sum()}")
    adata = adata[:, ~duplicated_genes].copy()

    print(f"INFO: re-indexing file on column ({column})")
    var = adata.var
    if "gene_symbol" in var.columns:
        var = var.rename(columns={"gene_symbol": "gene_symbol_original"})

    var = var.assign(gene_symbol=var.index.astype(str)).set_index(column)
    var.index = var.index.astype(str)
    var.index.name = "ensembl_id"
    adata.var = var

    return adata


if __name__ == '__main__':
    main()
