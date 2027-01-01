# orthology.py - functions related to orthology mapping

"""
This is a library of functions related to orthology mapping. It is used to map gene symbols to their orthologous gene symbols in different organisms.
The ortholog mappings are stored in HDF5 files, and contain the following columns:
- id1: Ensembl ID of the gene in the first organism
- gs1: Gene symbol of the gene in the first organism
- id2: Ensembl ID of the gene in the second organism
- gs2: Gene symbol of the gene in the second organism
- algorithms_match_count: The number of algorithms that matched the orthologous gene symbols. Used to rank the orthologous gene symbols.
"""


import sys
import pandas as pd

from pathlib import Path

# append parent directory to path
sys.path.append(str(Path(__file__).resolve().parents[1]))

import geardb

organisms = geardb.OrganismCollection().get_all()

# Calculate these paths once at the module level
abs_path_www = Path(__file__).resolve().parents[2].joinpath("www") # get www directory
ORTHOLOG_BASE_DIR = abs_path_www.joinpath("feature_mapping")

def format_orthomap_file_base(first_org_id: str, second_org_id: str, annotation_source: str="ensembl") -> str:
    """
    Formats the base filename for an orthomap file.

    Args:
        first_org_id (str): The ID of the first organism.
        second_org_id (str): The ID of the second organism.
        annotation_source (str): The source of the annotation.

    Returns:
        str: The formatted base filename for the orthomap file.
    """
    return "orthomap.{0}.{2}__{1}.{2}.hdf5".format(first_org_id, second_org_id, annotation_source)

def get_ortholog_file(gene_organism_id: str, dataset_organism_id: str, annotation_source: str="ensembl") -> Path | None:
    """
    Get the ortholog file for a given gene organism ID, dataset organism ID, and annotation source.

    Args:
        gene_organism_id (int): The ID of the gene organism.
        dataset_organism_id (int): The ID of the dataset organism.
        annotation_source (str, optional): The annotation source. Defaults to "ensembl".

    Returns:
        pathlib.Path: The path to the ortholog file.

    Raises:
        FileNotFoundError: If the orthologous mapping file is not found.
    """
    orthomap_file_base = format_orthomap_file_base(gene_organism_id, dataset_organism_id, annotation_source)
    orthomap_file = ORTHOLOG_BASE_DIR / orthomap_file_base

    if not orthomap_file.is_file():
        print(f"Orthologous mapping file not found: {orthomap_file}", file=sys.stderr)
        return None
    return orthomap_file

def get_ortholog_files_from_dataset(dataset_organism_id: str, annotation_source: str="ensembl"):
    """
    Get a list of orthologous mapping files for a given dataset organism ID and annotation source.

    Args:
        dataset_organism_id (str): The ID of the dataset organism.
        annotation_source (str, optional): The annotation source. Defaults to "ensembl".

    Returns:
        list: A list of tuples, where each tuple contains the path to an orthologous mapping file and its inverse.

    Raises:
        FileNotFoundError: If no orthologous mapping files are found for the dataset organism.
    """
    orthomap_file_base = format_orthomap_file_base( "[0-9]", dataset_organism_id, annotation_source)
    orthomap_files = list(ORTHOLOG_BASE_DIR.glob(orthomap_file_base))

    # sort by gene organism id
    orthomap_files.sort(key=lambda x: int(x.name.split("__")[0].split(".")[1]))

    if not orthomap_files:
        dataset_organism_name = get_organism_name_by_id(dataset_organism_id)
        print(f"Orthologous mapping files not found for dataset organism {dataset_organism_name}", file=sys.stderr)
        raise FileNotFoundError("Could not find any orthologous mapping files for the organism associated with this dataset")

    return list(orthomap_files)

def filter_organism_by_id(organism_id: str):
    """Filter the organisms list by the given organism ID.

    Args:
        organism_id (str): The organism ID to filter by.

    Returns:
        dict: The organism dictionary corresponding to the given organism ID.
    """

    return next((item for item in organisms if item.id == organism_id), None)

def get_organism_name_by_id(organism_id: str):
    """Get the organism name corresponding to the given organism ID.

    Args:
        organism_id (str): The organism ID to filter by.

    Returns:
        str: The organism name corresponding to the given organism ID.
    """
    organism = filter_organism_by_id(organism_id)
    if organism is not None:
        return organism.label
    else:
        return ""

def create_orthology_df(orthomap_file: Path):
    """
    Create a DataFrame from the orthologous mapping file.

    Args:
        orthomap_file (Path): The path to the orthologous mapping file in HDF5 format.

    Returns:
        pd.DataFrame: The DataFrame containing the orthologous mapping data.
    """
    try:
        orthology_df = pd.read_hdf(str(orthomap_file))   # do not need to pass in key, as it is the default (only) key
    except Exception as e:
        error_message = f"Error reading orthologous mapping file {orthomap_file}: {e}"
        print(error_message, file=sys.stderr)
        # print stack trace
        import traceback
        traceback.print_exc()
        raise Exception(error_message)
    return orthology_df

def map_dataframe_genes(orig_df: pd.DataFrame, orthomap_file: Path):
    """
    Maps the genes in the original DataFrame to their orthologous genes based on the orthology mapping file.

    A gene can map to several IDs: several orthologs, or one ortholog under each of the IDs
    gEAR knows for it (a dataset uses the IDs of the annotation release it was built on).
    Every one is kept as its own row, a copy of the original row, so the caller can keep the
    one its dataset has (#1416). A gene's rows are ordered by algorithms_match_count, highest
    first, and keep the order of the original rows.

    Genes with no ortholog in the file keep their original ID.

    Args:
        orig_df (pd.DataFrame): The original DataFrame, indexed by gene ID.
        orthomap_file (Path): The path to the orthology mapping file.

    Returns:
        pd.DataFrame: A DataFrame indexed by the orthologous gene IDs, with the original columns.
    """
    orthology_df = create_orthology_df(orthomap_file)
    matches = orthology_df[["id1", "id2", "algorithms_match_count"]].rename(
        columns={"id1": "_id1", "id2": "_id2", "algorithms_match_count": "_match_count"}
    )

    mapped_df = orig_df.copy()
    mapped_df["_id1"] = orig_df.index
    mapped_df["_row_order"] = range(len(orig_df))
    mapped_df = mapped_df.merge(matches, on="_id1", how="left")

    # Unmappable genes keep their original ID
    mapped_df["_id2"] = mapped_df["_id2"].fillna(mapped_df["_id1"])
    mapped_df = mapped_df.sort_values(["_row_order", "_match_count"], ascending=[True, False], kind="stable")

    mapped_df = mapped_df.set_index("_id2").drop(columns=["_id1", "_row_order", "_match_count"])
    mapped_df.index.name = orig_df.index.name
    return mapped_df

def map_single_gene(gene_symbol: str, orthomap_file: Path) -> list:
    """
    Maps a single gene symbol to its corresponding orthologous gene symbol(s) using an orthology mapping file.

    Args:
        gene_symbol (str): The gene symbol to be mapped.
        orthomap_file (Path): The path to the orthology mapping file.

    Returns:
        list or None: The list of orthologous gene symbol(s) corresponding to the input gene symbol. Returns an empty list if the gene symbol cannot be mapped.
    """
    orthology_df = create_orthology_df(orthomap_file)

    # Create lowercase gs1 and gs2 columns
    orthology_df["lc_gs1"] = orthology_df["gs1"].str.lower()
    #orthology_df["lc_gs2"] = orthology_df["gs2"].str.lower()

    # Find all matches for this gene symbol (case-insensitive)
    lc_gene_symbol = gene_symbol.lower()
    matching_rows = orthology_df[orthology_df["lc_gs1"] == lc_gene_symbol]["gs2"].tolist()

    # Split comma-separated gene symbols into individual entries. A gene can have a row for each
    # of its IDs, so list each symbol once.
    orthologous_genes = list(dict.fromkeys(split_comma_separated_genes(matching_rows)))

    return orthologous_genes

def map_multiple_genes(gene_symbols: list, orthomap_file: Path) -> dict:
    """
    Maps multiple gene symbols to their corresponding orthology gene symbols using an orthology map file.

    Args:
        gene_symbols (list): List of gene symbols to be mapped.
        orthomap_file (Path): Path to the orthology map file.

    Returns:
        dict: A dictionary where the keys are the input gene symbols and the values are lists of orthology gene symbols.
              If a gene symbol does not have any orthology gene symbols, its value is set to an empty list.
    """
    orthology_df = create_orthology_df(orthomap_file)

    # Create lowercase gs1 and gs2 columns
    orthology_df["lc_gs1"] = orthology_df["gs1"].str.lower()
    #orthology_df["lc_gs2"] = orthology_df["gs2"].str.lower()


    # Map each gene symbol to its orthologous genes
    gene_symbol_dict = {}
    for gene_symbol in gene_symbols:
        lc_gene_symbol = gene_symbol.lower()
        matching_rows = orthology_df[orthology_df["lc_gs1"] == lc_gene_symbol]["gs2"].tolist()
        gene_symbol_dict[gene_symbol] = list(dict.fromkeys(split_comma_separated_genes(matching_rows)))

    return gene_symbol_dict

def split_comma_separated_genes(gene_symbols: list[str]) -> list[str]:
    """
    Split comma-separated gene symbols into individual symbols.

    Args:
        gene_symbols (list[str]): List of gene symbols that may contain comma-separated values.

    Returns:
        list[str]: Flattened list of individual gene symbols.
    """
    split_genes = []
    for gene_symbol in gene_symbols:
        if isinstance(gene_symbol, str):
            split_genes.extend(gene_symbol.split(","))
    return split_genes