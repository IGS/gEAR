# gene_mapping.py - Gene symbol -> Ensembl ID mapping for AnnData objects/var dataframes.

"""
gene_mapping.py - Gene symbol to Ensembl ID mapping for AnnData objects and var dataframes.
"""

import re
import typing

import pandas as pd

if typing.TYPE_CHECKING:
    from anndata import AnnData

# An Ensembl gene ID, e.g. ENSMUSG00000026644, optionally with a version suffix (".3")
ENSEMBL_GENE_ID_PATTERN = r"ENS[A-Z]*G\d{11}(\.\d+)?"

# Start of each organism's Ensembl gene IDs, by NCBI taxonomy ID. Add an entry when adding an
# organism to gEAR, so MyGene results for it are checked too.
ENSEMBL_GENE_PREFIXES = {
    "7955": "ENSDARG",   # zebrafish
    "9031": "ENSGALG",   # chicken
    "9483": "ENSCJAG",   # marmoset
    "9606": "ENSG",      # human
    "10090": "ENSMUSG",  # mouse
    "10116": "ENSRNOG",  # rat
}


class NoEnsemblMatchesError(ValueError):
    """None of the gene symbols are in any Ensembl release loaded for the organism."""


RELEASE_LIST_QUERY = """
    SELECT DISTINCT ensembl_release FROM gene WHERE organism_id = %s
"""

RELEASE_GENES_QUERY = """
    SELECT ensembl_id, gene_symbol
      FROM gene
     WHERE organism_id = %s
       AND ensembl_release = %s
"""


def get_ensembl_releases(cursor, organism: int) -> list[int]:
    """
    Return the Ensembl releases loaded in the `gene` table for an organism, newest first.

    Loading a new release (bin/load_ensembl_gbk_annotations.py) adds rows rather than
    replacing older ones, so this list grows over time and is read from the database
    instead of being hardcoded.

    Releases below 1 are left out. GenBank loads (bin/load_genbank_gbk_annotations.py)
    store NCBI GeneIDs in the ensembl_id column with the NCBI release as a negative
    number (-1 when no release number applies, as in old GCID copies), and those IDs must not be used as
    Ensembl IDs.
    """
    cursor.execute(RELEASE_LIST_QUERY, (organism,))
    releases = [row[0] for row in cursor.fetchall() if row[0] is not None and row[0] > 0]
    return sorted(releases, reverse=True)


def looks_like_ensembl_ids(values) -> bool:
    """True when every value (missing ones excluded) is an Ensembl gene ID, with or without a version suffix."""
    values = pd.Series(list(values), dtype=object).dropna().astype(str)
    if values.empty:
        return False
    return bool(values.str.fullmatch(ENSEMBL_GENE_ID_PATTERN).all())


def strip_ensembl_versions(values) -> pd.Index:
    """Drop version suffixes from Ensembl gene IDs (ENSMUSG00000026644.3 -> ENSMUSG00000026644)."""
    return pd.Index(pd.Series(list(values), dtype=object).astype(str).str.replace(r"\.\d+$", "", regex=True))


def find_ensembl_id_column(var_df: pd.DataFrame) -> str | None:
    """
    Return the name of a var column that can index the genes by Ensembl ID, or None.

    Scanpy and 10x files indexed on gene symbols often keep the Ensembl IDs in a column (gene_ids).
    A column qualifies when every value is an Ensembl gene ID and the IDs, version suffixes
    dropped, are unique; the first such column is returned.
    """
    for column in var_df.columns:
        values = var_df[column]
        if values.isna().any() or not looks_like_ensembl_ids(values):
            continue
        if strip_ensembl_versions(values).is_unique:
            return column
    return None


def find_best_ensembl_release(
    cursor, organism: int, var_df: pd.DataFrame, verbose: bool = False
) -> tuple[int | None, int, pd.DataFrame | None]:
    """
    Find the Ensembl release whose gene symbols match the most genes in `var_df.index`.

    Every release loaded for the organism is tried. When two releases match the same
    number of genes, the newest one wins, since releases are tried newest first and a
    later release only replaces the best one when it matches strictly more genes.

    A release whose IDs aren't Ensembl gene IDs is skipped. Chicken release 104 in gEAR's
    gene table holds NCBI Gene IDs under a positive release number, and those must not be
    used as Ensembl IDs (#1420).

    Returns
    -------
    tuple
        (best_release, best_count, best_df). `best_df` is `var_df` inner-joined with
        that release's `ensembl_id` column, indexed by gene symbol. It is None, and
        `best_release` is None, when no release matches any gene.
    """
    best_release = None
    best_count = 0
    best_df = None

    for release in get_ensembl_releases(cursor, organism):
        if verbose:
            print(f"INFO: comparing with Ensembl release {release} ... ", end="")

        cursor.execute(RELEASE_GENES_QUERY, (organism, release))
        df = pd.DataFrame(cursor.fetchall(), columns=cursor.column_names)

        if not looks_like_ensembl_ids(df["ensembl_id"]):
            if verbose:
                print("skipped, its IDs are not Ensembl gene IDs")
            continue

        # A release can list more than one Ensembl ID for a gene symbol. Keep one per
        # symbol so the join below stays one row per gene.
        df = df.drop_duplicates(subset=["gene_symbol"])
        df = df.set_index("gene_symbol")

        merged_df = var_df.join(df, how="inner")
        row_count = len(merged_df)

        if verbose:
            print(f"found {row_count} matches")

        if row_count > best_count:
            best_count = row_count
            best_release = release
            best_df = merged_df

    return best_release, best_count, best_df


def var_is_indexed_on_gene_symbols(var_df: pd.DataFrame) -> bool:
    """
    Return True when a var dataframe is indexed on gene symbols instead of gene IDs.

    Some older datasets kept their gene symbols as the var index, beside a gene_symbol
    column that repeats them. That is taken to be the case when most rows' index matches
    their gene_symbol value (case-insensitively). A var with no gene_symbol column can't be
    told apart this way and returns False.
    """
    if "gene_symbol" not in var_df.columns or var_df.empty:
        return False

    index_values = var_df.index.astype(str).str.upper()
    symbol_values = var_df["gene_symbol"].astype(str).str.upper()
    return bool((index_values == symbol_values).mean() > 0.5)


def update_adata_with_ensembl_ids(
    adata: "AnnData", organism: int, id_prefix: str, verbose: bool = False
) -> "AnnData":
    """
    Updates the gene identifiers in an AnnData object to Ensembl IDs by mapping gene symbols to Ensembl IDs
    using a database lookup for the specified organism. Every Ensembl release loaded for the organism is
    tried, and the one with the most matches to the gene symbols in the input AnnData object is used
    (the newest release wins a tie).

    Genes that cannot be mapped to an Ensembl ID are retained with their original identifiers, prefixed by
    the provided `id_prefix`. The function ensures that the shape and metadata of the AnnData object are
    preserved, and handles duplicate gene symbols by dropping them prior to mapping.

    Parameters
    ----------
    adata : AnnData
        The input AnnData object containing gene expression data. Gene symbols are expected to be in `adata.var.index`.
    organism : int
        The organism primary key ID in the `geardb` database as found in the "organism" table.
    id_prefix : str
        Prefix to use for genes that cannot be mapped to an Ensembl ID.
    verbose : bool, optional (default: False)
        If True, prints detailed progress and debugging information.

    Returns
    -------
    AnnData
        A new AnnData object with gene identifiers updated to Ensembl IDs where possible. Unmapped genes are
        retained with their original identifiers, prefixed by `id_prefix`. All original metadata and structure
        are preserved.

    Notes
    -----
    - Requires access to a `geardb` database with gene symbol to Ensembl ID mappings.
    - Drops duplicate gene symbols prior to mapping to ensure one-to-one mapping.
    - Preserves all AnnData fields (obs, obsm, obsp, varm, varp, uns) in the output.
    """

    import anndata as ad
    import geardb

    (_, n_genes) = adata.shape

    # There are some cases where there are duplicate gene symbol,
    # we do not want to keep these so we drop them here in order
    # preserve obs shape when joining ensembl ids and resassigning
    # var later on.
    duplicated_genes = adata.var.index.duplicated()

    if verbose:
        print(f"Duplicated Genes: {duplicated_genes.sum()}")

    # print(f"The file, {args.input_file} has {duplicated_genes.sum()} duplicate genes. These will be dropped.")
    adata = adata[:, ~duplicated_genes]

    if verbose:
        print("\nOriginal loaded adata\n")
        print(adata)

    # If adata.var is an empty dataframe, make note that the index is the original gene symbol column
    # Ensures the `adata_unmapped_var` rename aligns with the original gene symbol column in adata.var
    orig_gene_column = "genes"
    if adata.var.empty:
        orig_gene_column = "index"

    cnx = geardb.Connection()
    cursor = cnx.get_cursor()
    try:
        best_release, best_count, best_df = find_best_ensembl_release(
            cursor, organism, adata.var, verbose
        )
    finally:
        cursor.close()
        cnx.close()

    if best_df is None:
        raise NoEnsemblMatchesError(
            "No matches found for any of the Ensembl releases. Please check your input data and organism ID."
        )

    if verbose:
        print(f"\nBest release: {best_release}")
        print(f"Matches for release: {best_count}")
        print(f"Original # Genes: {n_genes}")
        print(f"Genes lost: {n_genes - best_count}\n")

    # Now we have our best release and ensembl ids for those gene symbols,

    # Get separate adata for those where the gene symbols were mapped and where they weren't
    genes_present_filter = adata.var.index.isin(best_df.index)
    adata_present = adata[:, genes_present_filter]
    adata_not_present = adata[:, ~genes_present_filter]

    # If the data already had a 'gene symbol' let's rename it
    if "gene_symbol" in best_df.columns:
        if verbose:
            print(
                "WARN: Found gene_symbol column already in dataset, renaming to gene_symbol_original"
            )
        best_df = best_df.rename(columns={"gene_symbol": "gene_symbol_original"})

    ensembl_id_var = (
        best_df.reset_index()
        .rename(columns={"index": "gene_symbol"})
        .set_index("ensembl_id")
    )

    if verbose:
        print("ENSEMBL_ID_VAR")
        print(ensembl_id_var)

    # Currently creating a new AnnData object because of
    # trouble getting adata.var = merged_var to persist
    adata_with_ensembl_ids = ad.AnnData(
        adata_present.X,
        obs=adata_present.obs,
        var=ensembl_id_var,
        # May not use these directly, but need to pass them through to preserve them
        # Note: there are other fields, like layers, that could be added here if needed
        obsm=adata_present.obsm,
        obsp=adata_present.obsp,
        varm=adata_present.varm,
        varp=adata_present.varp,
        uns=adata_present.uns,
    )

    if verbose:
        print(adata_with_ensembl_ids.obs.columns)

    ## Now combine the unmapped dataframe with this one, first making the needed edits
    if "gene_symbol" in adata_not_present.var.columns:
        adata_not_present.var = adata_not_present.var.rename(
            columns={"gene_symbol": "gene_symbol_original"}
        )

    if verbose:
        print("ADATA_NOT_PRESENT.VAR")
        print(adata_not_present.var)
        print(adata_not_present.obs.columns)

    # Splitting code over multiple lines requires a "\" at the end.
    adata_unmapped_var = (
        adata_not_present.var.reset_index(names=orig_gene_column)
        .rename(columns={orig_gene_column: "gene_symbol"})
        .set_index(id_prefix + adata_not_present.var.index.astype(str))
    )

    adata_unmapped = ad.AnnData(
        X=adata_not_present.X,
        obs=adata_with_ensembl_ids.obs,
        var=adata_unmapped_var,
        obsm=adata_not_present.obsm,
        obsp=adata_not_present.obsp,
        varm=adata_not_present.varm,
        varp=adata_not_present.varp,
        uns=adata_not_present.uns,
    )
    adata_unmapped.var.index.name = "ensembl_id"

    if verbose:
        print("ADATA UNMAPPED.VAR")
        print(adata_unmapped.var)

    # Concatenate the two AnnData objects (adata_with_ensembl_ids and adata_unmapped)
    # This will leave an index-only set of observations (WHY?) so we need to reassign the obs.
    # Reassign the other structures as well to ensure they are preserved.

    adata = ad.concat([adata_with_ensembl_ids, adata_unmapped], axis=1)
    adata.obs = adata_present.obs
    adata.obsm = adata_present.obsm
    adata.obsp = adata_present.obsp
    adata.varp = adata_present.varp
    adata.uns = adata_present.uns

    if verbose:
        print("ADATA CONCAT")
        print(adata)
        # print("VAR CONCAT")
        # print(adata.var)
        # print("OBS_CONCAT")
        # print(adata.obs)
        # print(adata.X)

    return adata

def update_var_with_ensembl_ids(
    var_df: pd.DataFrame, organism: int, id_prefix: str, verbose: bool = False
) -> pd.DataFrame:
    """
    Updates gene identifiers in a var dataframe to Ensembl IDs. See map_var_to_ensembl_ids,
    which also returns the Ensembl release used.
    """
    return map_var_to_ensembl_ids(var_df, organism, id_prefix, verbose)[0]


def map_var_to_ensembl_ids(
    var_df: pd.DataFrame, organism: int, id_prefix: str, verbose: bool = False
) -> tuple[pd.DataFrame, int]:
    """
    Updates gene identifiers in a var dataframe to Ensembl IDs.

    Designed to work with backed-mode AnnData objects where only metadata
    needs to be updated without loading the full expression matrix.

    Parameters
    ----------
    var_df : pd.DataFrame
        The var dataframe from an AnnData object (gene-level metadata).
    organism : int
        Organism primary key ID in geardb database.
    id_prefix : str
        Prefix for unmapped genes.
    verbose : bool, optional (default: False)
        Print progress information.

    Returns
    -------
    tuple
        (var, release): the var dataframe indexed on Ensembl IDs, and the Ensembl release whose
        symbols matched best. Unmatched genes are indexed on id_prefix + symbol.

    Raises
    ------
    NoEnsemblMatchesError
        When no symbol is in any Ensembl release loaded for the organism.
    """
    import geardb

    # We want to ensure that the var_df does not contain duplicate gene symbols, as this would lead to ambiguity in mapping.
    # Not only that, dropping duplicates would cause a mismatch with the shape of Anndata.X
    if var_df.index.duplicated().any():
        raise ValueError(
            "var_df has duplicate gene symbols; drop duplicates (and the matching "
            "X columns) before calling update_var_with_ensembl_ids."
        )

    # Preserve the caller's original row order through the split/concat below,
    # since AnnData.var assignment is positional and must match X's column order.
    var_df = var_df.copy()
    var_df["_orig_order"] = range(len(var_df))
    orig_gene_column = "index"

    cnx = geardb.Connection()
    cursor = cnx.get_cursor()
    try:
        best_release, best_count, best_df = find_best_ensembl_release(
            cursor, organism, var_df, verbose
        )
    finally:
        cursor.close()
        cnx.close()

    if best_df is None:
        raise NoEnsemblMatchesError("No Ensembl matches found for organism.")

    if verbose:
        print(f"Best release: {best_release}, Matches: {best_count}")

    # Mapped genes
    genes_present_filter = var_df.index.isin(best_df.index)
    var_present = var_df[genes_present_filter]
    var_not_present = var_df[~genes_present_filter]

    # Rename existing gene_symbol column if present
    if "gene_symbol" in best_df.columns:
        best_df = best_df.rename(columns={"gene_symbol": "gene_symbol_original"})

    # Update mapped genes
    ensembl_id_var = (
        best_df.reset_index()
        .rename(columns={"index": "gene_symbol"})
        .set_index("ensembl_id")
    )
    ensembl_id_var.index.name = "ensembl_id"

    # Update unmapped genes
    if "gene_symbol" in var_not_present.columns:
        var_not_present = var_not_present.rename(
            columns={"gene_symbol": "gene_symbol_original"}
        )

    unmapped_var = (
        var_not_present.reset_index(names=orig_gene_column)
        .rename(columns={orig_gene_column: "gene_symbol"})
        .set_index(id_prefix + var_not_present.index.astype(str))
    )
    unmapped_var.index.name = "ensembl_id"

    # Combine and restore order
    result = pd.concat([ensembl_id_var, unmapped_var], axis=0)
    result = result.sort_values("_orig_order").drop(columns="_orig_order")

    return result, best_release

def _first_ensembl_id_for_species(ensembl: dict | list[dict], taxid: int | str) -> str | None:
    """
    Return the first Ensembl gene ID in a MyGene hit that belongs to the species, or None.

    MyGene can list other species' IDs under a gene, sometimes first (mouse Xkr4 starts with a
    flycatcher ID), even when the query asked for one species. Organisms missing from
    ENSEMBL_GENE_PREFIXES can't be checked, so they get the first ID listed.
    """
    entries = ensembl if isinstance(ensembl, list) else [ensembl]
    ids = [entry["gene"] for entry in entries]

    prefix = ENSEMBL_GENE_PREFIXES.get(str(taxid))
    if prefix:
        # The digit keeps human's "ENSG" from matching anything longer
        ids = [ensembl_id for ensembl_id in ids if re.match(rf"{prefix}\d", ensembl_id)]
    return ids[0] if ids else None


def map_gene_symbols_via_mygene(
    gene_symbols: list, taxid: int, verbose: bool = False
) -> dict:
    """
    Query MyGene.info for Ensembl gene IDs matching the given gene symbols.

    Intended as a fallback for genes the local `gene` table can't resolve
    (e.g. older Ensembl releases). Best-effort: symbols MyGene can't resolve,
    or any request failure after retries, should be handled by the caller.

    Parameters
    ----------
    gene_symbols : list
        Gene symbols to look up.
    taxid : int
        NCBI taxonomy ID for the organism.
    verbose : bool, optional (default: False)
        Print progress information.

    Returns
    -------
    dict
        Mapping of gene_symbol -> ensembl_id for symbols MyGene resolved.
        Unresolved symbols are omitted, as are symbols with only other species' IDs.
    """
    import time

    import mygene

    if not gene_symbols:
        return {}

    max_retries = 5
    base_delay = 2  # seconds
    batch_size = 1000  # cap request/response size to bound memory use

    transient_error_markers = (
        "500", "internal server error",
        "502", "bad gateway",
        "503", "service unavailable",
        "504", "gateway timeout",
    )

    mg = mygene.MyGeneInfo()
    mapping = {}
    for start in range(0, len(gene_symbols), batch_size):
        batch = gene_symbols[start:start + batch_size]

        mg_genes = None
        for attempt in range(max_retries):
            try:
                mg_genes = mg.querymany(batch, scopes="symbol", fields="ensembl.gene", species=str(taxid))
                break
            except Exception as e:
                is_transient = any(marker in str(e).lower() for marker in transient_error_markers)
                if is_transient and attempt < max_retries - 1:
                    delay = base_delay ** (attempt + 1)
                    if verbose:
                        print(
                            f"MyGene API request failed (attempt {attempt + 1}/{max_retries}): {e}. "
                            f"Retrying in {delay}s..."
                        )
                    time.sleep(delay)
                else:
                    if verbose:
                        print(f"Error occurred while querying MyGene: {e}")
                    raise

        for mg_gene in mg_genes or []:
            if "ensembl" not in mg_gene:
                continue
            ensembl_id = _first_ensembl_id_for_species(mg_gene["ensembl"], taxid)
            if ensembl_id:
                mapping[mg_gene["query"]] = ensembl_id

    return mapping
