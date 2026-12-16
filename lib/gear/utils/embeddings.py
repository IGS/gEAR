"""
embeddings.py - Helpers for the embeddings (tSNE, UMAP, PCA coordinates) stored in AnnData.obsm.
"""


def prefer_computed_embedding(adata, basis: str) -> None:
    """
    Make scanpy draw obsm["X_<basis>"], the embedding gEAR fills in, rather than obsm["<basis>"].

    Given basis "umap", scanpy looks for obsm["umap"] before obsm["X_umap"]. RDS uploads have both,
    because their reductions keep the names Seurat gave them (#1431). This removes obsm["<basis>"]
    from the AnnData in memory, so call it just before plotting and after any write to disk.

    Args:
        adata (AnnData): AnnData object about to be plotted. Unchanged if it has no obsm["X_<basis>"].
        basis (str): Embedding name as passed to scanpy: "tsne", "umap" or "pca".
    """
    if basis in adata.obsm and f"X_{basis}" in adata.obsm:
        del adata.obsm[basis]
