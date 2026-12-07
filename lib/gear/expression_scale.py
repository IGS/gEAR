"""
The expression scale a plot shows, so plots can name it (#1406).

A plot's values can be logged in two ways:
  - "stored": the data were logged before upload, as recorded in dataset.log_transformation
  - "applied": the plotting tool logged unlogged data itself

When neither applies (raw values, or a dataset whose log_transformation is still NULL), the
scale is unknown and plots show none rather than guess.

Single-cell workbench plots use analysis_expression_scale(), which also names values the workbench
adjusted after logging them (#1407), and the helpers below it to label scanpy figures.
"""

import os

from gear.metadata_fields import LOG_BASE_NAMES

# Names for plot labels, such as "expression of Sox2 (log2)". The natural log is spelled out,
# because in sans-serif fonts "ln" reads like "In".
SCALE_LABELS = {"e": "natural log", "2": "log2", "10": "log10"}


def expression_scale(log_transformation: str | None, applied_log_base: str | None = None) -> dict | None:
    """
    Return the scale of the plotted expression values, or None if it is unknown.

    Args:
        log_transformation: the dataset's stored value, such as "log2 transformation", or None.
        applied_log_base: the log base ("e", "2" or "10") the tool applied to unlogged data, if any.
            Ignored when the data are already logged, since tools never log them again.

    Returns:
        {"log_base": "2", "label": "log2", "source": "stored"} or "source": "applied", or None.
    """
    log_base = LOG_BASE_NAMES.get(log_transformation)
    source = "stored"
    if not log_base:
        log_base = applied_log_base
        source = "applied"
    if log_base not in SCALE_LABELS:
        return None
    return {"log_base": log_base, "label": SCALE_LABELS[log_base], "source": source}


# ---------------------------------------------------------------- single-cell workbench analyses

def _has_negative_values(X) -> bool:
    """True if a dense or sparse matrix holds a value below zero."""
    values = X.data if hasattr(X, "nnz") else X
    return values.size > 0 and values.min() < 0


def analysis_expression_scale(log_transformation: str | None, adata, use_raw: bool = False) -> dict | None:
    """
    Return the scale of the values a workbench plot shows, or None if it is unknown (#1407).

    Args:
        log_transformation: the dataset's stored value, such as "log2 transformation", or None.
        adata: the analysis's AnnData.
        use_raw: True if the plot reads adata.raw, which holds the logged values from before any
            adjustment, rather than adata.X.

    Returns:
        A dict like expression_scale() returns. Values adjusted after logging get
        {"log_base": None, "label": "adjusted", "source": "adjusted"}.
    """
    log1p = adata.uns.get("log1p")
    # log1p never gives negative values, so logged values below zero were adjusted afterwards: before
    #  July 2024 the workbench regressed out and scaled them by default
    if not use_raw and log1p is not None and _has_negative_values(adata.X):
        return {"log_base": None, "label": "adjusted", "source": "adjusted"}

    # Data the workbench (or a spatial upload) logged carry scanpy's marker; a base of None is the natural log
    applied_log_base = None
    if log1p is not None:
        base = log1p.get("base")
        applied_log_base = "e" if base is None else f"{float(base):g}"
    return expression_scale(log_transformation, applied_log_base=applied_log_base)


def with_scale(text: str, scale: dict | None) -> str:
    """Append the scale to a plot label, as in "Mean expression in group (natural log)"."""
    return f"{text} ({scale['label']})" if scale else text


def title_colorbars(fig, scale: dict | None) -> None:
    """Name the scale above each colorbar of a scanpy figure (scanpy labels colorbar axes "<colorbar>")."""
    if not scale:
        return
    for ax in fig.get_axes():
        if ax.get_label() == "<colorbar>":
            ax.set_title(scale["label"], color="#333333", pad=8)


def create_colorscale_with_zero_gray(colorscale: str):
    """
    Return a copy of a matplotlib colormap whose lowest level (the bottom 1/256 of the color range) is gray,
    so cells that don't express a gene stand apart. Used by the tSNE curations and the workbench plots.

    Args:
        colorscale (str): The name of a matplotlib colormap.

    Returns:
        matplotlib.colors.ListedColormap: The colormap with gray at the 0.0 level.

    Example:
        >>> cmap = create_colorscale_with_zero_gray('viridis')
    """
    import matplotlib.colors as mcolors
    import matplotlib.pyplot as plt
    import numpy as np

    # Src: https://matplotlib.org/tutorials/colors/colormap-manipulation.html
    cmap = plt.get_cmap(colorscale, 256)
    newcolors = cmap(np.linspace(0, 1, 256))  # split colormap into 256 parts over 0:1 range
    newcolors[0, :] = np.array([192 / 256, 192 / 256, 192 / 256, 1])
    return mcolors.ListedColormap(newcolors)


def expression_color_map(colorscale: str, scale: dict | None):
    """
    Color map for workbench plots of gene expression: cells that don't express a gene are gray, unless the
    values were adjusted (scaled or regressed), which leaves no "not expressed" level to mark.
    """
    if scale and scale["source"] == "adjusted":
        return colorscale
    return create_colorscale_with_zero_gray(colorscale)


def save_figure(fig, name: str, figures_dir: str = "figures") -> None:
    """
    Save a figure drawn with show=False where scanpy's save= would have, figures/<name>.png, and close it.
    """
    import matplotlib.pyplot as plt

    os.makedirs(figures_dir, exist_ok=True)
    fig.savefig(os.path.join(figures_dir, f"{name}.png"), bbox_inches="tight")
    plt.close(fig)


def index_raw_by_gene_symbol(adata) -> None:
    """
    Index adata.raw by gene symbol, as plots look genes up by symbol, keeping its values.

    adata.raw holds the logged values from before any scaling, which scanpy plots by default.
    Re-assigning adata.raw = adata would replace them with adata.X, so a plot meant to show the
    logged values would show the scaled ones instead.
    """
    if adata.raw is None:
        return
    raw = adata.raw.to_adata()
    if "gene_symbol" in raw.var.columns:
        raw.var = raw.var.reset_index().set_index("gene_symbol")
        adata.raw = raw
    else:
        # No symbols to index by: fall back to the current values, re-indexed with adata.var
        adata.raw = adata
