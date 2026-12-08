"""Helpers for gEAR notebooks: find and load the datasets opened from gEAR.

When a notebook is opened from gEAR, the chosen datasets are mounted read-only
at /data/<dataset id>.h5ad and described in the GEAR_DATASETS environment
variable. Typical use:

    import gear_data as gear

    gear.datasets()                 # table of the datasets in this session
    adata = gear.load()             # the dataset the notebook was opened from
    other = gear.load(1)            # another one, by position or dataset ID
    out = gear.results_dir()        # where to save results
"""

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

DATA_DIR = Path("/data")

# Columns most likely to hold useful groupings, best first
PREFERRED_GROUP_COLUMNS = ["cell_type", "cluster", "louvain", "leiden", "group", "tissue_type",
                           "tissue", "condition", "treatment", "time_point"]

# Columns most likely to hold cell-type labels, best first
PREFERRED_LABEL_COLUMNS = ["cell_type", "celltype", "cell_types", "annotation", "cluster", "louvain", "leiden"]


def _manifest():
    """The datasets in this session, as a list of dicts, the opened dataset first."""
    raw = os.environ.get("GEAR_DATASETS", "").strip()
    if raw:
        entries = json.loads(raw)
    else:
        # Older launches only describe the one selected dataset
        selected = os.environ.get("GEAR_SELECTED_DATASET", "").strip()
        if not selected:
            raise FileNotFoundError("No gEAR datasets are available. Relaunch this notebook from gEAR.")
        entries = [{"id": Path(selected).stem, "file": selected, "title": Path(selected).stem,
                    "organism": "", "dtype": "", "primary": True}]
    entries.sort(key=lambda e: not e.get("primary"))
    return entries


def datasets():
    """Table of the datasets available in this notebook session, the opened dataset first."""
    table = pd.DataFrame(_manifest())
    table = table.rename(columns={"dtype": "type"})
    columns = [c for c in ["id", "title", "organism", "type", "primary"] if c in table.columns]
    return table[columns]


def dataset_ids():
    """IDs of the datasets in this session, the opened dataset first."""
    return [entry["id"] for entry in _manifest()]


def _find(dataset):
    entries = _manifest()
    if dataset is None:
        return entries[0]
    if isinstance(dataset, (int, np.integer)):
        return entries[int(dataset)]
    matches = [e for e in entries if e["id"] == dataset or e["id"].startswith(str(dataset))]
    if len(matches) != 1:
        raise KeyError(f"No single dataset matches {dataset!r}. Available: {[e['id'] for e in entries]}")
    return matches[0]


def info(dataset=None):
    """Metadata (id, title, organism, type) for one dataset."""
    return dict(_find(dataset))


def load(dataset=None, use_symbols=True):
    """Load a dataset as an AnnData object.

    dataset: None for the dataset the notebook was opened from, a position in
    datasets() (0, 1, ...), or a dataset ID (a unique prefix is enough).

    gEAR stores Ensembl IDs as the gene index and symbols in var["gene_symbol"].
    With use_symbols=True, gene symbols become the gene names (the Ensembl IDs
    are kept in var["ensembl_id"]).
    """
    import scanpy as sc

    entry = _find(dataset)
    path = DATA_DIR / entry.get("file", f"{entry['id']}.h5ad")
    if not path.exists():
        raise FileNotFoundError(f"Dataset file not found: {path}. Relaunch this notebook from gEAR.")

    adata = sc.read_h5ad(path)
    if use_symbols and "gene_symbol" in adata.var.columns:
        adata.var["ensembl_id"] = adata.var_names.astype(str)
        adata.var_names = adata.var["gene_symbol"].astype(str).values
        adata.var_names_make_unique()

    adata.uns["gear_dataset"] = {k: entry.get(k, "") for k in ["id", "title", "organism", "dtype"]}
    return adata


def results_dir():
    """Directory for this session's results (~/results/<name>), created if needed."""
    name = os.environ.get("GEAR_RESULTS_NAME", "").strip() or dataset_ids()[0]
    path = Path.home() / "results" / name
    path.mkdir(parents=True, exist_ok=True)
    return path


def _sample_matrix(adata, n=500):
    sample = adata.X[: min(n, adata.n_obs)]
    return sample.toarray() if sp.issparse(sample) else np.asarray(sample)


def _clean_nans(adata):
    if sp.issparse(adata.X):
        adata.X.data = np.nan_to_num(adata.X.data)
    else:
        adata.X = np.nan_to_num(np.asarray(adata.X, dtype=np.float32))


def ensure_log_normalized(adata, verbose=True):
    """Make sure adata.X holds log-normalized expression (in place).

    gEAR datasets are usually already normalized. Single-cell sets are often
    log-transformed already, while bulk sets are often normalized but not
    logged. Raw counts are normalized and logged here too.
    """
    import scanpy as sc

    sample = _sample_matrix(adata)
    max_value = float(np.nanmax(sample))
    looks_like_counts = np.allclose(sample, np.round(sample))
    name = adata.uns.get("gear_dataset", {}).get("title", "Dataset")

    if looks_like_counts and max_value > 20:
        message = "look like raw counts: normalizing to 10,000 per observation and log-transforming"
        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)
    elif max_value > 50:
        message = f"look normalized but not log-transformed (max {max_value:.0f}): applying log1p"
        sc.pp.log1p(adata)
    else:
        message = f"look log-normalized already (max {max_value:.1f}): using as-is"
    if verbose:
        print(f"{name}: data {message}.")
    _clean_nans(adata)
    adata.uns["log1p"] = {"base": None}


def to_log1p_cp10k(adata):
    """Rescale log-normalized data (in place) to log1p of 10,000 counts per cell.

    Some tools, such as CellTypist, expect exactly this scale. Run
    ensure_log_normalized() first.
    """
    import scanpy as sc

    if sp.issparse(adata.X):
        adata.X = adata.X.tocsr(copy=True)
        adata.X.data = np.expm1(adata.X.data)
    else:
        adata.X = np.expm1(np.asarray(adata.X, dtype=np.float32))
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    _clean_nans(adata)


def group_columns(adata, max_levels=60):
    """Observation columns that can be used to group cells or samples, best guesses first."""
    found = []
    for col in adata.obs.columns:
        values = adata.obs[col]
        if pd.api.types.is_numeric_dtype(values) and not isinstance(values.dtype, pd.CategoricalDtype):
            continue
        if 2 <= values.nunique() <= max_levels:
            found.append(col)
    found.sort(key=lambda c: PREFERRED_GROUP_COLUMNS.index(c) if c in PREFERRED_GROUP_COLUMNS else 99)
    return found


def label_column(adata):
    """Best guess at the column holding cell-type labels, or None."""
    candidates = group_columns(adata, max_levels=200)
    for name in PREFERRED_LABEL_COLUMNS:
        for col in candidates:
            if col.lower() == name:
                return col
    return candidates[0] if candidates else None


def find_embedding(adata):
    """Name of an existing 2D embedding (e.g. "umap" or "tsne") stored with the dataset, if any."""
    for key in ["X_umap", "X_tsne"]:
        if key in adata.obsm:
            return key.replace("X_", "")
    return None


def match_genes(names, available):
    """Map gene names to those in `available`, ignoring case.

    Returns {requested name: matching name in available}. Matching ignores case
    so that, for example, mouse "Pou4f3" finds zebrafish "pou4f3". This is not
    a true ortholog mapping: genes with different names in different species
    won't match.
    """
    lookup = {}
    for name in available:
        lookup.setdefault(str(name).upper(), name)
    return {n: lookup[str(n).upper()] for n in names if str(n).upper() in lookup}


def uppercase_gene_names(adata):
    """Use upper-case gene symbols (in place) so datasets from different species can be combined.

    Genes that collide after upper-casing are made unique. The original names
    are kept in var["original_symbol"].
    """
    adata.var["original_symbol"] = adata.var_names.astype(str)
    adata.var_names = pd.Index(adata.var_names.astype(str).str.upper())
    adata.var_names_make_unique()
