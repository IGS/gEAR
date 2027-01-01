# Python notebook image for gEAR.
#
# The base image is pinned to a specific Jupyter Docker Stacks release (the
# git-commit tag; the same release is also tagged 2026-12-07) and uses the same
# release as images/r/Dockerfile. Available tags:
#   https://quay.io/repository/jupyter/minimal-notebook?tab=tags
# To upgrade, pick a newer tag, rebuild, and test a notebook launch.
FROM quay.io/jupyter/minimal-notebook:8bf993244e0e

USER root

RUN mkdir -p /opt/gear_starters
COPY notebooks/python_notebook_template.ipynb /opt/gear_starters/python_notebook_template.ipynb
RUN chown -R ${NB_UID}:${NB_GID} /opt/gear_starters

RUN apt-get update && \
    apt-get install -y --no-install-recommends \
        build-essential \
        git \
        curl && \
    apt-get clean && \
    rm -rf /var/lib/apt/lists/*

USER ${NB_UID}

# Analysis packages are pinned so rebuilds are reproducible.
# JupyterLab and Notebook come from the base image.
# leidenalg/igraph: clustering; liana: cell-cell communication (used by the
# curated notebooks in jupyterhub/notebooks/python/).
RUN python -m pip install --no-cache-dir \
    scanpy==1.13.0 \
    anndata==0.14.0 \
    igraph==1.0.0 \
    leidenalg==0.12.0 \
    liana==2.1.2 \
    h5py==3.16.0 \
    numpy==2.4.6 \
    scipy==1.17.1 \
    pandas==2.3.3 \
    matplotlib==3.11.2 \
    seaborn==0.13.2 \
    scikit-learn==1.9.1

# Turn off the "get notified about official Jupyter news?" popup. Set at the
# environment level, since the home directory is replaced by the user's own.
RUN jupyter labextension disable --level=sys_prefix "@jupyterlab/apputils-extension:announcements"

# Multi-dataset notebooks: CellTypist (label transfer) and harmonypy (Harmony
# integration). Kept in their own layer so earlier layers stay cached.
RUN python -m pip install --no-cache-dir \
    celltypist==1.7.1 \
    harmonypy==2.1.0

# Pseudobulk differential expression between conditions (DESeq2 in Python)
RUN python -m pip install --no-cache-dir \
    pydeseq2==0.7.0

# gEAR helper module used by the curated notebooks: `import gear_data`
COPY images/python/gear_data.py /opt/gear/python/gear_data.py
ENV PYTHONPATH=/opt/gear/python
