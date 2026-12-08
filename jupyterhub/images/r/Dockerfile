# R notebook image for gEAR.
#
# The base image is pinned to a specific Jupyter Docker Stacks release (the
# git-commit tag; the same release is also tagged 2026-12-07) and uses the same
# release as images/python/Dockerfile. Available tags:
#   https://quay.io/repository/jupyter/r-notebook?tab=tags
# To upgrade, pick a newer tag, rebuild, and test a notebook launch.
FROM quay.io/jupyter/r-notebook:8bf993244e0e

USER root

RUN mkdir -p /opt/gear_starters
COPY notebooks/r_notebook_template.ipynb /opt/gear_starters/r_notebook_template.ipynb
RUN chown -R ${NB_UID}:${NB_GID} /opt/gear_starters

RUN apt-get update && \
    apt-get install -y --no-install-recommends \
        build-essential \
        gfortran \
        git \
        curl \
        libhdf5-dev \
        libcurl4-openssl-dev \
        libssl-dev \
        libxml2-dev \
        libpng-dev \
        zlib1g-dev \
        libcairo2-dev \
        libjpeg-dev \
        libtiff-dev \
        libfreetype6-dev \
        libfontconfig1-dev \
        libharfbuzz-dev \
        libfribidi-dev \
        libglpk-dev \
        libgmp-dev \
        libarpack2-dev \
        libblas-dev \
        liblapack-dev \
        python3-dev \
        python3-venv \
        python3-pip && \
    apt-get clean && \
    rm -rf /var/lib/apt/lists/*

USER ${NB_UID}

RUN mamba install -y \
    -c conda-forge \
    -c bioconda \
    r-seurat \
    r-cairo \
    cairo \
    pango \
    fontconfig \
    freetype \
    harfbuzz \
    fribidi \
    bioconductor-zellkonverter \
    bioconductor-singlecellexperiment \
    bioconductor-scater \
    bioconductor-scran \
    && mamba clean -afy

RUN R -e "install.packages(c('BiocManager'), repos='https://cloud.r-project.org/')"
#RUN R -e "BiocManager::install(c('zellkonverter', 'SingleCellExperiment', 'scater', 'scran'), ask=FALSE, update=FALSE)"
RUN R -e "install.packages(c('igraph', 'png', 'reticulate'), repos='https://cloud.r-project.org/')"
RUN R -e "install.packages(c('Seurat'), repos='https://cloud.r-project.org/')"

# Extra Bioconductor packages used by the curated notebooks in
# jupyterhub/notebooks/r/: trajectory inference (slingshot) and gene set
# scoring (AUCell)
RUN mamba install -y --freeze-installed \
    -c conda-forge \
    -c bioconda \
    bioconductor-slingshot=2.18.0 \
    bioconductor-aucell=1.32.0 \
    && mamba clean -afy

# zellkonverter::readH5AD() reads .h5ad files through a Python environment
# that basilisk creates on first use (several minutes, and it needs network
# access). Build it now so notebooks load data immediately. (zellkonverter's
# native R reader can't read the older AnnData layout many gEAR files use.)
USER root
RUN mkdir -p /opt/basilisk && chown ${NB_UID}:${NB_GID} /opt/basilisk
USER ${NB_UID}
ENV BASILISK_EXTERNAL_DIR=/opt/basilisk
RUN Rscript -e "basilisk::basiliskRun(env = zellkonverter:::zellkonverterAnnDataEnv(), fun = function() TRUE)"

# Turn off the "get notified about official Jupyter news?" popup. Set at the
# environment level, since the home directory is replaced by the user's own.
RUN jupyter labextension disable --level=sys_prefix "@jupyterlab/apputils-extension:announcements"

# gEAR helper functions (gear_datasets(), gear_load(), ...), attached in every
# R session as the "gear" environment
USER root
COPY images/r/gear_data.R /opt/gear/r/gear_data.R
RUN echo 'local(sys.source("/opt/gear/r/gear_data.R", envir = attach(NULL, name = "gear")))' >> "$(R RHOME)/etc/Rprofile.site"
USER ${NB_UID}
