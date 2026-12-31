#!/usr/bin/env Rscript --vanilla

options(warn = 2) # Treat warnings as errors (i.e. missing Ubuntu modules)

# Tell pak to prefer binary packages
# NOTE: Unset pkg.sysreqs if on server, as apt update will fail otherwise
options(pkg.sysreqs = FALSE)
# Binary packages are built per Ubuntu release, so use this machine's (e.g. jammy for 22.04, noble for 24.04)
codename <- system(". /etc/os-release && echo $VERSION_CODENAME", intern = TRUE)
options(repos = c(CRAN = paste0("https://packagemanager.posit.co/cran/__linux__/", codename, "/latest")))
#options(Ncpus = 1)

Sys.setenv(PKG_INCLUDE_LINKINGTO = "TRUE")  # Set this environment variable to avoid issues with packages that link to other packages

install.packages("pak", ask=FALSE, repos="https://cloud.r-project.org/")
library(pak)

# Clean pak cache to avoid issues with corrupted packages
pak::cache_clean()

# Install in smaller batches to avoid memory/subprocess issues
packages_list <- list(c(
        'reticulate'
        , 'ctlab/fgsea'
        , 'genesofeve/projectR@d3dd79e2b14172a9561059d58462c97f0a78d4c8'
        , 'stuart-lab/signac'
        , 'httpuv'
        , 'hdf5r'
        , 'Seurat'
        , 'bioc::rhdf5'
        , 'bioc::anndataR'
        , 'Huber-group-EMBL/remart'
        , "SJDgroup/SJD"
        , "BH@1.87.0-1" # BiocParallel does not compile with newer Boost headers
        )
)

for (pkg_batch in packages_list) {
    message("\n=== Installing batch: ", paste(pkg_batch, collapse=", "), " ===")
    tryCatch( {
        pak::pkg_install(pkg_batch)
    }, error = function(e) {
        message("Error: ", conditionMessage(e))
        if (requireNamespace("rlang", quietly = TRUE)) {
            print(rlang::last_trace(drop = FALSE))
        }
        quit(status = 1, save = "no")
    })
}