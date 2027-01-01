# Helpers for gEAR notebooks: find and load the datasets opened from gEAR.
#
# Loaded automatically in every R session (see Rprofile.site in the image).
# When a notebook is opened from gEAR, the chosen datasets are mounted
# read-only at /data/<dataset id>.h5ad and described in the GEAR_DATASETS
# environment variable. Typical use:
#
#   gear_datasets()              # table of the datasets in this session
#   sce <- gear_load()           # the dataset the notebook was opened from
#   other <- gear_load(2)        # another one, by position or dataset ID
#   out <- gear_results_dir()    # where to save results

gear_datasets <- function() {
  raw <- Sys.getenv("GEAR_DATASETS")
  if (nzchar(raw)) {
    table <- jsonlite::fromJSON(raw)
  } else {
    # Older launches only describe the one selected dataset
    selected <- Sys.getenv("GEAR_SELECTED_DATASET")
    if (!nzchar(selected)) stop("No gEAR datasets are available. Relaunch this notebook from gEAR.")
    id <- sub("\\.h5ad$", "", selected)
    table <- data.frame(id = id, file = selected, title = id, organism = "", dtype = "", primary = TRUE)
  }
  table <- table[order(!table$primary), , drop = FALSE]
  rownames(table) <- NULL
  table
}

gear_dataset_path <- function(dataset = NULL) {
  table <- gear_datasets()
  if (is.null(dataset)) {
    row <- 1
  } else if (is.numeric(dataset)) {
    row <- dataset
  } else {
    row <- which(table$id == dataset | startsWith(table$id, dataset))
    if (length(row) != 1) stop("No single dataset matches '", dataset, "'. Available: ", paste(table$id, collapse = ", "))
  }
  file.path("/data", table$file[row])
}

# Load a dataset as a SingleCellExperiment. dataset: NULL for the dataset the
# notebook was opened from, a position in gear_datasets() (1, 2, ...), or a
# dataset ID (a unique prefix is enough). Gene symbols become the row names
# when the dataset has them.
gear_load <- function(dataset = NULL, use_symbols = TRUE) {
  sce <- zellkonverter::readH5AD(gear_dataset_path(dataset))
  if (use_symbols && "gene_symbol" %in% colnames(SummarizedExperiment::rowData(sce))) {
    SummarizedExperiment::rowData(sce)$ensembl_id <- rownames(sce)
    rownames(sce) <- make.unique(as.character(SummarizedExperiment::rowData(sce)$gene_symbol))
  }
  sce
}

gear_results_dir <- function() {
  name <- Sys.getenv("GEAR_RESULTS_NAME")
  if (!nzchar(name)) name <- gear_datasets()$id[1]
  path <- file.path(Sys.getenv("HOME"), "results", name)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}
