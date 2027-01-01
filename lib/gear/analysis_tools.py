"""
analysis_tools.py - Which gEAR analysis tools support which dataset types (dtype).

Used by the availableAnalysisTools API (dataset explorer links) and by get_h5ad_dataset_list.cgi
(each tool's dataset list), so both agree on which datasets a tool can open. The lists keep legacy
dtypes (e.g. "sc-rna-seq") that older datasets still use.
"""

# Free-text dtypes that older NeMO Analytics datasets were uploaded with. Matching is exact, so each
# spelling is listed as it appears in the database. Normalizing them is tracked in #925.

# Single-cell, single-nucleus and spatial data: enough observations for every tool, sc-workbench included
NEMO_LEGACY_SINGLE_CELL_DTYPES = [
    "scRNA-seq",
    "scRNAseq",
    "scRNA-seq (GRCm38/mm10)",
    "scRNA-seq  (GRCm38/mm10)",  # two spaces; some datasets were saved this way
    "single cell rna-seq",
    "single-cell rna seq",
    "snRNA-seq",
    "snRNAseq",
    "snsRNA-seq",
    "sci-RNA-seq",
    "split-Seq",
    "SMARTseq",
    "scMultiome",
    "scATAC-seq",
    "Visium",
    "MERFISH",
    "Stereo-Seq",
    "Sci-Space",
    "slide-seq",
    "spatial-h5ad",
]

# Bulk, microarray and other low-observation data: not offered in sc-workbench (#1361)
NEMO_LEGACY_BULK_DTYPES = [
    "RNA-seq",
    "Bulk RNAseq",
    "Bulk polyA RNAseq",
    "Bulk RiboZero RNAseq",
    "bulk-RNA",
    "sorted cell bulk-rnaseq",
    "Laser Capture Microdissection RNAseq",
    "ribo-seq",
    "Microarray expression data",
    "microarry",
    "Illumina HumanHT12v4 microarray",
    "Affymetrix",
    "DNA methylation data from Illumina microarrays",
    "chip-seq",
    "proteomics",
    "ISH",
    "bulk-rnaseq, single-cell-rnaseq, microarray",
]

ANALYSIS_TOOL_DTYPES = {
    "dataset-curator": [
        "single-cell-rnaseq",
        "single-nucleus-rnaseq",
        "bulk-rnaseq",
        "bargraph-standard",
        "microarray",
        "svg-expression",
        "atac-seq",
        "violin-standard",
        "spatial",
        "sc-rna-seq",
        "linegraph-standard",
        *NEMO_LEGACY_SINGLE_CELL_DTYPES,
        *NEMO_LEGACY_BULK_DTYPES,
    ],
    "multigene-viewer": [
        "single-cell-rnaseq",
        "single-nucleus-rnaseq",
        "bulk-rnaseq",
        "bargraph-standard",
        "microarray",
        "atac-seq",
        "violin-standard",
        "spatial",
        "sc-rna-seq",
        "linegraph-standard",
        *NEMO_LEGACY_SINGLE_CELL_DTYPES,
        *NEMO_LEGACY_BULK_DTYPES,
    ],
    "compare-tool": [
        "single-cell-rnaseq",
        "single-nucleus-rnaseq",
        "bulk-rnaseq",
        "bargraph-standard",
        "microarray",
        "atac-seq",
        "violin-standard",
        "spatial",
        "sc-rna-seq",
        "linegraph-standard",
        *NEMO_LEGACY_SINGLE_CELL_DTYPES,
        *NEMO_LEGACY_BULK_DTYPES,
    ],
    # Single-cell data only; bulk datasets have too few observations for the workbench steps (#1361)
    "sc-workbench": [
        "single-cell-rnaseq",
        "single-nucleus-rnaseq",
        "atac-seq",
        "spatial",
        "sc-rna-seq",
        *NEMO_LEGACY_SINGLE_CELL_DTYPES,
    ]
}
