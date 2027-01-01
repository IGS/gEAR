# gEAR Utility Scripts Documentation

The `/bin` directory contains 121 utility scripts (`.py` and `.sh`) for various tasks related to data management, conversion, validation, and administration. This guide categorizes these scripts and provides usage scenarios.

## Quick Reference

- [Data Conversion & Format](#data-conversion--format) - Converting between data formats
- [H5AD Manipulation](#h5ad-manipulation) - Modifying H5AD files
- [Database & Loading](#database--loading) - Loading data into the system
- [Gene Annotations](#gene-annotations) - Working with gene symbols and annotations
- [Dataset Management](#dataset-management) - Managing datasets in gEAR
- [Validation & Testing](#validation--testing) - Validating data and testing
- [Visualization & SVG](#visualization--svg) - Display and visualization utilities
- [Profiling & Statistics](#profiling--statistics) - Performance and usage metrics
- [Administration & Maintenance](#administration--maintenance) - System administration

## General Usage Notes

- Most scripts require the gEAR library path to be accessible
- Scripts typically include help text: `script_name.py --help`
- Many scripts require database access (configure `gear.ini` first)
- Always test on non-production data first
- Some scripts may be obsolete or deprecated (marked where known)

---

## Data Conversion & Format

Scripts for converting between different data formats (H5AD, 3-tab, MEX, Excel, etc.)

### Core Conversion Scripts

#### `convert_3tab_to_h5ad.py`

Converts 3-tab format (expression.tab, genes.tab, observations.tab) to H5AD format.

**Use case**: Converting uploaded datasets to gEAR's H5AD format

```bash
./bin/convert_3tab_to_h5ad.py -i /path/to/3tab/directory -o output.h5ad
```

#### `convert_3tab_to_h5ad_lowmem.py`

Low-memory version of the above, processes data in chunks.

**Use case**: Converting very large datasets that don't fit in memory

```bash
./bin/convert_3tab_to_h5ad_lowmem.py -i /path/to/3tab/directory -o output.h5ad -r 500
```

- `-r`: Row chunk size (default 500)

#### `h5ad_convert_from_MEX.py`

Converts Matrix Exchange (MEX) format to H5AD.

**Use case**: Converting 10X Genomics MEX output to gEAR format

```bash
./bin/h5ad_convert_from_MEX.py -i /path/to/mex/directory -o output.h5ad
```

#### `h5ad_convert_to_3tab.py`

Converts H5AD back to 3-tab format for export or manual editing.

**Use case**: Exporting datasets for external analysis

```bash
./bin/h5ad_convert_to_3tab.py -i input.h5ad -o /output/directory
```

#### `convert_zarr_datasets_to_h5ad.py`

Converts Zarr spatial datasets to H5AD format for analysis.

**Use case**: Converting preprocessed spatial datasets to H5AD for downstream analysis

```bash
./bin/convert_zarr_datasets_to_h5ad.py
```

**Note**: Processes all Zarr datasets in `www/datasets/spatial/` directory

#### `h5ad_convert_from_3tab.py`

Creates an H5AD file from 3-tab input files, with optional NeMO file naming.

**Use case**: Converting 3-tab directories, including NeMO-style `{prefix}_DataMTX.tab` / `_COLmeta.tab` / `_ROWmeta.tab` files

```bash
./bin/h5ad_convert_from_3tab.py -i /path/to/3tab/directory -o output.h5ad
./bin/h5ad_convert_from_3tab.py -i /path/to/dir -f <file_prefix> -o output.h5ad
```

- `-i`: Directory containing `expression.tab`, `observations.tab`, `genes.tab` (required)
- `-f`: File prefix; switches to NeMO naming conventions
- `-o`: Output H5AD file (required)

#### `h5ad_convert_from_gear_standard_tab.py`

Converts a single gEAR "standard" tab file (`Ensembl_ID`, `Gene_symbol`, then one column per sample) to H5AD.

**Use case**: Converting older grouped/bulk tab files

```bash
./bin/h5ad_convert_from_gear_standard_tab.py -i input.tab -o output.h5ad -d 1
```

- `-i`: Input tab file (required)
- `-o`: Output H5AD file (required)
- `-d`: Set to `1` if column headers use `SITE--CELL_ID` format (default `0`)

**Note**: Writes intermediate `expression.tab`, `observations.tab` and `genes.tab` to `/tmp/`

### Format Translation

#### `create_MEX_from_gear_standard_tab.py`

Creates MEX format from gEAR standard tab format.

**Use case**: Preparing data for tools that require MEX format

#### `create_excel_from_gear_standard_tab.py`

Creates Excel files from gEAR standard tab format.

**Use case**: Creating human-readable exports

#### `convert_legacy_dataset_to_h5ad.py` / `convert_legacy_dataset_to_3tab.py`

Converts old gEAR dataset formats to current formats.

**Use case**: Migrating old datasets to new format
**Status**: May be obsolete if all datasets already migrated

#### `csv_to_parquet.py`

Recursively converts every `.csv` under a directory to `.parquet` (pyarrow), casting string columns to categoricals for Datashader.

**Use case**: Producing smaller, faster-loading tabular files (e.g. for Datashader/Panel plotting)

```bash
./bin/csv_to_parquet.py /path/to/dir [--delete]
```

- `directory`: Root directory to crawl (required)
- `--delete`: Remove each original CSV after a successful conversion

### Metadata Handling

#### `add_excel_metadata_to_db.py`

Loads dataset metadata from Excel template into database.

**Use case**: Batch uploading dataset metadata

```bash
./bin/add_excel_metadata_to_db.py -i metadata_template.xlsx
```

#### `convert_excel_metadata_to_json.py`

Converts Excel metadata to JSON format.

**Use case**: Preparing metadata for API consumption

---

## H5AD Manipulation

Scripts for modifying existing H5AD files without full conversion.

### Adding/Modifying Data

#### `add_analysis_tSNE_to_h5ad.py`

Adds tSNE coordinates to H5AD file's obsm layer.

**Use case**: Adding pre-computed tSNE results

```bash
./bin/add_analysis_tSNE_to_h5ad.py -i input.h5ad -t tsne_coords.tab
```

- Expects columns named tSNE1 and tSNE2

#### `h5ad_add_colors_column.py`

Adds color information for categorical data.

**Use case**: Preparing datasets for visualization with custom colors

#### `add_ensembl_ids_to_h5ad.py`

Adds Ensembl gene IDs to H5AD var (gene) annotations.

**Use case**: Enriching gene annotations with Ensembl IDs

```bash
./bin/add_ensembl_ids_to_h5ad.py -i input.h5ad -o output.h5ad
```

#### `add_ensembl_id_to_h5ad_missing_release.py`

Re-indexes an H5AD's genes on Ensembl IDs. It looks the gene symbols up in the `gene` table, trying every Ensembl release loaded for the organism and using the best match. Unmapped genes get a fake ID made from `-idp` plus the symbol. If the file already has a column of Ensembl IDs that it isn't indexed on, pass the column with `-uec` (`--use_ensembl_column`) to re-index on it with no database lookup. Either way, duplicate symbols are dropped and the original symbols are kept in a `gene_symbol` column. `-r` (`--read_only`) prints the result without writing the output file.

**Use case**: Handling datasets with only gene symbols

```bash
./bin/add_ensembl_id_to_h5ad_missing_release.py -i input.h5ad -o output.h5ad -org 6 -idp UNMAPPED_
./bin/add_ensembl_id_to_h5ad_missing_release.py -i input.h5ad -o output.h5ad -org 6 -idp UNMAPPED_ -uec ensembl_id
```

This script replaced `add_ensembl_id_to_h5ad_missing_release__file_based.py` (#1414). `scan_datasets_for_ensembl_and_gene_symbols.py` writes commands for it to `fix_cmds.sh`.

### Modifying Observations/Variables

#### `h5ad_rename_obs_column.py`

Renames columns in the observations (cells) metadata.

**Use case**: Standardizing column names

```bash
./bin/h5ad_rename_obs_column.py -i input.h5ad -o output.h5ad --old "OldName" --new "NewName"
```

#### `h5ad_rename_obs_index.py`

Renames the observation index (cell IDs).

**Use case**: Fixing cell barcode formatting

#### `h5ad_replace_column_value.py`

Replaces values in observation columns.

**Use case**: Fixing categorical labels or typos

#### `h5ad_duplicate_column.py`

Duplicates a column in observations metadata.

**Use case**: Creating backup of column before modification

### Fixing Issues

#### `h5ad_fix_numeric_headers.py`

Fixes issues with numeric column headers.

**Use case**: Resolving upload errors from numeric headers

#### `relabel_seurat_gene_order.py`

One-off fix for #1421. Before the fix, RDS/Seurat uploads put the genes MyGene couldn't map (`Fake#` IDs) at the end of `var` while the expression matrix kept its order, so genes after the first unmapped one were labelled with another gene's values. The script reads the true order from the kept `www/datasets/<dataset_id>.rds` (row names, via `Rscript` and SeuratObject) and rewrites only the h5ad's `var` table in that order.

```bash
./relabel_seurat_gene_order.py <dataset_id> [<dataset_id> ...]          # dry run: reports what would change
./relabel_seurat_gene_order.py <dataset_id> [<dataset_id> ...] --apply
```

With `--apply` it backs up the h5ad to `<dataset_id>.h5ad.pre1421.bak` (and refuses to run if that backup exists), and deletes the dataset's `.dups_removed.h5ad` and cached projections. Saved Single Cell Workbench analyses of the dataset are listed but not changed. `--rownames_file` takes row names exported beforehand instead of running `Rscript`.

**Use case**: Fixing RDS-uploaded datasets affected by #1421, after talking to their owners

#### `check_rds_gene_order.py`

Checks a Seurat upload's H5AD against the kept `www/datasets/<dataset_id>.rds`. It only reads. It reports how many genes have their own expression values (close to 100% when the labels are right, a few percent with #1421), and counts damaged values that are too small to be real. If `relabel_seurat_gene_order.py` has rewritten the dataset, its backup is checked too. It needs `Rscript` and SeuratObject.

```bash
./check_rds_gene_order.py <dataset_id> [<dataset_id> ...]
```

**Use case**: Confirming that an RDS upload is affected by #1421, or that relabelling it was right

#### `find_wrong_species_gene_ids.py`

Lists datasets whose genes have another species' Ensembl IDs. Before the fix in #1437, genes mapped through MyGene could be given them, mostly in mouse Seurat uploads. It only reads, and prints a tab-separated table with each dataset's owner, how many IDs are wrong and from which species. By default it checks only datasets that could have been mapped through MyGene: RDS and H5AD uploads added since 2026-05-21. With `--all` or dataset IDs it also checks others, marked "no" in the `mygene_possible` column; those have their IDs from somewhere else (such as a mixed human and mouse reference) and may be right as they are.

```bash
./find_wrong_species_gene_ids.py > affected.tsv                 # datasets that could be affected
./find_wrong_species_gene_ids.py --all > affected.tsv           # every H5AD dataset
./find_wrong_species_gene_ids.py <dataset_id> [<dataset_id> ...]
```

**Use case**: Finding the datasets to discuss with their owners after #1437

#### `repair_wrong_species_gene_ids.py`

Repairs a dataset listed by `find_wrong_species_gene_ids.py`. Genes with another species' Ensembl ID are looked up in MyGene again by symbol, and only their IDs are replaced. A gene with no ID of the right species, or whose ID already belongs to another gene in the dataset, becomes `UNMAPPED_<symbol>`.

```bash
./repair_wrong_species_gene_ids.py <dataset_id> [<dataset_id> ...]          # dry run: reports what would change
./repair_wrong_species_gene_ids.py <dataset_id> [<dataset_id> ...] --apply
```

With `--apply` it backs up the h5ad to `<dataset_id>.h5ad.pre1437.bak` (and refuses to run if that backup exists), and deletes the dataset's `.dups_removed.h5ad` and cached projections. Saved Single Cell Workbench analyses are listed but not changed. It needs `find_wrong_species_gene_ids.py` and `relabel_seurat_gene_order.py` in the same folder.

**Use case**: Fixing datasets affected by the bug fixed in #1437, after talking to their owners

### Testing & Analysis

#### `h5ad_test_read.py`

Tests if H5AD file can be read successfully.

**Use case**: Validating H5AD file integrity

```bash
./bin/h5ad_test_read.py -i dataset.h5ad
```

#### `h5ad_summarize_observations.py`

Prints summary statistics about observations.

**Use case**: Quick dataset overview

```bash
./bin/h5ad_summarize_observations.py -i dataset.h5ad
```

---

## Database & Loading

Scripts for loading data into the gEAR database.

### Annotation Loading

#### `load_genbank_gbk_annotations.py`

Loads NCBI GenBank annotation (`.gbff`/`.gbk` files, gzipped or not) into the `gene`, `gene_go_link` and `gene_dbxref` tables for one organism. Use it only for genomes Ensembl doesn't annotate: gEAR's dataset mapping and orthology use Ensembl IDs, so prefer `load_ensembl_gbk_annotations.py` when Ensembl has the species.

```bash
# from the bin/ directory
./load_genbank_gbk_annotations.py -i /path/to/gbff_files -id 8 -r 106
./load_genbank_gbk_annotations.py -f /path/to/genome.gbff.gz -id 8 -r 106 -a locus_tag --dry_run
```

- `-i` / `-f`: a directory of annotation files, or one file
- `-id`: organism ID
- `-r`: NCBI annotation release (2 or more). It is stored as a negative number (`-r 106` becomes `-106`), and left out it is stored as `-1` (not applicable: the annotation has no release number). Negative releases keep these rows apart from Ensembl releases, and gene mapping at upload only uses releases of 1 or more, so NCBI GeneIDs are never taken for Ensembl IDs.
- `-a`: the gene qualifier holding the ID stored in `ensembl_id` (default: the `GeneID:` db_xref; for example `locus_tag` for bacterial genomes)
- `-g`: the gene qualifier holding the gene symbol (default: `gene`)
- `--dry_run`: parse and count genes without writing to the database

A release that is already loaded for the organism is refused. This script replaced `load_genbank_gbk_annotations_v2.py` (#1414).

#### `load_ensembl_gbk_annotations.py`

Loads an Ensembl release's gene annotation (the GenBank `*.dat.gz` files) into the `gene`, `gene_go_link` and `gene_dbxref` tables for one organism. Older releases stay in the table, so loading a new release is additive. A release that is already loaded for the organism is refused, because loading it twice would duplicate every gene.

```bash
# from the bin/ directory, so gear.ini and lib/ are found
# download release 116 for rat (organism 6) from the Ensembl FTP site and load it
./load_ensembl_gbk_annotations.py -s rattus_norvegicus -id 6 -r 116

# keep the downloaded files, or load files you already have
./load_ensembl_gbk_annotations.py -s rattus_norvegicus -id 6 -r 116 --download_dir /path/to/genbank_files
./load_ensembl_gbk_annotations.py -i /path/to/genbank_files -id 6 -r 116
```

The species name is Ensembl's (as in `https://ftp.ensembl.org/pub/release-<N>/genbank/<species>/`). Both the release 116 file naming (`...primary_assembly.<chr>.dat.gz`) and the older naming (`...chromosome.<chr>.dat.gz`) are read.

**Use case**: Loading/updating Ensembl annotations (#1414)

#### `load_gene_ontology.py`

Loads Gene Ontology terms (ID, name, namespace and definition) from GO's `go-basic.obo` into the `go` table. A gene's GO terms are only shown for IDs in this table, so run it after loading a new annotation release. Repeated runs are safe:

- terms already in the table are updated;
- new terms are added;
- terms no longer in the file are kept, because older releases can still link to them. Obsolete terms are loaded for the same reason.

```bash
# from the bin/ directory, so gear.ini and lib/ are found
# download the current go-basic.obo and load it
./load_gene_ontology.py

# keep the downloaded file, or load a copy you already have
./load_gene_ontology.py --download_dir /path/to/go
./load_gene_ontology.py -i /path/to/go-basic.obo
```

The script prints the file's GO `data-version` and the number of terms loaded.

**Use case**: Initial setup, and refreshing GO terms after an annotation load (#1414)

#### `load_gene_synonyms.py`

Loads gene synonym mappings.

**Use case**: Enabling gene symbol search with synonyms

### External Data Loading

#### `load_komp_repository_data.py`

Loads gene synonyms and external links (MGI, IGTC, IMSR, BioGPS, GEO) scraped from the KOMP (Knockout Mouse Project) repository, from the `komp_repository_data.p` pickle written by `fetch_komp_repository_data.py`.

**Use case**: Adding KOMP synonyms to `gene_symbol` and links to `gene_urls`

**Status**: Possibly legacy. Added in 2020 and unchanged since; the `gene_urls` table it writes is not in `create_schema.sql` and nothing on the website reads it.

#### `load_mgi_mirna_aliases.py` / `load_mirna_fam_data.py`

Loads miRNA annotation data from MGI.

**Use case**: Supporting miRNA datasets

#### `load_zfin_id_urls.py`

Loads ZFIN (zebrafish) database URLs.

**Use case**: Supporting zebrafish datasets with external links

### Dataset Operations

#### `upload_spatial_dataset.py`

Uploads spatial transcriptomics datasets.

**Use case**: Loading Visium or other spatial datasets

```bash
./bin/upload_spatial_dataset.py -i spatial_data.tar.gz -t visium -d <dataset_id>
```

- `-i`: Input spatial tarball (required)
- `-t`: Platform type: `cosmx`, `curio`, `geomx`, `visium`, `visium_hd`/`visiumhd`, `xenium` (required)
- `-d`: Dataset ID (required)
- `-org`: Organism ID (only for platforms needing gene symbol to Ensembl ID remapping when metadata is not in the database)
- `--h5ad`: Write an H5AD instead of a Zarr store (testing)
- `--overwrite`: Overwrite an existing Zarr store

Writes `www/datasets/spatial/<dataset_id>.zarr`. Metadata must already be in the database (`add_excel_metadata_to_db.py`).

See also: [Uploading a Spatial Dataset](../../analyst/uploading_spatial_dataset.md)

#### `FACS_RNAseq_Data.loader.py`

Specialized loader for FACS RNA-seq data.

**Use case**: Loading sorted cell population RNA-seq data
**Note**: May be dataset-specific

### Utility Loaders

#### `load_old_gcid_gene_symbols.py` / `load_old_gcid_gene_symbols.v2.py`

Loads gene symbols from old GCID system.

**Use case**: Migration from legacy system
**Status**: Likely obsolete

---

## Gene Annotations

Scripts for working with gene symbols, Ensembl IDs, and other annotations.

### Finding Best Ensembl Release

#### `find_best_ensembl_release_from_h5ad.py`

Analyzes H5AD file to find which Ensembl release best matches the genes.

**Use case**: Identifying correct annotation version for dataset

```bash
./bin/find_best_ensembl_release_from_h5ad.py -i dataset.h5ad
```

#### `find_best_ensembl_release_match.py`

Similar to above but works with gene lists.

**Use case**: Checking annotation compatibility

### Gene Symbol Operations

#### `add_gene_symbol_to_file.py`

Adds gene symbols to tab-delimited file (assumes Ensembl ID in first column).

**Use case**: Enriching data files with gene symbols

```bash
./bin/add_gene_symbol_to_file.py -i input.tab -o output.tab
```

#### `add_ensembl_ids_to_tab_file.py`

Adds Ensembl IDs to tab file with gene symbols.

**Use case**: Reverse of above - adding IDs to symbol-only files

#### `check_h5ad_for_missing_gene_symbol.py`

Checks if H5AD files have gene_symbol column in .var.

**Use case**: Dataset validation

```bash
./bin/check_h5ad_for_missing_gene_symbol.py -d /path/to/h5ad/directory
```

### Annotation Processing

#### `create_annotation_orthology_maps.py`

Creates the pairwise orthology maps (`orthomap.<org1>.ensembl__<org2>.ensembl.hdf5`) that `lib/gear/orthology.py` reads from `www/feature_mapping/`. It builds them from two [Alliance of Genome Resources](https://www.alliancegenome.org/) files, `ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz` and `GENECROSSREFERENCE_COMBINED.tsv.gz`. By default the script downloads both files from the newest Alliance release already out, using the Alliance file management API:

```bash
# from the bin/ directory, so gear.ini and lib/ are found
./create_annotation_orthology_maps.py -o ../www/feature_mapping --gear_db

# a specific release, keeping the downloaded files
./create_annotation_orthology_maps.py -o ../www/feature_mapping --gear_db --release 9.0.0 --download_dir /path/to/alliance_files

# files you already have (still gzipped)
./create_annotation_orthology_maps.py -i /path/to/alliance_files -o ../www/feature_mapping --gear_db
```

Without `--download_dir`, the downloads go to a temporary directory that is deleted afterward. The gene cross-reference file replaced the per-species `/api/geneMap/ensembl` routes, which the Alliance removed in release 9.0.0. The script stops if the two files come from different releases.

Some genes have more than one Ensembl ID, for example many rat genes. With `--gear_db` the script writes a row for every one of a gene's IDs that is in gEAR's `gene` table, because datasets built on different Ensembl releases can use different IDs for the same gene (#1416). Without it, or when gEAR has none of a gene's IDs, the highest ID is used, and many rat genes get IDs that gEAR datasets don't use.

The Alliance covers human, mouse, rat and zebrafish. Every map that includes chicken or marmoset comes from [Ensembl Compara](https://ftp.ensembl.org/pub/current/tsv/ensembl-compara/homologies/) instead ([#516](https://github.com/IGS/gEAR/issues/516)). Those maps are built only with `--gear_db`, because Compara's homology files have no gene symbols, so the symbols come from gEAR's `gene` table:

- The script downloads one homology file for each of the six species (`<species>/Compara.<release>.protein_default.homologies.tsv.gz`, 75–115 MB each), because each species pair is listed in only one of the two species' files. Loading them takes about 30 seconds and 1 GB of memory.
- Only orthologs are kept, and only those whose IDs are in gEAR's `gene` table. Genes gEAR has without a symbol (unnamed Ensembl genes, about half of chicken's) keep an empty symbol, because projections map by ID; gene search skips them. The `algorithms_match_count` column holds a support score: 4 for a high-confidence one-to-one ortholog, 3 for another one-to-one, 2 for a high-confidence one-to-many, and 1 for the rest.
- `--compara_release` picks the Ensembl release (default 116, which should match the release loaded into the `gene` table). Giving several, for example `--compara_release 116 104`, also adds the orthologs of older releases' IDs, for datasets built on them.
- With `-i`, the Compara files are read from the same directory, named `<species>.Compara.<release>.protein_default.homologies.tsv.gz`. If none are there, the chicken and marmoset maps are skipped with a warning.

**Use case**: Cross-species analysis support (projectR, gene search across organisms)

#### `create_hdf5_from_ensembl_gbk.py`

Creates HDF5 annotation files from Ensembl GenBank.

**Use case**: Preparing annotation data for gEAR

#### `parse_genbank_annotations.py`

Parses GenBank annotation files.

**Use case**: Processing annotation data before loading

#### `update_gene_coordinates_from_genbank.py`

Updates gene coordinates in database from GenBank.

**Use case**: Refreshing coordinate data for new genome releases

### Scanning & Reporting

#### `scan_datasets_for_ensembl_and_gene_symbols.py`

Scans all datasets to report which have Ensembl IDs and symbols.

**Use case**: Auditing dataset annotations across system

```bash
./bin/scan_datasets_for_ensembl_and_gene_symbols.py > annotation_report.txt
```

---

## Dataset Management

Scripts for managing datasets within gEAR.

#### `create_test_mysql_dump.py`

Create a MySQL DB dump of only datasets referenced by layout_displays for given layout ids.

**Use case**: Creating a SQL environment for new developers that only have access to a limited number of datasets

```bash
./bin/create_test_mysql_dump.py --layout-ids 1 2 3 --dump-file /tmp/mini-gear.sql
```

#### `export_dataset_sql.sh`

Prints `INSERT` statements (via `mysqldump --compact -t`) for one dataset's `dataset` and `dataset_display` rows from the `gear_portal` database.

**Use case**: Copying a single dataset's metadata to a development system (the H5AD must be copied separately)

```bash
./bin/export_dataset_sql.sh <dataset_id> > dataset.sql
```

**Note**: Requires MySQL credentials in `~/.my.cnf` (`[mysqldump]` section)

### Dataset Operations

#### `add_datasets_to_group.py`

Adds multiple datasets to a dataset collection (profile).

**Use case**: Bulk organization of datasets into collections

```bash
./bin/add_datasets_to_group.py -p profile_id -d dataset1,dataset2,dataset3
```

#### `remove_marked_datasets.py`

Removes datasets marked for deletion.

**Use case**: Cleanup of flagged datasets
**Warning**: Ensure datasets are backed up before running

#### `change_ownership.py`

Changes ownership of datasets or profiles.

**Use case**: Transferring datasets between users

```bash
./bin/change_ownership.py --dataset dataset_id --new_owner user_id
# or
./bin/change_ownership.py --profile profile_id --new_owner user_id --include_displays
```

**Warning**: Use with care - affects access permissions

### Reporting

#### `report_dataset_dimensions.py`

Reports dimensions (genes x observations) of datasets.

**Use case**: Quick inventory of dataset sizes

```bash
./bin/report_dataset_dimensions.py > dataset_sizes.txt
```

#### `report_dataset_usage_stats.py`

Reports usage statistics for datasets.

**Use case**: Understanding which datasets are most accessed

```bash
./bin/report_dataset_usage_stats.py -o stats_report.csv
```

#### `list_datasets.py`

Lists all datasets in the system.

**Use case**: Getting dataset inventory

```bash
./bin/list_datasets.py --format csv > datasets.csv
```

### Updates

#### `update_dataset_long_description.py`

Updates dataset long descriptions in bulk.

**Use case**: Maintaining dataset documentation

#### `update_dataset_table_schematic_images.py`

Updates schematic images for datasets.

**Use case**: Refreshing dataset visualizations

---

## Validation & Testing

Scripts for validating data integrity and testing functionality.

### File Validation

#### `test_sniffer.py`

Runs Python's `csv.Sniffer` on a text file and prints the first four parsed rows.

**Use case**: Checking which delimiter the uploader's delimiter detection will pick

```bash
./bin/test_sniffer.py -f input.tab
```

**Note**: Prints a spurious "ERROR: No input file included" message when `-f` *is* given (inverted check)

#### `validate_tab_file.py`

Validates tab-delimited files for common issues.

**Use case**: Pre-upload validation

```bash
./bin/validate_tab_file.py -i data.tab
```

#### `validate_3tab_xls_gene_symbols.py`

Validates gene symbols in 3-tab/Excel files.

**Use case**: Ensuring gene symbols match database

#### `validate_file_extension.py`

Checks file extensions match content.

**Use case**: Detecting renamed files

#### `byte_validator.py`

Checks for non-UTF8 characters that can break upload.

**Use case**: Pre-upload validation for encoding issues

```bash
./bin/byte_validator.py -i data.tab
```

### Data Validation

#### `validate_expression_observations_correlation.py`

Validates that expression matrix matches observations.

**Use case**: Ensuring matrix dimensions are correct

#### `validate_observation_ids.py`

Validates observation (cell) IDs are unique and valid.

**Use case**: Pre-upload validation

#### `check_singlecell_column_count.py`

Returns total columns and any rows with mismatched counts.

**Use case**: Finding corrupted rows in single-cell data

```bash
./bin/check_singlecell_column_count.py -i expression.tab
```

### System Testing

#### `test_database_connection.py`

Tests database connectivity.

**Use case**: Setup validation

```bash
./bin/test_database_connection.py
```

#### `test_mysql_stringtype.py`

Tests MySQL string type handling.

**Use case**: Debugging MySQL configuration issues

#### `audit_cache_busting.py`

Scans `www/**/*.html` for local CSS/JS references that lack a `?v=` cache-busting version.

**Use case**: Finding pages that may serve stale assets after a deploy

```bash
./bin/audit_cache_busting.py
```

Reads the current version from `www/cache_version.json` and treats pages that call `insertVersionedJS()`/`insertVersionedCSS()` as compliant. See the [cache busting guide](../../developer/misc/cache_busting_guide.md).

---

## Visualization & SVG

Scripts for managing visualizations, displays, and SVG anatomy diagrams.

### SVG Manipulation

#### `copy_svg_ids_to_class_names.py` / `copy_svg_group_ids_to_class_names.py`

Copies SVG element IDs to class names for styling.

**Use case**: Preparing SVG anatomical diagrams

```bash
./bin/copy_svg_ids_to_class_names.py -i input.svg -o output.svg
```

#### `set_svg_class_names.py`

Sets class names on SVG elements.

**Use case**: Bulk SVG element classification

#### `replace_anatomy_ids_with_class_names.py`

Replaces anatomy IDs with standardized class names.

**Use case**: Standardizing anatomy SVG files

### Display Management

#### `generate_static_display_images.py`

Generates static preview images for displays that don't have one yet (`www/img/dataset_previews/<dataset_id>.<display_id>.png`), and points each dataset owner's default displays at them through `<dataset_id>.single.default.png` and `<dataset_id>.multi.default.png`. A default link that points at a different image is replaced.

**Use case**: Creating dataset thumbnails

```bash
./bin/generate_static_display_images.py -d dataset_id
```

#### `remove_duplicate_layout_displays.py`

Removes duplicate display entries.

**Use case**: Database cleanup after duplicates created

#### `fix_missing_display_config_options.py`

Fixes displays missing configuration options.

**Use case**: Migration after schema changes

### Color & Styling

#### `generate_color_gradient_css.py`

Generates CSS for color gradients.

**Use case**: Creating color schemes for heatmaps

#### `rescore_dataset_coloring_v3.py`

Rescores dataset coloring based on new algorithms.

**Use case**: Updating to improved color schemes

#### `rescore_dataset_scope_dataset_coloring.py` / `rescore_gene_scope_dataset_coloring.py` / `rescore_tissue_scope_dataset_coloring.py`

Rescores coloring at different scopes.

**Use case**: Optimizing color mapping for specific views

### Epigenome Browser (Gosling)

#### `migrate_epiviz_to_gosling.py`

Migrates saved Epiviz curations to Gosling format.

**Use case**: One-time migration from legacy Epiviz displays to Gosling

```bash
./bin/migrate_epiviz_to_gosling.py
```

**Note**: Builds hub, genomes, tracksdb, and groups files for Gosling browser
**Status**: Used during Epiviz to Gosling transition

#### `initialize_tracks_genome_files.py`

Initializes genome annotation files for Gosling epigenome browser.

**Use case**: Setting up genome annotations for Gosling visualization

```bash
./bin/initialize_tracks_genome_files.py --assembly <assembly_name>
```

**Note**: Downloads and formats genome data from Ensembl via BioMart

#### `aggregate_gosling_bigwig_groups.py`

Aggregates bigWig files for Gosling group tracks.

**Use case**: Creating group-level tracks by averaging bigWig signals

```bash
./bin/aggregate_gosling_bigwig_groups.py --hub <hub_file>
```

**Note**: I/O intensive; run as background job for large genomes

#### `convert_STAR_sj_tab_into_biginteract.py`

Converts a STAR `SJ.out.tab` splice-junction file into a bigInteract file (junctions with at least one unique read).

**Use case**: Displaying splice junctions as arcs in a genome browser track

```bash
./bin/convert_STAR_sj_tab_into_biginteract.py --star_file SJ.out.tab \
    --chromsizes_file genome.chrom.sizes --output_file out.bb \
    --bedtobigbed_path /path/to/bedToBigBed
```

**Note**: Requires UCSC `bedToBigBed` and an `interact.as` file in the current directory. Remove chromosomes not present in the chrom-sizes file from the STAR file first.

#### `convert_exon_bed_to_bed12.sh`

Combines a gene/transcript BED6 file and an exon BED6 file (matched on the name column) into BED12 with `blockSizes`/`blockStarts`.

**Use case**: Building gene-model annotation tracks

```bash
./bin/convert_exon_bed_to_bed12.sh genes.bed6 exons.bed6 out.bed12
```

#### `convert_exon_bed_to_bed6and2.sh`

Same inputs as above, but outputs BED6+2 with comma-separated `exonStarts` and `exonEnds` columns.

**Use case**: Annotation tracks that expect explicit exon start/end lists

```bash
./bin/convert_exon_bed_to_bed6and2.sh genes.bed6 exons.bed6 out.bed8
```

#### `create_higlass_annotation_files.sh`

Builds a HiGlass gene-annotation BED (`geneAnnotations.bed`, `geneAnnotationsExonUnions.bed`) for one assembly from NCBI gene data and the UCSC `refGene` table, following the HiGlass data-preparation docs.

**Use case**: Creating gene annotation tracks for a new assembly

```bash
cd bin && ./create_higlass_annotation_files.sh
```

**Note**: No arguments. Edit `ASSEMBLY`/`TAXID` at the top of the script (currently `rn6`/`10116`) and the path to `exonU.py` at the bottom. Output goes to `www/tracks/genomes/v2/<assembly>/`. See also [HiGlass setup](../../developer/setup/higlass.md).

---

## Profiling & Statistics

Scripts for performance profiling and generating statistics.

### Performance Profiling

#### `profile_single_projectr_tsne_run.py`

Profiles ProjectR tSNE computation.

**Use case**: Debugging ProjectR performance issues

### Usage Statistics

#### `get_site_stats.py`

Generates overall site usage statistics.

**Use case**: Reporting to stakeholders

```bash
./bin/get_site_stats.py -o site_stats.json
```

#### `itemize_profile_metrics.py`

Generates detailed metrics for profiles (dataset collections).

**Use case**: Understanding profile usage patterns

### ID Generation

#### `generate_profile_share_ids.py`

Generates share IDs for profiles missing them.

**Use case**: Migration or fixing missing share IDs

```bash
./bin/generate_profile_share_ids.py
```

#### `generate_genecart_share_ids.py` / `generate_share_ids.py`

Generates share IDs for gene carts and other entities.

**Use case**: Enabling sharing functionality

---

## Administration & Maintenance

Miscellaneous administrative and maintenance scripts.

### Data Fixes

#### `fix_array_x_axis.py` / `fix_x.py`

Fixes specific issues with array data.

**Use case**: Addressing known data issues
**Status**: May be dataset-specific, possibly obsolete

#### `fix_double_encoded_json.py`

Fixes double-encoded JSON in database.

**Use case**: Fixing import errors from legacy system

#### `nullify_na_columns.py`

Converts "NA" strings to NULL in database.

**Use case**: Database cleanup

#### `preprocess_zarr_datasets.py`

Preprocesses spatial Zarr datasets with standard single-cell workflow.

**Use case**: Automated preprocessing of spatial transcriptomics datasets

```bash
./bin/preprocess_zarr_datasets.py
```

**Note**: Runs scanpy workflow (highly variable genes, PCA, neighbors, UMAP) on all Zarr datasets in `www/datasets/spatial/`

### User & Permission Management

#### `change_gene_column_case.py`

Changes case of gene symbols (upper/lower/initcap).

**Use case**: Standardizing gene symbol formatting

```bash
./bin/change_gene_column_case.py -i input.tab -o output.tab --mode initcap
```

#### `reassign_curations_to_owner.py`

Reassigns curations to dataset owners.

**Use case**: Fixing ownership after bulk curation
**Note**: Originally created for specific conference scenario

#### `get_email_list.py`

Gets email list of users (for announcements).

**Use case**: User communication

```bash
./bin/get_email_list.py --active_only > emails.txt
```

### External Data Integration

#### `fetch_komp_repository_data.py`

Scrapes gene synonyms and links from the KOMP repository website into `komp_repository_data.p` for `load_komp_repository_data.py`.

**Use case**: Refreshing the KOMP data

**Status**: Possibly legacy (see `load_komp_repository_data.py`)

#### `query_geo.py`

Unfinished stub: holds two example GEO / Entrez search URLs and exits without doing anything. (GEO metadata lookup in the uploader is done by `www/cgi/get_metadata_from_geo.cgi`.)

#### `get_shield_pages.py` / `process_shield_pages.py`

`get_shield_pages.py` downloads gene pages from the SHIELD inner ear database; `process_shield_pages.py` parses them and prints SQL that sets `gene.shield_facs_chart_url` to each gene's FACS chart image (`shield_urls_update.sql` is a saved run).

**Use case**: Linking SHIELD FACS charts to genes

**Status**: Possibly legacy. Added in 2020 and unchanged since; the `shield_facs_chart_url` column is not in `create_schema.sql` and nothing on the website reads it.

### Utilities

#### `calculate_averages_stddev.py`

Calculates averages and standard deviations from Excel files.

**Use case**: Statistical processing of tabular data

```bash
./bin/calculate_averages_stddev.py -i input.xlsx -c config.ini -o output.xlsx
```

#### `tab_file_info.py`

Reports information about tab-delimited files.

**Use case**: Quick file inspection

```bash
./bin/tab_file_info.py -i data.tab
```

#### `create_shortform_url.py`

Converts a long-form gEAR URL into its `/p` short-form equivalent (the reverse of `www/p`).

**Use case**: Generating short share links

```bash
./bin/create_shortform_url.py --url "https://umgear.org/expression.html?share_id=abc123&gene_symbol=Atoh1"
```

**Note**: Supports `expression.html`, `projection.html`, `sc_workbench.html`, `dataset_explorer.html` and `gene_list_manager.html`; see the script docstring for the parameter mapping

#### `export_gene_cart_sql.py`

Exports gene cart (gene list) as SQL.

**Use case**: Backing up or migrating gene lists

#### `parse_apache_error_logs.py`

Parses Apache error logs for patterns.

**Use case**: Debugging production issues

```bash
./bin/parse_apache_error_logs.py -i /var/log/apache2/error.log > summary.txt
```

### Display Helpers

#### `generate_help_ids.py`

Generates help IDs for UI elements.

**Use case**: Maintaining help system

#### `generate_initial_composition_plots.py`

Generates initial composition plots for datasets.

**Use case**: Pre-computing common visualizations

#### `update_plotly_json_db.py`

Updates Plotly JSON configurations in database.

**Use case**: Migrating to new Plotly versions

### Data Manipulation

#### `rename_single_cell_dataset_headers.py`

Renames headers in single-cell datasets.

**Use case**: Standardizing column names

#### `find_duplicated_dataset_genes.py`

Finds duplicate genes within datasets.

**Use case**: Quality control

```bash
./bin/find_duplicated_dataset_genes.py -i dataset.h5ad
```

### Misc

#### `convert_layout_member_datasets_to_displays.py`

Converts old layout structure to new display structure.

**Use case**: Database migration
**Status**: Likely obsolete after migration complete

#### `get_profile_dataset_download_commands.py`

Generates gcloud commands to download profile datasets.

**Use case**: Local testing with production data

```bash
./bin/get_profile_dataset_download_commands.py -p profile_share_id
```

#### `gene_as_xy.py`

Prototype script that plots the expression of one gene against another (with per-cell-type linear regression lines). Written for one dataset (the Kelley P1 cochlea dataset) on a single gEAR instance.

**Use case**: Ad hoc gene-vs-gene scatter plots

```bash
cd bin && ./gene_as_xy.py
```

**Status**: One-off. Dataset path, gene symbols, cell types and the output PNG path are hard-coded; edit the script before running

---

## Notes on Script Status

### Potentially Obsolete Scripts

These scripts may no longer be needed (verify before removal):

- `convert_layout_member_datasets_to_displays.py` - Migration script
- `load_old_gcid_gene_symbols.py` - Legacy system migration
- `get_shield_pages.py` / `process_shield_pages.py` - SHIELD integration; the column they fill is not in the schema or read by the site
- `fetch_komp_repository_data.py` / `load_komp_repository_data.py` - KOMP integration; the `gene_urls` table is not in the schema or read by the site
- `query_geo.py` - unfinished stub
- `fix_x.py` / `fix_array_x_axis.py` - Specific data fixes
- Any script referencing "old" or "legacy" in name

### Scripts Needing Review

- Scripts in Administration & Maintenance may be one-off fixes
- Check with @adkinsrs about current status of migration scripts

## Getting Help

- Most scripts include `--help` flag for detailed usage
- Check script header comments for docstrings
- Ask in team channels about script purpose if unclear
- Create an issue on GitHub for script bugs

## Contributing

When creating new scripts:

1. Include clear docstring explaining purpose
2. Add `--help` argument with argparse
3. Follow naming conventions (verb_noun_object.py)
4. Update this documentation
5. Consider if script should be integrated into API instead
