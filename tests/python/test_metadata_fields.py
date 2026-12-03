"""gear.metadata_fields and MetadataValidator.validate_values: the v2 dataset metadata template (#390)."""

import re
from pathlib import Path

import pandas as pd
import pytest
from gear import metadata_fields as mf
from gear.metadatavalidator import MetadataValidator

VALID = {
    "contact_name": "Jane Doe",
    "contact_email": "jane@example.org",
    "contact_institute": "IGS",
    "title": "A dataset",
    "summary": "What was done",
    "dataset_type": "single-cell-rnaseq",
    "reference_annot_id": "Ensembl:93",
    "sample_taxid": "NCBI:txid10090",
    "device": "OBI:0002630",
    "library_cons_method": "Kit A",
    "rna_extraction_method": "Kit B",
    "assay": "OBI:0002631",
    "normalization_method": "TPM",
    "log_transformation": "No Transformation",
    "primary_analysis_completed": "No",
}


@pytest.mark.parametrize("name, value, expected", [
    ("sample_taxid", "10090", "NCBI:txid10090"),
    ("sample_taxid", "txid10090", "NCBI:txid10090"),
    ("sample_taxid", " ncbi:txid9606 ", "NCBI:txid9606"),
    ("sample_taxid", 9606, "NCBI:txid9606"),
    ("sample_taxid", "mouse", "mouse"),
    ("pubmed_id", "25855195", "PMID:25855195"),
    ("pubmed_id", "pmid: 25855195", "PMID:25855195"),
    ("device", "obi_0002630", "OBI:0002630"),
    ("reference_annot_id", "ensembl: 93", "Ensembl:93"),
    ("reference_annot_id", "refseq:GCF_000001635.27", "RefSeq:GCF_000001635.27"),
    ("repository_accession", "GSE168901", "GEO:GSE168901"),
    ("repository_accession", "arrayexpress:E-MTAB-11634", "ArrayExpress:E-MTAB-11634"),
    ("dataset_type", "Single cell RNA-Seq", "single-cell-rnaseq"),
    ("dataset_type", "single-nucleus-rnaseq", "single-nucleus-rnaseq"),
    ("dataset_type", "Single-Nucleus-RNAseq", "single-nucleus-rnaseq"),
    ("dataset_type", "Spatial", "spatial"),
    ("dataset_type", "Epigenome", "gosling"),
    ("dataset_type", "epigenomics", "gosling"),
    ("dataset_type", "gosling", "gosling"),
    ("log_transformation", "log2 TRANSFORMATION", "log2 transformation"),
    ("log_transformation", "Natural log transformation", "natural log transformation"),
    ("log_transformation", "ln", "natural log transformation"),
    ("log_transformation", "log1p", "natural log transformation"),
    ("log_transformation", "Natural Log", "natural log transformation"),
    ("log_transformation", "ln(x + 1)", "natural log transformation"),
    ("log_transformation", "log2(x+1)", "log2 transformation"),
    ("log_transformation", "LOG10", "log10 transformation"),
    ("log_transformation", "none", "No Transformation"),
    ("log_transformation", "log(x+1)", "log(x+1)"),     # no base given, so left for validation to report
    ("primary_analysis_completed", "yes", "Yes"),
    ("pi_name", "  Jane   Doe ", "Jane Doe"),
    ("title", "  padded  ", "padded"),
    # Invisible characters pasted from Word, Excel or the web (#59)
    ("title", "\ufeffRNA\u200b-seq\x07 of \u03b2 cells", "RNA-seq of \u03b2 cells"),
    ("summary", "Line one.\r\nLine\u00a0two.\u2028Line three.", "Line one.\r\nLine two.\nLine three."),
    ("title", "\u200b\u00ad", None),
    ("title", "", None),
    ("title", float("nan"), None),
    ("title", "None", None),
])
def test_normalize_value(name, value, expected):
    assert mf.normalize_value(name, value) == expected


def test_parsers():
    assert mf.parse_taxon_id("NCBI:txid10090") == 10090
    assert mf.parse_taxon_id("mouse") is None
    assert mf.parse_pubmed_id("PMID:25855195") == "25855195"
    assert mf.parse_reference_annotation("Ensembl:93") == ("Ensembl", "93")
    assert mf.parse_reference_annotation("GenBank:GCA_000001635.9") == ("GenBank", "GCA_000001635.9")
    assert mf.parse_reference_annotation(None) == (None, None)
    assert mf.parse_repository_accession("GEO:GSE1") == ("GEO", "GSE1")
    assert mf.parse_yes_no("Yes") == 1 and mf.parse_yes_no("no") == 0 and mf.parse_yes_no(None) is None


@pytest.mark.parametrize("value, missing, stand_in", [
    ("not applicable", True, False),
    (" Not Collected ", True, False),
    ("restricted access", True, False),
    ("Unavailable", True, False),
    ("N/A", False, True),
    ("unknown", False, True),
    ("none", False, False),
    ("P7", False, False),
    (None, False, False),
    (float("nan"), False, False),
])
def test_missing_values(value, missing, stand_in):
    assert mf.is_missing_value(value) is missing
    assert mf.is_missing_value_stand_in(value) is stand_in


@pytest.mark.parametrize("series, expected", [
    (pd.Series(pd.Categorical(["not applicable", "Not applicable"])), True),
    (pd.Series(["not collected", "", None]), True),
    (pd.Series(["not collected", "P7"]), False),
    # Datasets uploaded before MISSING_VALUES, or with the upload warning ignored
    (pd.Series(pd.Categorical(["N/A", "unknown", "not applicable"])), True),
    (pd.Series(["NA", "female"]), False),
    (pd.Series(pd.Categorical(["female", "not collected"])), False),
    (pd.Series(["", ""]), False),
    (pd.Series([1, 2]), False),
])
def test_holds_only_missing_values(series, expected):
    assert mf.holds_only_missing_values(series) is expected


def test_sample_template_describes_missing_values():
    assert all(v in mf.MISSING_VALUE_NOTE for v in mf.MISSING_VALUES)
    assert not set(mf.MISSING_VALUES) & set(mf.MISSING_VALUE_STAND_INS)


def test_split_keywords_dedupes_case_insensitively():
    assert mf.split_keywords("Atoh1 knockout, expression profile ,atoh1 KNOCKOUT,,") == ["Atoh1 knockout", "expression profile"]
    assert mf.split_keywords(None) == []


def test_upgrade_legacy_values():
    """v1 spreadsheet / form fields are mapped onto their v2 names."""
    upgraded = mf.upgrade_legacy_values({
        "annotation_source": "ensembl", "annotation_release_number": 93.0,
        "geo_accession": " GSE12345 ", "tags": "a, b", "taxon_id": "9606",
    })
    assert upgraded["reference_annot_id"] == "Ensembl:93"
    assert upgraded["repository_accession"] == "GEO:GSE12345"
    assert upgraded["keywords"] == "a, b"
    assert upgraded["sample_taxid"] == "9606"


def test_upgrade_legacy_values_keeps_v2_values():
    upgraded = mf.upgrade_legacy_values({"reference_annot_id": "RefSeq:GCF_1", "annotation_source": "Ensembl",
                                         "annotation_release_number": 93})
    assert upgraded["reference_annot_id"] == "RefSeq:GCF_1"


def test_template_dataset_types_use_labels():
    assert mf.TEMPLATE_DATASET_TYPES == ("single-cell-rnaseq", "single-nucleus-rnaseq", "bulk-rnaseq", "microarray",
                                         "spatial", "epigenome")
    assert all(mf.normalize_value("dataset_type", t) in mf.FIELDS_BY_NAME["dataset_type"].choices
               for t in mf.TEMPLATE_DATASET_TYPES)


def test_required_attributes_follow_the_template():
    required = set(MetadataValidator().required_atts)
    assert {"contact_email", "sample_taxid", "title", "summary", "reference_annot_id",
            "normalization_method", "log_transformation"} <= required
    # Experimental methods are optional (#390), and gEAR fills in the assay
    assert not {"device", "library_cons_method", "rna_extraction_method",
                "microarray_hybridization_protocol", "assay"} & required
    assert "pubmed_id" not in required


def test_valid_metadata_has_no_errors():
    assert MetadataValidator.validate_values(VALID) == ({}, {})


def test_shortcuts_are_accepted():
    errors, _ = MetadataValidator.validate_values({**VALID, "sample_taxid": "10090", "pubmed_id": "123456",
                                                   "repository_accession": "GSE1", "device": "obi:0002630"})
    assert errors == {}


@pytest.mark.parametrize("field, value", [
    ("contact_email", "not-an-email"),
    ("reference_annot_id", "93"),
    ("reference_annot_id", "UCSC:hg38"),
    ("repository_accession", "SRA:SRP1"),
    ("sample_taxid", "mouse"),
    ("pubmed_id", "PMC123"),
    ("device", "Illumina NovaSeq"),
    ("assay", "OBI:123"),
    ("dataset_type", "proteomics"),
    ("log_transformation", "log(x+1)"),
    ("log_transformation", "sqrt"),
    ("primary_analysis_completed", "maybe"),
    ("title", "x" * 256),
    ("reference_annot_id", "RefSeq:" + "x" * 51),
    ("reference_annot_id", "Ensembl:" + "x" * 51),
    ("repository_accession", "GEO:GSE" + "1" * 48),
    ("pubmed_id", "PMID:" + "1" * 21),
])
def test_invalid_values_are_errors(field, value):
    errors, _ = MetadataValidator.validate_values({**VALID, field: value})
    assert set(errors) == {field}


def test_missing_required_fields():
    errors, _ = MetadataValidator.validate_values({})
    assert set(errors) == {f.name for f in mf.FIELDS if f.is_required({})}
    assert all(message == "This field is required." for message in errors.values())


# ---------------------------------------------------------------- experimental methods (#390)
# Testers found the required experimental methods tedious enough to put people off uploading.
#  Only the fields that change how gEAR shows the data stay required; a missing method is a warning.

EXPERIMENTAL_METHODS = ("device", "library_cons_method", "rna_extraction_method")


def test_experimental_methods_are_optional_with_a_warning():
    values = {name: value for name, value in VALID.items() if name not in EXPERIMENTAL_METHODS}
    errors, warnings = MetadataValidator.validate_values(values)
    assert errors == {}
    assert set(warnings) == {"experimental_methods"}


def test_no_experimental_methods_warning_when_all_are_given():
    _, warnings = MetadataValidator.validate_values(VALID)
    assert "experimental_methods" not in warnings


def test_microarray_hybridization_protocol_is_optional_with_a_warning():
    errors, warnings = MetadataValidator.validate_values({**VALID, "dataset_type": "microarray"})
    assert errors == {}
    assert set(warnings) == {"experimental_methods"}

    _, warnings = MetadataValidator.validate_values({**VALID, "dataset_type": "microarray",
                                                     "microarray_hybridization_protocol": "Affymetrix GeneChip"})
    assert warnings == {}


@pytest.mark.parametrize("name", ["normalization_method", "log_transformation", "dataset_type"])
def test_fields_that_change_how_data_is_shown_stay_required(name):
    errors, _ = MetadataValidator.validate_values({k: v for k, v in VALID.items() if k != name})
    assert set(errors) == {name}


# ---------------------------------------------------------------- log transformation of epigenome data (#390)
# Epigenome (Gosling) datasets are genome tracks, not an expression matrix, so no tool reads their
#  log transformation. Asking for one would force uploaders to pick a meaningless value.

@pytest.mark.parametrize("dataset_type", ["gosling", "epigenome"])
def test_log_transformation_is_optional_for_epigenome_datasets(dataset_type):
    values = {k: v for k, v in VALID.items() if k != "log_transformation"}
    errors, _ = MetadataValidator.validate_values({**values, "dataset_type": dataset_type})
    assert errors == {}


@pytest.mark.parametrize("dataset_type", [t for t in mf.DATASET_TYPES + mf.GEAR_ONLY_DATASET_TYPES if t != "gosling"])
def test_log_transformation_is_required_for_expression_datasets(dataset_type):
    field = mf.FIELDS_BY_NAME["log_transformation"]
    assert field.is_required({"dataset_type": dataset_type})
    # Required too while the dataset type is still blank
    assert field.is_required({})


def test_log_transformation_is_not_required_for_gosling():
    assert not mf.FIELDS_BY_NAME["log_transformation"].is_required({"dataset_type": "gosling"})


# ---------------------------------------------------------------- assay filled in by gEAR (#390)


def test_assay_is_not_asked_for():
    """gEAR fills in the assay from the dataset type (and spatial platform), so leaving it out is fine."""
    errors, warnings = MetadataValidator.validate_values({k: v for k, v in VALID.items() if k != "assay"})
    assert errors == {}
    assert warnings == {}


@pytest.mark.parametrize("dataset_type, spatial_format, expected", [
    ("single-cell-rnaseq", None, "OBI:0002631"),
    ("single-nucleus-rnaseq", None, "OBI:0003109"),
    ("bulk-rnaseq", None, "OBI:0003090"),
    ("microarray", None, "OBI:0400147"),
    # The spatial platforms have assay terms in EFO, not OBI
    ("spatial", "visium", "EFO:0010961"),
    ("spatial", "visium_hd", "EFO:0920058"),
    ("spatial", "visiumhd", "EFO:0920058"),
    ("spatial", "xenium", "EFO:0920126"),
    ("spatial", "cosmx", "EFO:0022994"),
    ("spatial", "geomx", "EFO:0920109"),
    ("spatial", "curio", "EFO:0920001"),
    ("spatial", None, None),
    # A track hub can mix assays (ATAC-seq, CUT&RUN, ...), so no single term fits
    ("gosling", None, None),
    (None, None, None),
])
def test_default_assay(dataset_type, spatial_format, expected):
    assert mf.default_assay(dataset_type, spatial_format) == expected


@pytest.mark.parametrize("value, expected", [
    ("EFO:0010961", "EFO:0010961"),
    ("efo_0010961", "EFO:0010961"),
    ("OBI:0002631", "OBI:0002631"),
])
def test_assay_accepts_obi_and_efo_terms(value, expected):
    assert mf.normalize_value("assay", value) == expected
    errors, _ = MetadataValidator.validate_values({**VALID, "assay": value})
    assert errors == {}


def test_device_root_term_is_current():
    """OBI made its 'device' term (OBI:0000968) obsolete; the branch root is now COB:0001300."""
    assert mf.DEVICE_ROOT == "COB:0001300"
    errors, warnings = MetadataValidator.validate_values({**VALID, "device": "COB:0001300"})
    assert errors == {}
    assert set(warnings) == {"device"}


def test_device_description_is_an_optional_free_text_field():
    """For a device with no OBI term, or several devices, the user names them here (#390)."""
    field = mf.FIELDS_BY_NAME["device_description"]
    assert not field.required
    assert field.max_length == 255
    assert field.column is None   # passed to the curators as a curation flag, not its own column
    errors, warnings = MetadataValidator.validate_values(
        {**VALID, "device": mf.DEVICE_ROOT, "device_description": "NovaSeq 6000 and NextSeq 500"})
    assert errors == {}
    assert "experimental_methods" not in warnings


def test_obsolete_device_root_term_is_read_as_the_current_one():
    """Spreadsheets filled in from the earlier instructions give OBI:0000968."""
    assert mf.normalize_value("device", "OBI:0000968") == mf.DEVICE_ROOT


def test_keyword_limits():
    errors, _ = MetadataValidator.validate_values({**VALID, "keywords": "a, b, c, d, e, f, g"})
    assert set(errors) == {"keywords"}
    errors, _ = MetadataValidator.validate_values({**VALID, "keywords": "x" * 56})
    assert set(errors) == {"keywords"}


def test_obi_root_terms_are_warnings_not_errors():
    errors, warnings = MetadataValidator.validate_values({**VALID, "device": mf.DEVICE_ROOT, "assay": mf.OBI_ASSAY_ROOT})
    assert errors == {}
    assert set(warnings) == {"device", "assay"}


def test_long_values_that_fit_their_columns_are_accepted():
    errors, _ = MetadataValidator.validate_values({**VALID, "reference_annot_id": "GenBank:" + "x" * 50,
                                                   "repository_accession": "ArrayExpress:E-" + "x" * 80,
                                                   "pubmed_id": "PMID:" + "1" * 20})
    assert errors == {}


def _schema_column_widths(table: str) -> dict:
    """
    {column: width in characters} for a table in create_schema.sql. TEXT and MEDIUMTEXT widths are in bytes,
    so a utf8mb4 column, at up to 4 bytes a character, holds a quarter as many characters.
    """
    schema = (Path(__file__).resolve().parents[2] / "create_schema.sql").read_text()
    body = re.search(rf"CREATE TABLE {table} \((.*?)\) ENGINE", schema, re.S).group(1)
    widths = {}
    text_bytes = {"TEXT": 65535, "MEDIUMTEXT": 16777215}
    for name, column_type, width, rest in re.findall(r"^\s*(\w+)\s+(VARCHAR|MEDIUMTEXT|TEXT)\b(?:\((\d+)\))?(.*)$", body, re.M | re.I):
        if column_type.upper() == "VARCHAR":
            widths[name] = int(width)
        else:
            widths[name] = text_bytes[column_type.upper()] // (4 if "utf8mb4" in rest else 1)
    return widths


def test_field_limits_fit_the_database_columns():
    """Values that pass validation must fit their columns, so saving the dataset can't fail on length (#1323, #340)."""
    widths = _schema_column_widths("dataset")
    for f in mf.FIELDS:
        if f.column not in widths:
            continue
        longest_choice = max((len(c) for c in f.choices), default=0)
        if f.max_length or longest_choice:
            assert (f.max_length or longest_choice) <= widths[f.column], f.name
        else:
            # Fixed-format values like OBI:0002630
            assert f.pattern and len(f.example) <= widths[f.column], f"{f.name} has no length limit"

    assert mf.ANNOTATION_RELEASE_MAX_LENGTH == widths["annotation_release"]
    assert mf.GEO_ID_MAX_LENGTH == widths["geo_id"]
    assert mf.PUBMED_ID_MAX_LENGTH == widths["pubmed_id"]
    assert mf.MAX_KEYWORD_LENGTH == _schema_column_widths("tag")["label"]


def test_device_accepts_efo_instrument_terms():
    """OBI has no spatial imaging instruments; EFO does (10x Xenium, CosMx SMI)."""
    assert mf.normalize_value("device", "efo_0022615") == "EFO:0022615"
    errors, _warnings = MetadataValidator.validate_values({**VALID, "device": "EFO:0022615"})
    assert "device" not in errors


@pytest.mark.parametrize("dataset_type, spatial_format, expected", [
    ("spatial", "xenium", "EFO:0022615"),   # 10x Xenium
    ("spatial", "cosmx", "EFO:0920059"),    # CosMx SMI
    ("spatial", "visium", None),            # sequencing-based: the device is the sequencer
    ("spatial", None, None),
    ("single-cell", None, None),
])
def test_default_device_for_imaging_spatial_platforms(dataset_type, spatial_format, expected):
    assert mf.default_device(dataset_type, spatial_format) == expected
