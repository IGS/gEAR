"""
Tests for get_method_suggestions.cgi: suggestions for the experimental method fields in the
uploader's metadata form (#390).

The library construction method, RNA extraction method and microarray hybridization protocol are
free text. Like the PI names, values other gEAR datasets already use are suggested, so users can
pick one instead of typing it again with a different spelling.
"""

import json

from helpers.cgi_harness import run_cgi

METHOD_FIELDS = ("library_cons_method", "rna_extraction_method", "microarray_hybridization_protocol")


def method_queries(result):
    """{field: the logged SELECT for that field}"""
    queries = {}
    for entry in result.logged("sql"):
        for field in METHOD_FIELDS:
            if f"SELECT {field}," in json.dumps(entry):
                queries[field] = entry
    return queries


def test_suggests_values_other_datasets_use_for_each_method_field():
    db = {
        "sessions": {"sess-1": 7},
        "sql": [
            {"match": "SELECT library_cons_method,",
             "rows": [["Chromium Single Cell 3' v3 (10x Genomics)", 9], ["Nextera XT (Illumina)", 2]]},
            {"match": "SELECT rna_extraction_method,", "rows": [["RNeasy Mini Kit (Qiagen)", 4]]},
            {"match": "SELECT microarray_hybridization_protocol,", "rows": []},
        ],
    }
    result = run_cgi("get_method_suggestions.cgi", query={"session_id": "sess-1"}, db=db)

    body = result.json()
    assert body["success"] == 1, result.stderr[-2000:]
    assert body["methods"] == {
        "library_cons_method": ["Chromium Single Cell 3' v3 (10x Genomics)", "Nextera XT (Illumina)"],
        "rna_extraction_method": ["RNeasy Mini Kit (Qiagen)"],
        "microarray_hybridization_protocol": [],
    }
    assert result.writes() == []


def test_only_public_datasets_and_the_users_own_are_used():
    db = {"sessions": {"sess-1": 7}}
    result = run_cgi("get_method_suggestions.cgi", query={"session_id": "sess-1"}, db=db)

    queries = method_queries(result)
    assert set(queries) == set(METHOD_FIELDS), result.stderr[-2000:]
    for entry in queries.values():
        assert "is_public = 1 OR owner_id = %s" in entry["query"]
        assert "marked_for_removal = 0" in entry["query"]
        assert 7 in entry["params"]


def test_without_a_session_only_public_datasets_are_used():
    result = run_cgi("get_method_suggestions.cgi", query={}, db={})

    assert result.json()["success"] == 1, result.stderr[-2000:]
    queries = method_queries(result)
    assert set(queries) == set(METHOD_FIELDS)
    for entry in queries.values():
        assert -1 in entry["params"]


def test_long_method_descriptions_are_not_suggested():
    """A pasted paragraph describing the method would make an unreadable suggestion."""
    result = run_cgi("get_method_suggestions.cgi", query={}, db={})

    queries = method_queries(result)
    assert set(queries) == set(METHOD_FIELDS), result.stderr[-2000:]
    for field, entry in queries.items():
        assert f"CHAR_LENGTH({field}) <= %s" in entry["query"]
        assert 200 in entry["params"]
