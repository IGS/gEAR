"""
Tests for gear.device_search and get_device_suggestions.cgi: the device suggestions in the uploader's
metadata form (#390).

Users pick a device by name instead of looking up its OBI term ID. The form loads every suggestion
once: the devices other gEAR datasets already use, then the other OBI devices in the branches gEAR's
data come from (sequencers, microarrays...), which come from OLS and are cached for 30 days. Without OLS, an older cache or only gEAR's devices
are suggested, and a name typed by hand is passed on to the curators.
"""

import json
import os
import re
import subprocess
import sys
import textwrap
import time
from pathlib import Path
from unittest import mock

import pytest
import requests
from gear import device_search as ds
from gear import metadata_fields as mf
from helpers.cgi_harness import run_cgi

FAKES = Path(__file__).resolve().parent / "fakes"
LIB_DIR = Path(__file__).resolve().parents[2] / "lib"

LABELS = {"OBI:0002630": "Illumina NovaSeq 6000", "OBI:0002002": "Illumina HiSeq 2500"}


@pytest.fixture
def labels(monkeypatch):
    """Term names come from the ontology_term cache / OLS; here, from LABELS."""
    monkeypatch.setattr(ds, "_term_labels", lambda term_ids: {t: LABELS.get(t) for t in term_ids})


def cursor_with(rows) -> mock.MagicMock:
    cursor = mock.MagicMock(name="cursor")
    cursor.fetchall.return_value = rows
    return cursor


def ols_page(terms, total_pages=1) -> dict:
    """One page of OLS's term descendants."""
    return {"_embedded": {"terms": terms}, "page": {"totalPages": total_pages}}


NOVASEQ = {"obo_id": "OBI:0002630", "label": "Illumina NovaSeq 6000"}
NOVASEQ_X = {"obo_id": "OBI:0003663", "label": "Illumina NovaSeq X"}
PACBIO = {"obo_id": "OBI:0002633", "label": "PacBio Sequel II"}


@pytest.fixture
def cache_file(tmp_path, monkeypatch):
    """The OBI device cache, in a temporary directory that doesn't exist yet."""
    path = tmp_path / "cache" / "obi_devices.json"
    monkeypatch.setattr(ds, "OBI_DEVICE_CACHE", path)
    return path


def write_cache(path, devices, age_days=0):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"branches": sorted(ds.DEVICE_BRANCHES), "devices": devices}))
    mtime = time.time() - age_days * 24 * 60 * 60
    os.utime(path, (mtime, mtime))


def fail_if_called(*args, **kwargs):
    raise AssertionError("OLS should not be called")


# ---------------------------------------------------------------- devices already used in gEAR


def test_devices_in_use_are_named_and_most_used_first(labels):
    cursor = cursor_with([("OBI:0002630", 12), ("OBI:0002002", 3)])
    devices = ds.devices_in_use(cursor, owner_id=7)
    assert devices == [
        {"id": "OBI:0002630", "label": "Illumina NovaSeq 6000", "source": "gear"},
        {"id": "OBI:0002002", "label": "Illumina HiSeq 2500", "source": "gear"},
    ]


def test_devices_in_use_query_uses_public_and_own_datasets_without_root_term(labels):
    cursor = cursor_with([])
    ds.devices_in_use(cursor, owner_id=7)
    (sql, params), = [c.args for c in cursor.execute.call_args_list]
    assert "is_public = 1 OR owner_id = %s" in sql
    assert "marked_for_removal = 0" in sql
    # The root term means "no term found", so it's never suggested
    assert 7 in params and mf.DEVICE_ROOT in params


def test_device_without_a_name_is_still_suggested_by_id(labels):
    devices = ds.devices_in_use(cursor_with([("OBI:0009999", 1)]), owner_id=None)
    assert devices == [{"id": "OBI:0009999", "label": "OBI:0009999", "source": "gear"}]


# ---------------------------------------------------------------- OBI devices from OLS


def fake_ols(descendants, broken_url_part=None):
    """
    A fake requests.get for OLS. descendants: {branch term ID: [pages of terms under it]}; a
    branch term itself is named after its ID. Records the requested (term ID, kind, page).
    """
    requested = []

    def get(url, params=None, timeout=None):
        if broken_url_part and broken_url_part in url:
            raise requests.ConnectionError("down")
        prefix, number = re.search(r"(OBI|COB)_(\d{7})", url).groups()
        term_id = f"{prefix}:{number}"
        if url.endswith("/descendants"):
            pages = descendants.get(term_id, [[]])
            requested.append((term_id, "descendants", params["page"]))
            payload = ols_page(pages[params["page"]], total_pages=len(pages))
        else:
            requested.append((term_id, "term", None))
            payload = {"obo_id": term_id, "label": f"branch {term_id}"}
        return mock.MagicMock(status_code=200, json=mock.MagicMock(return_value=payload))

    get.requested = requested
    return get


def test_only_the_device_branches_gear_data_come_from_are_fetched(monkeypatch):
    """Most OBI devices (protective clothing, arthropod traps...) are never used for gEAR data."""
    get = fake_ols({})
    monkeypatch.setattr(ds.requests, "get", get)
    ds.fetch_obi_devices()

    assert {term_id for term_id, _kind, _page in get.requested} == set(ds.DEVICE_BRANCHES)
    assert "OBI:0400103" in ds.DEVICE_BRANCHES   # DNA sequencer
    assert "OBI:0001865" in ds.DEVICE_BRANCHES   # assay array (microarrays)
    assert mf.DEVICE_ROOT not in ds.DEVICE_BRANCHES


def test_branch_terms_and_every_page_under_them_are_fetched_and_sorted_by_name(monkeypatch):
    monkeypatch.setattr(ds, "DEVICE_BRANCHES", {"OBI:0400103": "DNA sequencer"})
    get = fake_ols({"OBI:0400103": [[PACBIO, NOVASEQ_X], [NOVASEQ]]})
    monkeypatch.setattr(ds.requests, "get", get)

    assert ds.fetch_obi_devices() == [
        {"id": "OBI:0400103", "label": "branch OBI:0400103"},
        {"id": "OBI:0002630", "label": "Illumina NovaSeq 6000"},
        {"id": "OBI:0003663", "label": "Illumina NovaSeq X"},
        {"id": "OBI:0002633", "label": "PacBio Sequel II"},
    ]
    assert sorted(page for _id, kind, page in get.requested if kind == "descendants") == [0, 1]


def test_obsolete_terms_are_not_obi_devices(monkeypatch):
    monkeypatch.setattr(ds, "DEVICE_BRANCHES", {"OBI:0400103": "DNA sequencer"})
    monkeypatch.setattr(ds.requests, "get", fake_ols({"OBI:0400103": [[
        {"obo_id": "OBI:0000968", "label": "obsolete device", "is_obsolete": True},
        PACBIO,
    ]]}))
    assert [d["id"] for d in ds.fetch_obi_devices()] == ["OBI:0400103", "OBI:0002633"]


def test_a_failed_request_fails_the_whole_fetch(monkeypatch):
    """A partial list would be cached for 30 days, so it's thrown away."""
    monkeypatch.setattr(ds.requests, "get", fake_ols({}, broken_url_part="OBI_0001865"))
    assert ds.fetch_obi_devices() is None


# ---------------------------------------------------------------- the cache


def test_a_fresh_cache_is_used_without_calling_ols(cache_file, monkeypatch):
    write_cache(cache_file, [{"id": "OBI:0002630", "label": "Illumina NovaSeq 6000"}], age_days=29)
    monkeypatch.setattr(ds.requests, "get", fail_if_called)
    assert ds.obi_devices() == [{"id": "OBI:0002630", "label": "Illumina NovaSeq 6000"}]


def test_without_a_cache_the_devices_are_fetched_and_cached(cache_file, monkeypatch):
    monkeypatch.setattr(ds, "fetch_obi_devices", lambda: [{"id": "OBI:0002633", "label": "PacBio Sequel II"}])
    assert ds.obi_devices() == [{"id": "OBI:0002633", "label": "PacBio Sequel II"}]
    assert json.loads(cache_file.read_text())["devices"] == [{"id": "OBI:0002633", "label": "PacBio Sequel II"}]
    assert list(cache_file.parent.iterdir()) == [cache_file]   # no temporary file left behind


def test_an_old_cache_is_refreshed(cache_file, monkeypatch):
    write_cache(cache_file, [{"id": "OBI:0002630", "label": "Illumina NovaSeq 6000"}], age_days=31)
    monkeypatch.setattr(ds, "fetch_obi_devices", lambda: [{"id": "OBI:0002633", "label": "PacBio Sequel II"}])
    assert ds.obi_devices() == [{"id": "OBI:0002633", "label": "PacBio Sequel II"}]
    assert json.loads(cache_file.read_text())["devices"] == [{"id": "OBI:0002633", "label": "PacBio Sequel II"}]


def test_an_old_cache_is_kept_when_ols_is_down(cache_file, monkeypatch):
    write_cache(cache_file, [{"id": "OBI:0002630", "label": "Illumina NovaSeq 6000"}], age_days=90)
    monkeypatch.setattr(ds, "fetch_obi_devices", lambda: None)
    assert ds.obi_devices() == [{"id": "OBI:0002630", "label": "Illumina NovaSeq 6000"}]
    assert json.loads(cache_file.read_text())["devices"] == [{"id": "OBI:0002630", "label": "Illumina NovaSeq 6000"}]


def test_a_cache_of_other_branches_is_refreshed(cache_file, monkeypatch):
    """After DEVICE_BRANCHES changes, a cache made with the old branches isn't used, however new."""
    cache_file.parent.mkdir(parents=True)
    cache_file.write_text(json.dumps({"branches": ["COB:0001300"], "devices": [{"id": "OBI:0002800", "label": "PPE"}]}))
    monkeypatch.setattr(ds, "fetch_obi_devices", lambda: [{"id": "OBI:0002633", "label": "PacBio Sequel II"}])
    assert ds.obi_devices() == [{"id": "OBI:0002633", "label": "PacBio Sequel II"}]
    assert json.loads(cache_file.read_text())["branches"] == sorted(ds.DEVICE_BRANCHES)


def test_no_cache_and_ols_down_gives_no_obi_devices(cache_file, monkeypatch):
    monkeypatch.setattr(ds, "fetch_obi_devices", lambda: None)
    assert ds.obi_devices() == []
    assert not cache_file.exists()


def test_a_cache_that_cant_be_written_still_gives_the_devices(tmp_path, monkeypatch):
    blocked = tmp_path / "not_a_directory"
    blocked.write_text("")
    monkeypatch.setattr(ds, "fetch_obi_devices", lambda: [{"id": "OBI:0002633", "label": "PacBio Sequel II"}])
    assert ds.obi_devices(blocked / "obi_devices.json") == [{"id": "OBI:0002633", "label": "PacBio Sequel II"}]


# ---------------------------------------------------------------- all suggestions


def test_gear_devices_come_first_then_spatial_instruments_then_obi_devices_each_once(labels, monkeypatch):
    monkeypatch.setattr(ds, "obi_devices", lambda: [
        {"id": "OBI:0002630", "label": "Illumina NovaSeq 6000"},   # also used in gEAR
        {"id": "OBI:0003663", "label": "Illumina NovaSeq X"},
    ])
    assert ds.device_suggestions(cursor_with([("OBI:0002002", 4), ("OBI:0002630", 2)]), owner_id=7) == [
        {"id": "OBI:0002002", "label": "Illumina HiSeq 2500", "source": "gear"},
        {"id": "OBI:0002630", "label": "Illumina NovaSeq 6000", "source": "gear"},
        # OBI has no instruments for imaging-based spatial platforms; EFO's are suggested
        {"id": "EFO:0022615", "label": "10x Xenium", "source": "efo"},
        {"id": "EFO:0920059", "label": "CosMx SMI", "source": "efo"},
        {"id": "OBI:0003663", "label": "Illumina NovaSeq X", "source": "obi"},
    ]


# ---------------------------------------------------------------- the CGI


def test_cgi_suggests_gear_devices_first_without_ols():
    db = {
        "sessions": {"sess-1": 7},
        "sql": [
            {"match": "SELECT device, COUNT(*)", "rows": [["OBI:0002630", 12]]},
            {"match": "FROM ontology_term", "rows": [["OBI:0002630", "Illumina NovaSeq 6000"]]},
        ],
    }
    result = run_cgi("get_device_suggestions.cgi", query={"session_id": "sess-1"}, db=db,
                     fake_modules={"requests": FAKES / "no_network_requests.py"})
    body = result.json()
    assert body["success"] == 1, result.stderr[-2000:]
    # Any OBI devices after it come from a local cache file, if this checkout has one
    assert body["devices"][0] == {"id": "OBI:0002630", "label": "Illumina NovaSeq 6000", "source": "gear"}
    assert [d["id"] for d in body["devices"]].count("OBI:0002630") == 1
    (select,) = [entry for entry in result.logged("sql") if "SELECT device" in json.dumps(entry)]
    assert 7 in select["params"]
    assert result.writes() == []


# ---------------------------------------------------------------- speed


def test_device_suggestions_do_not_load_the_analysis_libraries(tmp_path):
    """
    Device suggestions load with the upload page. Looking up term names through gear.ontology
    imported scanpy and pandas, which added seconds to every request.
    """
    # A fresh interpreter, since this test session has already imported scanpy
    code = textwrap.dedent(f"""
        import sys
        from pathlib import Path
        from unittest import mock
        sys.path.insert(0, {str(LIB_DIR)!r})

        import gear.db
        def no_database(self):
            raise RuntimeError("no database")
        gear.db.MySQLDB.connect = no_database

        import requests
        def no_network(*args, **kwargs):
            raise requests.ConnectionError("no network")
        requests.get = no_network
        requests.Session.get = no_network

        from gear import device_search
        device_search.OBI_DEVICE_CACHE = Path({str(tmp_path / "obi_devices.json")!r})
        cursor = mock.MagicMock()
        cursor.fetchall.return_value = [("OBI:0002630", 3)]
        device_search.device_suggestions(cursor, None)
        print(",".join(m for m in ("scanpy", "pandas", "anndata") if m in sys.modules))
    """)
    result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stderr[-2000:]
    assert result.stdout.strip() == ""
