"""
device_search.py - Device suggestions for the uploader's metadata form (GitHub issue #390).

Users pick the device (instrument) used to generate their data by name rather than by looking up
its OBI term ID. The form loads every suggestion once, and the browser filters them as the user
types. Suggestions are:
  1. devices other gEAR datasets already use (public datasets and the user's own), most used first
  2. the other OBI devices in the branches gEAR's data come from (sequencers, microarrays and their
     readers, microscopes), by name. Most of OBI's devices (protective clothing, arthropod traps,
     NMR parts and so on) are never used for gEAR data, so they aren't suggested, though users can
     still type any device.

These OBI devices come from the EBI Ontology Lookup Service (OLS4) and are saved in a cache file that
is refreshed when it's more than 30 days old. If OLS can't be reached, an older cache file is used;
without one, only gEAR's devices are suggested. A device name typed by hand is passed on to the
curators either way (see gear.metadata.find_curation_flags).
"""

import json
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote

import geardb
import requests
from gear import metadata_fields as mf

# Not gear.ontology: it loads pandas and scanpy, which would add seconds to each request
from gear.ontology_terms import lookup_terms

# The parts of OBI's device hierarchy (under metadata_fields.DEVICE_ROOT) that gEAR's data come
#  from. Each term is suggested along with every device under it.
DEVICE_BRANCHES = {
    "OBI:0400103": "DNA sequencer",       # RNA-seq (bulk, single-cell, single-nucleus), epigenome
    "OBI:0001865": "assay array",         # microarrays (Affymetrix, Illumina BeadChip, Agilent, nCounter)
    "OBI:0400104": "array scanner",       # microarray readers
    "OBI:0001109": "bead array reader",
    "OBI:0400169": "microscope",          # imaging-based spatial data
}

# OLS wants a term's IRI URL-encoded twice in the path
OLS_TERMS_URL = "https://www.ebi.ac.uk/ols4/api/ontologies/obi/terms/"
OLS_TIMEOUT = 10   # seconds, per request

# OLS returns at most 50 terms per page whatever size is asked for
OLS_PAGE_SIZE = 500

OBI_DEVICE_CACHE = Path(__file__).resolve().parents[2] / "www" / "cache" / "ontology" / "obi_devices.json"
CACHE_MAX_AGE = 30 * 24 * 60 * 60   # seconds


def _term_labels(term_ids: list[str]) -> dict:
    """{term_id: name or None}, from the ontology_term cache, then OLS (see gear.ontology_terms)."""
    return lookup_terms(term_ids)


def devices_in_use(cursor, owner_id: int | None) -> list[dict]:
    """
    Devices given for gEAR datasets the user can see (public, or their own), most used first, as
    [{"id": "OBI:0002630", "label": "Illumina NovaSeq 6000", "source": "gear"}, ...]. A term whose
    name can't be found is labeled with its ID.
    """
    cursor.execute("""
        SELECT device, COUNT(*) AS dataset_count
          FROM dataset
         WHERE device IS NOT NULL AND device != '' AND device != %s
           AND marked_for_removal = 0
           AND (is_public = 1 OR owner_id = %s)
         GROUP BY device
         ORDER BY dataset_count DESC, device
    """, (mf.DEVICE_ROOT, owner_id if owner_id is not None else -1))
    term_ids = [device for device, _count in cursor.fetchall()]
    labels = _term_labels(term_ids) if term_ids else {}
    return [{"id": term_id, "label": labels.get(term_id) or term_id, "source": "gear"} for term_id in term_ids]


def _term_url(term_id: str) -> str:
    """The OLS URL of an OBI term, e.g. 'OBI:0400103' -> .../terms/http%253A%252F%252Fpurl..."""
    iri = f"http://purl.obolibrary.org/obo/{term_id.replace(':', '_')}"
    return OLS_TERMS_URL + quote(quote(iri, safe=""), safe="")


def _get_json(url: str, params: dict | None = None) -> dict:
    response = requests.get(url, params=params, timeout=OLS_TIMEOUT)
    response.raise_for_status()
    return response.json()


def _fetch_branch(term_id: str) -> list[dict]:
    """The OLS records of a branch term and of every term under it."""
    terms = [_get_json(_term_url(term_id))]
    page, total_pages = 0, 1
    while page < total_pages:
        result = _get_json(f"{_term_url(term_id)}/descendants", {"size": OLS_PAGE_SIZE, "page": page})
        terms += result.get("_embedded", {}).get("terms", [])
        total_pages = result.get("page", {}).get("totalPages", 1)
        page += 1
    return terms


def fetch_obi_devices() -> list[dict] | None:
    """
    The current OBI devices in DEVICE_BRANCHES, sorted by name, as [{"id": "OBI:0002630", "label":
    "Illumina NovaSeq 6000"}, ...], or None if OLS couldn't be reached. Obsolete terms are left out.
    A partial list (some requests failed) counts as a failure, so it isn't cached.
    """
    try:
        with ThreadPoolExecutor(max_workers=len(DEVICE_BRANCHES)) as pool:
            branches = list(pool.map(_fetch_branch, DEVICE_BRANCHES))
    except (requests.RequestException, ValueError) as e:
        print(f"Could not fetch the OBI devices from OLS: {e}", file=sys.stderr)
        return None

    devices = {}
    for terms in branches:
        for term in terms:
            term_id, label = term.get("obo_id"), term.get("label")
            if not term_id or not label or term.get("is_obsolete") or term_id == mf.DEVICE_ROOT:
                continue
            devices.setdefault(term_id, {"id": term_id, "label": label})
    return sorted(devices.values(), key=lambda device: device["label"].lower())


def _read_cache(cache_path: Path) -> tuple[list | None, float | None]:
    """
    (devices, age in seconds) from the cache file, or (None, None) if there is no usable one. A
    cache of different branches (DEVICE_BRANCHES has changed since) isn't usable.
    """
    try:
        age = time.time() - cache_path.stat().st_mtime
        cache = json.loads(cache_path.read_text())
        if cache.get("branches") != sorted(DEVICE_BRANCHES):
            return None, None
        return cache["devices"], age
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return None, None


def _write_cache(cache_path: Path, devices: list[dict]) -> None:
    """Saves the devices, replacing the file in one step so a reader never sees half of it."""
    try:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        temp_path = cache_path.with_name(f"{cache_path.name}.{os.getpid()}.tmp")
        temp_path.write_text(json.dumps({"branches": sorted(DEVICE_BRANCHES), "devices": devices}))
        os.replace(temp_path, cache_path)
    except OSError as e:
        # Suggestions still work, but every page load will fetch from OLS until this is fixed
        print(f"Could not save the OBI device cache {cache_path}: {e}", file=sys.stderr)


def obi_devices(cache_path: Path | None = None) -> list[dict]:
    """
    The OBI devices in DEVICE_BRANCHES, from the cache file while it's less than CACHE_MAX_AGE old,
    otherwise fetched from OLS (and cached). If OLS can't be reached, an older cache is used, else [].
    """
    cache_path = cache_path or OBI_DEVICE_CACHE
    cached, age = _read_cache(cache_path)
    if cached is not None and age < CACHE_MAX_AGE:
        return cached

    fetched = fetch_obi_devices()
    if fetched:
        _write_cache(cache_path, fetched)
        return fetched
    return cached or []


def device_suggestions(cursor, owner_id: int | None) -> list[dict]:
    """
    Every device suggestion, each once: gEAR's own devices, most used first, then EFO's instruments
    for imaging-based spatial platforms (which OBI doesn't have), then the other OBI devices in
    DEVICE_BRANCHES by name. "source" is "gear", "efo" or "obi".
    """
    suggestions = devices_in_use(cursor, owner_id)
    seen = {device["id"] for device in suggestions}
    spatial = [{"id": term_id, "label": label, "source": "efo"} for term_id, label in mf.SPATIAL_DEVICE_LABELS.items()]
    obi = [{**device, "source": "obi"} for device in obi_devices()]
    for device in spatial + obi:
        if device["id"] not in seen:
            suggestions.append(device)
            seen.add(device["id"])
    return suggestions


def is_known_device(term_id: str) -> bool | None:
    """
    Whether the device term is one gEAR suggests: an EFO spatial instrument, an OBI device in the
    cache file, or a device another dataset already uses. Only the cache file is read, never OLS.
    None if it can't be told (no cache file yet, or the database can't be reached).
    """
    if term_id in mf.SPATIAL_DEVICE_LABELS:
        return True
    cached, _age = _read_cache(OBI_DEVICE_CACHE)
    if not cached:
        return None
    if any(device["id"] == term_id for device in cached):
        return True
    try:
        cnx = geardb.Connection()
        cursor = cnx.get_cursor()
        cursor.execute("SELECT 1 FROM dataset WHERE device = %s AND marked_for_removal = 0 LIMIT 1", (term_id,))
        used = cursor.fetchone() is not None
        cursor.close()
        cnx.close()
    except Exception as e:
        print(f"Could not check whether datasets use device {term_id}: {e}", file=sys.stderr)
        return None
    return used
