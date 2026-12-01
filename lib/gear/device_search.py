"""
device_search.py - Device suggestions for the uploader's metadata form (GitHub issue #390).

Users pick the device (instrument) used to generate their data by name rather than by looking up
its OBI term ID. The form loads every suggestion once, and the browser filters them as the user
types. Suggestions are:
  1. devices other gEAR datasets already use (public datasets and the user's own), most used first
  2. every other device in OBI's device branch, by name

The OBI devices come from the EBI Ontology Lookup Service (OLS4) and are saved in a cache file that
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

import requests
from gear import metadata_fields as mf

# Not gear.ontology: it loads pandas and scanpy, which would add seconds to each request
from gear.ontology_terms import lookup_terms

# OBI's devices sit under the COB 'device' term (see metadata_fields.DEVICE_ROOT). OLS wants the
#  term's IRI URL-encoded twice in the path.
OLS_DEVICE_BRANCH = "http://purl.obolibrary.org/obo/COB_0001300"
OLS_DEVICES_URL = ("https://www.ebi.ac.uk/ols4/api/ontologies/obi/terms/"
                   f"{quote(quote(OLS_DEVICE_BRANCH, safe=''), safe='')}/descendants")
OLS_TIMEOUT = 10   # seconds, per page

# OLS returns at most 50 terms per page whatever size is asked for (about 13 pages for OBI's
#  devices), so the pages after the first are fetched in parallel
OLS_PAGE_SIZE = 500
MAX_PARALLEL_PAGES = 6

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


def _fetch_page(page: int) -> dict:
    response = requests.get(OLS_DEVICES_URL, params={"size": OLS_PAGE_SIZE, "page": page}, timeout=OLS_TIMEOUT)
    response.raise_for_status()
    return response.json()


def fetch_obi_devices() -> list[dict] | None:
    """
    Every current device in OBI, sorted by name, as [{"id": "OBI:0002630", "label": "Illumina
    NovaSeq 6000"}, ...], or None if OLS couldn't be reached. Obsolete terms and the device root
    term are left out. A partial list (some pages failed) counts as a failure, so it isn't cached.
    """
    try:
        first = _fetch_page(0)
        total_pages = first.get("page", {}).get("totalPages", 1)
        with ThreadPoolExecutor(max_workers=MAX_PARALLEL_PAGES) as pool:
            pages = [first, *pool.map(_fetch_page, range(1, total_pages))]
    except (requests.RequestException, ValueError) as e:
        print(f"Could not fetch the OBI devices from OLS: {e}", file=sys.stderr)
        return None

    devices = {}
    for page in pages:
        for term in page.get("_embedded", {}).get("terms", []):
            term_id, label = term.get("obo_id"), term.get("label")
            if not term_id or not label or term.get("is_obsolete") or term_id == mf.DEVICE_ROOT:
                continue
            devices.setdefault(term_id, {"id": term_id, "label": label})
    return sorted(devices.values(), key=lambda device: device["label"].lower())


def _read_cache(cache_path: Path) -> tuple[list | None, float | None]:
    """(devices, age in seconds) from the cache file, or (None, None) if there is no usable one."""
    try:
        age = time.time() - cache_path.stat().st_mtime
        return json.loads(cache_path.read_text())["devices"], age
    except (OSError, ValueError, KeyError, TypeError):
        return None, None


def _write_cache(cache_path: Path, devices: list[dict]) -> None:
    """Saves the devices, replacing the file in one step so a reader never sees half of it."""
    try:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        temp_path = cache_path.with_name(f"{cache_path.name}.{os.getpid()}.tmp")
        temp_path.write_text(json.dumps({"source": OLS_DEVICES_URL, "devices": devices}))
        os.replace(temp_path, cache_path)
    except OSError as e:
        # Suggestions still work, but every page load will fetch from OLS until this is fixed
        print(f"Could not save the OBI device cache {cache_path}: {e}", file=sys.stderr)


def obi_devices(cache_path: Path | None = None) -> list[dict]:
    """
    Every current OBI device, from the cache file while it's less than CACHE_MAX_AGE old, otherwise
    fetched from OLS (and cached). If OLS can't be reached, an older cache is used, else [].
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
    Every device suggestion: gEAR's own devices, most used first, then the other OBI devices by
    name, each once. "source" is "gear" or "obi".
    """
    gear_devices = devices_in_use(cursor, owner_id)
    seen = {device["id"] for device in gear_devices}
    return gear_devices + [{**device, "source": "obi"} for device in obi_devices() if device["id"] not in seen]
