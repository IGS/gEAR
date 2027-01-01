"""
ontology_terms.py - Names of ontology terms, from the ontology_term cache or the EBI Ontology Lookup
Service (OLS4).

Kept apart from gear.ontology, which brings in pandas and scanpy for annotating sample metadata, so
that quick lookups (like the uploader's device suggestions) don't pay for loading them.
"""

import re
import sys

import geardb
import requests

OLS_API_URL = "https://www.ebi.ac.uk/ols4/api"
OLS_TIMEOUT = 10   # seconds

TERM_ID_PATTERN = re.compile(r"([A-Za-z]+)[:_](\d+)")


def normalize_term_id(value) -> str | None:
    """'uberon_0002227 ' -> 'UBERON:0002227'. Returns None if the value isn't a term ID."""
    m = TERM_ID_PATTERN.fullmatch(str(value).strip())
    if not m:
        return None
    return f"{m.group(1).upper()}:{m.group(2)}"


def lookup_terms(term_ids) -> dict:
    """
    Return {term_id: name} for the given term IDs (normalized, e.g. 'CL:0000601'). Names come from
    the ontology_term cache, then OLS. Terms that can't be found map to None.
    """
    term_ids = sorted({t for t in (normalize_term_id(t) for t in term_ids) if t})
    labels = {t: None for t in term_ids}
    if not term_ids:
        return labels

    labels.update(_read_cache(term_ids))

    missing = [t for t in term_ids if labels[t] is None]
    fetched = _fetch_from_ols(missing)
    labels.update(fetched)
    _write_cache(fetched)

    return labels


def _read_cache(term_ids: list[str]) -> dict:
    try:
        cnx = geardb.Connection()
        cursor = cnx.get_cursor()
        placeholders = ", ".join(["%s"] * len(term_ids))
        cursor.execute(f"SELECT term_id, label FROM ontology_term WHERE term_id IN ({placeholders})", tuple(term_ids))
        rows = cursor.fetchall() or []
        cursor.close()
        cnx.close()
    except Exception as e:
        # The cache only saves lookups, so carry on without it
        print(f"Could not read the ontology_term cache: {e}", file=sys.stderr)
        return {}
    return {term_id: label for term_id, label in rows if label}


def _write_cache(labels: dict) -> None:
    found = [(t, t.split(":")[0].lower(), label) for t, label in labels.items() if label]
    if not found:
        return
    try:
        cnx = geardb.Connection()
        cursor = cnx.get_cursor()
        cursor.executemany("""
            INSERT INTO ontology_term (term_id, ontology, label) VALUES (%s, %s, %s)
            ON DUPLICATE KEY UPDATE label = VALUES(label), date_fetched = NOW()
        """, found)
        cnx.commit()
        cursor.close()
        cnx.close()
    except Exception as e:
        print(f"Could not write the ontology_term cache: {e}", file=sys.stderr)


def _fetch_from_ols(term_ids: list[str]) -> dict:
    """Look up term names in OLS4. Stops at the first connection problem rather than waiting on each term."""
    labels = {}
    with requests.Session() as session:
        for term_id in term_ids:
            ontology = term_id.split(":")[0].lower()
            try:
                response = session.get(f"{OLS_API_URL}/ontologies/{ontology}/terms",
                                       params={"obo_id": term_id}, timeout=OLS_TIMEOUT)
            except requests.RequestException as e:
                print(f"OLS lookup failed, skipping remaining terms: {e}", file=sys.stderr)
                break

            # 404 means OLS doesn't know the ontology or term
            if response.status_code != 200:
                continue
            terms = response.json().get("_embedded", {}).get("terms", [])
            if terms and terms[0].get("label"):
                labels[term_id] = terms[0]["label"]
    return labels
