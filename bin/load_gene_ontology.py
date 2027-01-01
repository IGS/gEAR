#!/opt/bin/python3

"""

Load the Gene Ontology terms (id, name, namespace, definition) into the gEAR `go` table.

Gene annotation loads (load_ensembl_gbk_annotations.py) link genes to GO IDs in
gene_go_link, but a gene's GO terms are only shown for IDs that are in the `go` table.
Run this after loading a new annotation release so its newer GO terms show up.

The input is GO's go-basic.obo. Either point -i at a copy you already have, or leave -i
out and the script downloads the current file from the OBO Foundry (into --download_dir
if given, otherwise a temporary directory that is deleted afterward).

The load is safe to repeat. Terms already in the table are updated, new terms are added,
and terms that are no longer in the file are left alone, since older annotation releases
can still link to them. Obsolete terms are loaded too, for the same reason.

Usage (from the bin/ directory, so gear.ini and lib/ are found):

./load_gene_ontology.py
./load_gene_ontology.py -i /path/to/go-basic.obo

"""

import argparse
import os
import re
import shutil
import sys
import tempfile
import urllib.request

# Found from this file's own location, so it works however the script is run
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
import geardb

GO_BASIC_URL = "https://purl.obolibrary.org/obo/go/go-basic.obo"
GO_FILE_NAME = "go-basic.obo"
HTTP_TIMEOUT_SECONDS = 300
HTTP_USER_AGENT = "gEAR-annotation-loader"

# Rows sent to the database per executemany call
BATCH_SIZE = 5000

UPSERT_TERM_SQL = """
    INSERT INTO go (go_id, name, namespace, def)
         VALUES (%s, %s, %s, %s)
    ON DUPLICATE KEY UPDATE name = VALUES(name), namespace = VALUES(namespace), def = VALUES(def)
"""


def main():
    parser = argparse.ArgumentParser(description='Load Gene Ontology terms into the gEAR go table')
    parser.add_argument('-i', '--input_file', type=str, help='Path to a go-basic.obo file. If left out, the current file is downloaded.')
    parser.add_argument('--download_dir', type=str, help='Keep the downloaded go-basic.obo in this directory instead of a temporary one')
    args = parser.parse_args()

    if args.input_file and args.download_dir:
        parser.error("--download_dir is only used when downloading; leave it out when giving -i")

    if args.input_file:
        load_obo_file(args.input_file)
    elif args.download_dir:
        os.makedirs(args.download_dir, exist_ok=True)
        load_obo_file(download_go_basic(args.download_dir))
    else:
        with tempfile.TemporaryDirectory(prefix="go_basic_") as download_dir:
            load_obo_file(download_go_basic(download_dir))


def download_go_basic(download_dir):
    """Downloads the current go-basic.obo into download_dir and returns its path."""
    file_path = os.path.join(download_dir, GO_FILE_NAME)
    partial_path = file_path + ".part"
    print("Downloading {0}".format(GO_BASIC_URL), file=sys.stderr)

    # Write to a .part file first, so an interrupted download never looks complete
    request = urllib.request.Request(GO_BASIC_URL, headers={"User-Agent": HTTP_USER_AGENT})
    with urllib.request.urlopen(request, timeout=HTTP_TIMEOUT_SECONDS) as response, open(partial_path, "wb") as out:
        shutil.copyfileobj(response, out)
    os.replace(partial_path, file_path)

    return file_path


def load_obo_file(input_file):
    """Reads the terms in an OBO file and upserts them into the go table."""
    with open(input_file, encoding="utf-8") as fh:
        data_version, terms = parse_obo(fh)

    if not terms:
        sys.exit("ERROR: found no [Term] stanzas in {0}".format(input_file))

    print("GO data-version: {0}".format(data_version or "not given"), file=sys.stderr)

    cnx = geardb.Connection()
    cursor = cnx.get_cursor()
    try:
        rows = [(term['go_id'], term['name'], term['namespace'], term['def']) for term in terms]
        for start in range(0, len(rows), BATCH_SIZE):
            cursor.executemany(UPSERT_TERM_SQL, rows[start:start + BATCH_SIZE])
        cnx.commit()
    finally:
        cursor.close()
        cnx.close()

    print("Loaded {0} GO terms (new terms added, existing terms updated)".format(len(terms)), file=sys.stderr)


def parse_obo(lines):
    """
    Parses OBO text into (data_version, terms).

    data_version comes from the header (for example 'releases/2026-07-26'), or is None.
    terms is a list of dicts with go_id, name, namespace and def, one per [Term] stanza.
    Other stanzas, such as the [Typedef] stanzas at the end of go-basic.obo, are skipped,
    as are terms missing an id, name or namespace (the go table requires all three).
    The def value is kept as written in the file, quotes and references included.
    """
    data_version = None
    terms = []
    current = None          # the [Term] being read, or None outside a [Term] stanza
    in_header = True

    for line in lines:
        line = line.rstrip("\n")

        if line.startswith('['):
            in_header = False
            save_term(current, terms)
            current = {'go_id': None, 'name': None, 'namespace': None, 'def': None} if line.strip() == '[Term]' else None
            continue

        m = re.match(r'^(.+?): (.+)', line)
        if not m:
            continue
        (tag, value) = m.groups()

        if in_header and tag == 'data-version':
            data_version = value
        elif current is not None:
            if tag == 'id':
                current['go_id'] = value
            elif tag in ('name', 'namespace', 'def'):
                current[tag] = value

    # The file can end on a [Term] stanza
    save_term(current, terms)

    return data_version, terms


def save_term(term, terms):
    """Adds a finished [Term] to terms if it has the fields the go table requires."""
    if term is None:
        return

    if term['go_id'] and term['name'] and term['namespace']:
        terms.append(term)
    else:
        print("WARNING: skipping a [Term] missing its id, name or namespace: {0}".format(term), file=sys.stderr)


if __name__ == '__main__':
    main()
