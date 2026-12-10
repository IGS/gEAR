#!/usr/bin/env python3

"""
Transforms the Alliance of Genome Resources orthology and gene cross-reference files into
pairwise orthology maps (HDF5) that gEAR can read quickly (see lib/gear/orthology.py).

Input files (both gzipped TSVs from the Alliance):

  - ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz: the orthology itself. The Alliance combines calls
    from several orthology algorithms (listed per row in the Algorithms column, e.g.
    InParanoid|SonicParanoid|OMA).
  - GENECROSSREFERENCE_COMBINED.tsv.gz: MOD gene ID -> Ensembl gene ID mappings for every
    Alliance species. This replaces the per-species /api/geneMap/ensembl?species=<taxon>
    routes, which the Alliance removed in release 9.0.0.

By default the script downloads both files itself. It asks the Alliance file management
system (FMS) API for the newest release that is already out (or the one given with
--release) and fetches both files of that release, so they always match. They are saved in
a temporary directory that is deleted afterward, or in --download_dir if given.

To use files you already have, pass --input_directory instead. For example:

wget https://fms.alliancegenome.org/download/ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz
wget https://fms.alliancegenome.org/download/GENECROSSREFERENCE_COMBINED.tsv.gz

Each file states its release in a "# Alliance Database Version:" header line; the script
prints it and stops if the two files come from different releases.

Only species in ALLIANCE_TAXON_TO_ORGANISM_ID are processed. Species the Alliance does not
cover (e.g. chicken, marmoset) need another orthology source; see GitHub issue #516. Such a
source only needs to produce the same dataframe as build_orthomap_df() to be written out
the same way.

Output file convention:

orthomap.{qry_organism_id}.ensembl__{tgt_organism_id}.ensembl.hdf5

Example:

orthomap.1.ensembl__2.ensembl.hdf5

The organism_id is from the gEAR MySQL table organism.

Output format, a dataframe stored under the HDF5 key "orthomap" with columns:

  - id1: query Ensembl gene ID
  - gs1: query gene symbol
  - id2: target Ensembl gene ID
  - gs2: target gene symbol
  - algorithms_match_count: number of orthology algorithms supporting this mapping

Choosing among several Ensembl IDs:

Some genes have more than one Ensembl ID in the cross-reference file. For example, many
rat genes are listed with both an ENSRNOG00000... and an ENSRNOG00065... ID. The maps
should use the IDs gEAR's own annotation (the MySQL gene table) uses. With --gear_db the
script reads those IDs from the database and writes a row for every one of a gene's IDs
gEAR knows, since datasets built on different Ensembl releases can use different IDs for
the same gene (#1416). Without --gear_db, or when gEAR knows none of the candidates, the
highest ID is used. Run with --gear_db on a server, or rat genes will often get IDs gEAR
datasets don't use.

Usage (from the bin/ directory, so gear.ini and lib/ are found when using --gear_db):

# download the newest Alliance release and build the maps
./create_annotation_orthology_maps.py -o ../www/feature_mapping --gear_db

# a specific release, keeping the downloaded files
./create_annotation_orthology_maps.py -o ../www/feature_mapping --gear_db --release 9.0.0 --download_dir /path/to/alliance_files

# files already downloaded
./create_annotation_orthology_maps.py -i /path/to/alliance_files -o ../www/feature_mapping --gear_db

"""

import argparse
import gzip
import json
import os
import shutil
import sys
import tempfile
import urllib.request
from datetime import datetime, timezone

import pandas as pd

ORTHOLOGY_FILE_NAME = "ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz"
XREF_FILE_NAME = "GENECROSSREFERENCE_COMBINED.tsv.gz"

# Alliance file management system (FMS) API, and the data types of the two input files in it
ALLIANCE_FMS_API = "https://fms.alliancegenome.org/api"
FMS_DATA_TYPE_TO_FILE_NAME = {
    "ORTHOLOGY-ALLIANCE": ORTHOLOGY_FILE_NAME,
    "GENECROSSREFERENCE": XREF_FILE_NAME,
}
FMS_DATA_SUB_TYPE = "COMBINED"
HTTP_TIMEOUT_SECONDS = 300
HTTP_USER_AGENT = "gEAR-orthology-maps"

# Only the taxon IDs here are included.
# NCBI taxon ID -> gEAR organism.id
ALLIANCE_TAXON_TO_ORGANISM_ID = {
    7955: 3,    # Danio rerio
    9606: 2,    # Homo sapiens
    10090: 1,   # Mus musculus
    10116: 6,   # Rattus norvegicus
}

ENSEMBL_XREF_PREFIX = "ENSEMBL:"
VERSION_HEADER_LABEL = "Alliance Database Version:"


def main():
    parser = argparse.ArgumentParser( description='Create H5 dataframe from AGR orthology files')
    parser.add_argument('-i', '--input_directory', type=str,
                        help='Directory that already has both Alliance input files. Without it, the files are downloaded.' )
    parser.add_argument('-o', '--output_directory', type=str, required=True, help='Path to an output directory base where files will be created' )
    parser.add_argument('--release', type=str,
                        help='Alliance release to download, e.g. 9.0.0 (default: the newest release already out)' )
    parser.add_argument('--download_dir', type=str,
                        help='Keep the downloaded files in this directory (default: a temporary directory, deleted afterward)' )
    parser.add_argument('--gear_db', action='store_true',
                        help="When a gene has several Ensembl IDs, prefer the one in gEAR's gene table (needs gear.ini and a database connection)" )
    args = parser.parse_args()

    if args.input_directory:
        if args.release or args.download_dir:
            parser.error("--release and --download_dir are for downloading; don't combine them with --input_directory")
        build_orthomaps(args.input_directory, args.output_directory, args.gear_db)
        return

    release = args.release or latest_alliance_release()

    if args.download_dir:
        os.makedirs(args.download_dir, exist_ok=True)
        download_alliance_files(release, args.download_dir)
        build_orthomaps(args.download_dir, args.output_directory, args.gear_db)
    else:
        with tempfile.TemporaryDirectory(prefix="alliance_orthology_") as download_dir:
            download_alliance_files(release, download_dir)
            build_orthomaps(download_dir, args.output_directory, args.gear_db)


def build_orthomaps(input_directory, output_directory, use_gear_db=False):
    """
    Builds and writes every pairwise orthomap HDF5 file from the two Alliance files in
    input_directory.
    """
    taxon_ids = list(ALLIANCE_TAXON_TO_ORGANISM_ID)

    orthofile_path = os.path.join(input_directory, ORTHOLOGY_FILE_NAME)
    xref_file_path = os.path.join(input_directory, XREF_FILE_NAME)

    # Both files must come from the same Alliance release, or gene IDs may not line up
    ortho_version = read_alliance_version(orthofile_path)
    xref_version = read_alliance_version(xref_file_path)
    print("Alliance release: orthology {0}, gene cross-references {1}".format(ortho_version, xref_version), file=sys.stderr)
    if ortho_version != xref_version:
        sys.exit("ERROR: {0} and {1} come from different Alliance releases ({2} vs {3}). Download both again.".format(
            ORTHOLOGY_FILE_NAME, XREF_FILE_NAME, ortho_version, xref_version))

    known_ensembl_ids = None
    if use_gear_db:
        organism_ids = load_gear_ensembl_ids(list(ALLIANCE_TAXON_TO_ORGANISM_ID.values()))
        known_ensembl_ids = {taxon_id: organism_ids[organism_id] for taxon_id, organism_id in ALLIANCE_TAXON_TO_ORGANISM_ID.items()}

    xrefs = load_ensembl_xrefs(xref_file_path, taxon_ids, known_ensembl_ids)
    orthomap_df = load_orthomap_df(orthofile_path)

    for tx1 in taxon_ids:
        for tx2 in taxon_ids:
            if tx1 == tx2:
                continue

            print("\t\tProcessing orthomap between {0} and {1}".format(tx1, tx2), file=sys.stderr)

            pair_df = build_orthomap_df(orthomap_df, xrefs, tx1, tx2)

            h5_file_path = os.path.abspath("{0}/orthomap.{1}.ensembl__{2}.ensembl.hdf5".format(
                output_directory, ALLIANCE_TAXON_TO_ORGANISM_ID[tx1], ALLIANCE_TAXON_TO_ORGANISM_ID[tx2]))

            pair_df.to_hdf(h5_file_path, key="orthomap", mode="w")


def fetch_json(url):
    """Returns the parsed JSON response of a GET request to url."""
    request = urllib.request.Request(url, headers={"User-Agent": HTTP_USER_AGENT})
    with urllib.request.urlopen(request, timeout=HTTP_TIMEOUT_SECONDS) as response:
        return json.load(response)


def version_key(version):
    """Sort key for an Alliance release version such as "9.3.0" or "2.1.0.0"."""
    return tuple(int(part) for part in version.split("."))


def latest_alliance_release(now=None):
    """
    Returns the newest Alliance release whose release date has passed. The FMS API also
    lists releases that are scheduled but not out yet, so the newest version number alone
    is not enough.
    """
    now = now or datetime.now(timezone.utc)
    releases = fetch_json("{0}/releaseversion/all".format(ALLIANCE_FMS_API))

    released = [release["releaseVersion"] for release in releases
                if release.get("releaseDate") and datetime.fromisoformat(release["releaseDate"]) <= now]
    if not released:
        sys.exit("ERROR: the Alliance FMS API lists no release that is already out")

    latest = max(released, key=version_key)
    print("Newest Alliance release: {0}".format(latest), file=sys.stderr)
    return latest


def alliance_file_urls(release):
    """
    Returns {file name: download URL} for the two input files of an Alliance release. The
    URLs point at that release's copies, so both files always match.
    """
    response = fetch_json("{0}/snapshot/release/{1}".format(ALLIANCE_FMS_API, release))
    snapshot = response.get("snapShot") if isinstance(response, dict) else None
    if not snapshot:
        sys.exit("ERROR: the Alliance FMS API has no snapshot for release {0}".format(release))

    urls = dict()
    for data_file in snapshot.get("dataFiles", []):
        data_type = data_file["dataType"]["name"]
        if data_type in FMS_DATA_TYPE_TO_FILE_NAME and data_file["dataSubType"]["name"] == FMS_DATA_SUB_TYPE:
            urls[FMS_DATA_TYPE_TO_FILE_NAME[data_type]] = data_file["s3Url"]

    missing = sorted(set(FMS_DATA_TYPE_TO_FILE_NAME.values()) - set(urls))
    if missing:
        sys.exit("ERROR: Alliance release {0} has no {1}".format(release, ", ".join(missing)))

    return urls


def download_alliance_files(release, download_dir):
    """Downloads the two input files of an Alliance release into download_dir."""
    for file_name, url in alliance_file_urls(release).items():
        file_path = os.path.join(download_dir, file_name)
        partial_path = file_path + ".part"
        print("Downloading {0}".format(url), file=sys.stderr)

        # Write to a .part file first, so an interrupted download never looks complete
        request = urllib.request.Request(url, headers={"User-Agent": HTTP_USER_AGENT})
        with urllib.request.urlopen(request, timeout=HTTP_TIMEOUT_SECONDS) as response, open(partial_path, "wb") as out:
            shutil.copyfileobj(response, out)
        os.replace(partial_path, file_path)


def read_alliance_version(fpath):
    """
    Returns the release named in an Alliance download's comment header, e.g. "9.0.0", or
    None if the header has no "# Alliance Database Version:" line.
    """
    with gzip.open(fpath, "rt") as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            if VERSION_HEADER_LABEL in line:
                return line.split(VERSION_HEADER_LABEL, 1)[1].strip()
    return None


def load_gear_ensembl_ids(organism_ids):
    """
    Returns, for each gEAR organism ID, the set of Ensembl gene IDs in gEAR's gene table
    (all annotation releases). Needs gear.ini and a database connection.
    """
    # Imported here so the script runs without gEAR's lib/ and database unless --gear_db is given
    sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
    import geardb

    known_ids = {organism_id: set() for organism_id in organism_ids}

    cnx = geardb.Connection()
    cursor = cnx.get_cursor()
    try:
        for organism_id in organism_ids:
            cursor.execute("SELECT DISTINCT ensembl_id FROM gene WHERE organism_id = %s AND ensembl_id IS NOT NULL",
                           (organism_id,))
            known_ids[organism_id] = {row[0] for row in cursor}
            print("gEAR gene table: {0} Ensembl IDs for organism {1}".format(len(known_ids[organism_id]), organism_id),
                  file=sys.stderr)
    finally:
        cursor.close()
        cnx.close()

    return known_ids


def choose_ensembl_ids(candidate_ids, known_ids=None):
    """
    Picks the Ensembl IDs to use for a gene that has several: every ID found in known_ids
    (gEAR's gene table), highest first, or, when gEAR knows none of them, just the highest
    ID. Newer Ensembl IDs are numerically larger, and string comparison works because the
    IDs of one species are zero-padded to the same length.
    """
    known_ids = known_ids or set()
    candidates = sorted(set(candidate_ids), reverse=True)
    return [ensembl_id for ensembl_id in candidates if ensembl_id in known_ids] or candidates[:1]


def load_ensembl_xrefs(fpath, taxon_ids, known_ensembl_ids=None):
    """
    Reads the Alliance gene cross-reference file and returns, for each taxon ID, a dict of
    MOD gene ID -> list of Ensembl gene IDs. Example rows (columns are tab-separated):

    GeneID      GlobalCrossReferenceID      CrossReferenceCompleteURL   ResourceDescriptorPage      TaxonID
    HGNC:5      ENSEMBL:ENSG00000121410     http://www.ensembl.org/...  generic_cross_reference     NCBITaxon:9606

    Only ENSEMBL: cross-references are kept, with the prefix removed.

    Some genes have more than one Ensembl ID. Human genes can have extra IDs for
    alternate haplotypes, and many rat genes have both an ENSRNOG00000... and an
    ENSRNOG00065... ID. Several MOD genes can also share one Ensembl ID. For a gene with
    more than one, choose_ensembl_ids() keeps the ones in known_ensembl_ids (taxon ID -> set
    of IDs from gEAR's gene table) when given, otherwise the highest.
    """
    print("Loading gene cross-reference file: {0}".format(fpath), file=sys.stderr)

    xref_df = pd.read_csv(fpath, sep="\t", comment="#", header=0, dtype=str,
                          usecols=["GeneID", "GlobalCrossReferenceID", "TaxonID"])
    xref_df = xref_df.dropna()

    xref_df = xref_df[xref_df["GlobalCrossReferenceID"].str.startswith(ENSEMBL_XREF_PREFIX)].copy()
    xref_df["taxon_id"] = xref_df["TaxonID"].str.split(":").str[1]
    xref_df = xref_df[xref_df["taxon_id"].isin([str(tx) for tx in taxon_ids])]
    xref_df["ensembl_id"] = xref_df["GlobalCrossReferenceID"].str.slice(len(ENSEMBL_XREF_PREFIX))

    known_ensembl_ids = known_ensembl_ids or dict()

    xrefs = dict()
    for taxon_id in taxon_ids:
        taxon_df = xref_df[xref_df["taxon_id"] == str(taxon_id)]
        candidates_by_gene = taxon_df.groupby("GeneID")["ensembl_id"].apply(list).to_dict()
        known_ids = known_ensembl_ids.get(taxon_id)

        xrefs[taxon_id] = {gene_id: choose_ensembl_ids(candidates, known_ids)
                           for gene_id, candidates in candidates_by_gene.items()}

        multi_id_genes = [gene_id for gene_id, candidates in candidates_by_gene.items() if len(set(candidates)) > 1]
        message = "Taxon {0}: {1} genes with an Ensembl ID, {2} with more than one".format(
            taxon_id, len(candidates_by_gene), len(multi_id_genes))
        if known_ids is not None:
            unresolved = [gene_id for gene_id in multi_id_genes if xrefs[taxon_id][gene_id][0] not in known_ids]
            several_known = [gene_id for gene_id in multi_id_genes if len(xrefs[taxon_id][gene_id]) > 1]
            message += (" ({0} of those have no ID in gEAR's gene table, so the highest ID was used;"
                        " {1} have several IDs in gEAR, and each gets a row)").format(len(unresolved), len(several_known))
        print(message, file=sys.stderr)

    return xrefs


def load_orthomap_df(fpath):
    """
    The Alliance orthology map can contain multiple matches for any query, even
    against the same target genome. This function returns a dataframe with all of the
    matches, including the gene symbols of both genes.
    """
    print("Loading orthology file: {0}".format(fpath), file=sys.stderr)

    # create the dataframe from the orthology file
    o_df = pd.read_csv(fpath, sep="\t", comment="#", header=0)
    o_df = o_df.dropna()

    # keep only the columns we need, under clearer names
    final_o_df = pd.DataFrame()
    final_o_df["query_taxon_id"] = o_df["Gene1SpeciesTaxonID"].str.split(":").str[1]
    final_o_df["query_gene_id"] = o_df["Gene1ID"]
    final_o_df["query_gene_symbol"] = o_df["Gene1Symbol"]
    final_o_df["target_taxon_id"] = o_df["Gene2SpeciesTaxonID"].str.split(":").str[1]
    final_o_df["target_gene_id"] = o_df["Gene2ID"]
    final_o_df["target_gene_symbol"] = o_df["Gene2Symbol"]
    final_o_df["algorithms_match_count"] = o_df["AlgorithmsMatch"]

    return final_o_df


def build_orthomap_df(orthomap_df, xrefs, tx1, tx2):
    """
    Builds the orthology map from taxon tx1 (query) to taxon tx2 (target), in the
    format written to the HDF5 files: id1, gs1, id2, gs2, algorithms_match_count.

    Some genes in the orthology file have no Ensembl cross-reference (for example
    genes that are only provisional in Ensembl, like atoh1b in zebrafish). Those
    rows are dropped. A gene with several Ensembl IDs gets a row for each.
    """
    pair_df = orthomap_df[(orthomap_df["query_taxon_id"] == str(tx1)) & (orthomap_df["target_taxon_id"] == str(tx2))].copy()

    pair_df["id1"] = pair_df["query_gene_id"].map(xrefs[tx1])
    pair_df["id2"] = pair_df["target_gene_id"].map(xrefs[tx2])
    pair_df["gs1"] = pair_df["query_gene_symbol"]
    pair_df["gs2"] = pair_df["target_gene_symbol"]

    pair_df = pair_df.dropna(subset=["id1", "id2"])
    pair_df = pair_df.explode("id1").explode("id2").reset_index(drop=True)

    return pair_df[["id1", "gs1", "id2", "gs2", "algorithms_match_count"]]


if __name__ == '__main__':
    main()
