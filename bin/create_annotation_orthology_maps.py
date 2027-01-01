#!/usr/bin/env python3

"""
Builds the pairwise orthology maps (HDF5) that gEAR reads to map genes across species (see
lib/gear/orthology.py). There are two sources:

  - The Alliance of Genome Resources, for the species it covers (mouse, human, zebrafish, rat).
  - Ensembl Compara, for every map that includes a species the Alliance doesn't cover
    (chicken, marmoset; GitHub issue #516). This needs --gear_db.

Alliance
--------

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

Only species in ALLIANCE_TAXON_TO_ORGANISM_ID are processed.

Ensembl Compara
---------------

Maps that include an organism in COMPARA_ONLY_ORGANISM_IDS (chicken, marmoset) come from
Ensembl Compara's homology files, one per species and release:

https://ftp.ensembl.org/pub/release-116/tsv/ensembl-compara/homologies/gallus_gallus/Compara.116.protein_default.homologies.tsv.gz

Each pair of species is listed in only one of the two species' files, in either order, so
the files of every species in COMPARA_SPECIES_TO_ORGANISM_ID are read (75-115 MB each).
Only orthologs are kept; paralogs are dropped. The files have no gene symbols, so the
symbols come from gEAR's gene table, and the Compara maps are only built with --gear_db.
Rows whose IDs gEAR's gene table doesn't have are dropped. Genes gEAR has without a symbol
(unnamed Ensembl genes, common in chicken and rat) keep an empty symbol, since projections
map by ID.

Compara IDs belong to the release the file comes from (--compara_release, default 116, the
release gEAR's annotation was refreshed to). Datasets built on older annotations can use
older IDs; giving several releases (e.g. --compara_release 116 104) adds their orthologs too.

When downloading, the Compara files are saved next to the Alliance files. With
--input_directory, the script reads them from that directory if they are there, named
{species}.Compara.{release}.protein_default.homologies.tsv.gz, and skips Compara (with a
warning) if none are.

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
  - algorithms_match_count: how well supported the mapping is; higher is better. For Alliance
    maps, the number of orthology algorithms that agree. For Compara maps, a score from
    compara_support_score(): 4 for a high-confidence one-to-one ortholog, 3 for another
    one-to-one, 2 for a high-confidence one-to-many, and 1 for anything else. It only ranks
    a gene's orthologs within one map, so the two scales don't need to match.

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

# also add Compara orthologs from an older Ensembl release, for datasets built on it
./create_annotation_orthology_maps.py -o ../www/feature_mapping --gear_db --compara_release 116 104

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
import warnings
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

# Ensembl Compara species name -> gEAR organism.id
COMPARA_SPECIES_TO_ORGANISM_ID = {
    "mus_musculus": 1,
    "homo_sapiens": 2,
    "danio_rerio": 3,
    "gallus_gallus": 5,
    "rattus_norvegicus": 6,
    "callithrix_jacchus": 7,
}

# Maps that include one of these organisms come from Compara; the Alliance builds the rest
COMPARA_ONLY_ORGANISM_IDS = {
    5,  # Gallus gallus
    7,  # Callithrix jacchus
}

DEFAULT_COMPARA_RELEASES = [116]
COMPARA_URL = ("https://ftp.ensembl.org/pub/release-{release}/tsv/ensembl-compara/homologies/"
               "{species}/Compara.{release}.protein_default.homologies.tsv.gz")
# Every species' download has the same file name, so the species goes in front of it locally
COMPARA_FILE_NAME = "{species}.Compara.{release}.protein_default.homologies.tsv.gz"
# is_high_confidence is missing from older releases (e.g. 94); such rows count as not high-confidence
COMPARA_COLUMNS = ["gene_stable_id", "species", "homology_type", "homology_gene_stable_id",
                   "homology_species", "is_high_confidence"]
COMPARA_CHUNK_ROWS = 500_000

ORTHOMAP_COLUMNS = ["id1", "gs1", "id2", "gs2", "algorithms_match_count"]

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
                        help="Use gEAR's gene table: prefer the Ensembl IDs gEAR has, and build the Compara maps (chicken, marmoset). Needs gear.ini and a database connection." )
    parser.add_argument('--compara_release', type=int, nargs='+', default=DEFAULT_COMPARA_RELEASES,
                        help='Ensembl release(s) of the Compara homology files (default: {0})'.format(
                            " ".join(str(release) for release in DEFAULT_COMPARA_RELEASES)) )
    args = parser.parse_args()

    if args.input_directory:
        if args.release or args.download_dir:
            parser.error("--release and --download_dir are for downloading; don't combine them with --input_directory")
        build_all_orthomaps(args.input_directory, args, download=False)
        return

    if args.download_dir:
        os.makedirs(args.download_dir, exist_ok=True)
        build_all_orthomaps(args.download_dir, args, download=True)
    else:
        with tempfile.TemporaryDirectory(prefix="orthology_") as download_dir:
            build_all_orthomaps(download_dir, args, download=True)


def build_all_orthomaps(work_dir, args, download):
    """
    Builds the Alliance maps and, with --gear_db, the Compara maps, from the files in
    work_dir. When download is true, the files are downloaded into work_dir first.
    """
    if download:
        download_alliance_files(args.release or latest_alliance_release(), work_dir)

    gear_genes = None
    if args.gear_db:
        organism_ids = sorted(set(ALLIANCE_TAXON_TO_ORGANISM_ID.values()) | set(COMPARA_SPECIES_TO_ORGANISM_ID.values()))
        gear_genes = load_gear_gene_symbols(organism_ids)

    build_orthomaps(work_dir, args.output_directory, gear_genes)

    if gear_genes is None:
        print("Skipping the Compara maps (chicken, marmoset): they need --gear_db for gene symbols", file=sys.stderr)
        return

    if download:
        download_compara_files(args.compara_release, work_dir)
    build_compara_orthomaps(work_dir, args.output_directory, args.compara_release, gear_genes)


def write_orthomap(pair_df, output_directory, organism_id1, organism_id2):
    """Writes one orthomap dataframe to its HDF5 file."""
    h5_file_path = os.path.abspath("{0}/orthomap.{1}.ensembl__{2}.ensembl.hdf5".format(
        output_directory, organism_id1, organism_id2))
    # Compara maps keep unnamed genes with an empty symbol, and PyTables warns about pickling
    # the mixed text/empty column. Measured: same file size and read time as an all-text
    # column, since the fixed format pickles text columns anyway.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", pd.errors.PerformanceWarning)
        pair_df.to_hdf(h5_file_path, key="orthomap", mode="w")


def build_orthomaps(input_directory, output_directory, gear_genes=None):
    """
    Builds and writes every pairwise Alliance orthomap HDF5 file from the two Alliance files
    in input_directory. gear_genes (organism ID -> {Ensembl ID: symbol} from gEAR's gene
    table) is given with --gear_db.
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
    if gear_genes is not None:
        known_ensembl_ids = {taxon_id: set(gear_genes.get(organism_id, {}))
                             for taxon_id, organism_id in ALLIANCE_TAXON_TO_ORGANISM_ID.items()}

    xrefs = load_ensembl_xrefs(xref_file_path, taxon_ids, known_ensembl_ids)
    orthomap_df = load_orthomap_df(orthofile_path)

    for tx1 in taxon_ids:
        for tx2 in taxon_ids:
            if tx1 == tx2:
                continue

            print("\t\tProcessing orthomap between {0} and {1}".format(tx1, tx2), file=sys.stderr)

            pair_df = build_orthomap_df(orthomap_df, xrefs, tx1, tx2)
            write_orthomap(pair_df, output_directory, ALLIANCE_TAXON_TO_ORGANISM_ID[tx1], ALLIANCE_TAXON_TO_ORGANISM_ID[tx2])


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


def download_file(url, file_path):
    """Downloads url to file_path."""
    partial_path = file_path + ".part"
    print("Downloading {0}".format(url), file=sys.stderr)

    # Write to a .part file first, so an interrupted download never looks complete
    request = urllib.request.Request(url, headers={"User-Agent": HTTP_USER_AGENT})
    with urllib.request.urlopen(request, timeout=HTTP_TIMEOUT_SECONDS) as response, open(partial_path, "wb") as out:
        shutil.copyfileobj(response, out)
    os.replace(partial_path, file_path)


def download_alliance_files(release, download_dir):
    """Downloads the two input files of an Alliance release into download_dir."""
    for file_name, url in alliance_file_urls(release).items():
        download_file(url, os.path.join(download_dir, file_name))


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


def load_gear_gene_symbols(organism_ids):
    """
    Returns, for each gEAR organism ID, a dict of every Ensembl gene ID in gEAR's gene table
    (all annotation releases) -> its gene symbol in the newest release that gives one (None
    if no release does). Needs gear.ini and a database connection.
    """
    # Imported here so the script runs without gEAR's lib/ and database unless --gear_db is given
    sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
    import geardb

    genes = {organism_id: dict() for organism_id in organism_ids}

    cnx = geardb.Connection()
    cursor = cnx.get_cursor()
    try:
        for organism_id in organism_ids:
            # Oldest release first, so a newer release's symbol replaces an older one
            cursor.execute("SELECT ensembl_id, gene_symbol FROM gene WHERE organism_id = %s AND ensembl_id IS NOT NULL"
                           " ORDER BY ensembl_release, gene_symbol", (organism_id,))
            symbols = genes[organism_id]
            for ensembl_id, gene_symbol in cursor:
                if gene_symbol:
                    symbols[ensembl_id] = gene_symbol
                else:
                    symbols.setdefault(ensembl_id, None)
            print("gEAR gene table: {0} Ensembl IDs for organism {1}".format(len(symbols), organism_id),
                  file=sys.stderr)
    finally:
        cursor.close()
        cnx.close()

    return genes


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

    return pair_df[ORTHOMAP_COLUMNS]


# ---------------------------------------------------------------- Ensembl Compara (#516)

def compara_file_paths(work_dir, releases):
    """Returns {(species, release): local path} of every Compara homology file the maps need."""
    return {(species, release): os.path.join(work_dir, COMPARA_FILE_NAME.format(species=species, release=release))
            for release in releases for species in COMPARA_SPECIES_TO_ORGANISM_ID}


def download_compara_files(releases, download_dir):
    """Downloads the Compara homology file of every species and release into download_dir."""
    for (species, release), file_path in compara_file_paths(download_dir, releases).items():
        download_file(COMPARA_URL.format(species=species, release=release), file_path)


def compara_support_score(homology_type, high_confidence):
    """
    Scores a Compara ortholog for the algorithms_match_count column (higher is better):
    4 = one-to-one, high-confidence; 3 = one-to-one; 2 = one-to-many, high-confidence; 1 = the rest.
    homology_type and high_confidence are pandas Series.
    """
    one2one = homology_type == "ortholog_one2one"
    one2many = homology_type == "ortholog_one2many"
    score = pd.Series(1, index=homology_type.index)
    score[one2many & high_confidence] = 2
    score[one2one] = 3
    score[one2one & high_confidence] = 4
    return score


def load_compara_orthologs(file_paths):
    """
    Reads Compara homology files and returns every ortholog between two gEAR organisms where
    at least one is in COMPARA_ONLY_ORGANISM_IDS, as a dataframe with columns org1, id1,
    org2, id2, score. Each ortholog is listed in both directions, since a file can list a
    pair in either order. When an ortholog is in several files (e.g. several releases), the
    highest score is kept.
    """
    species_names = set(COMPARA_SPECIES_TO_ORGANISM_ID)
    compara_only = list(COMPARA_ONLY_ORGANISM_IDS)
    frames = []

    for file_path in file_paths:
        print("Loading Compara homology file: {0}".format(file_path), file=sys.stderr)
        reader = pd.read_csv(file_path, sep="\t", dtype=str, chunksize=COMPARA_CHUNK_ROWS,
                             usecols=lambda column: column in COMPARA_COLUMNS)
        for chunk in reader:
            chunk = chunk[chunk["homology_type"].fillna("").str.startswith("ortholog")
                          & chunk["species"].isin(species_names) & chunk["homology_species"].isin(species_names)]
            org1 = chunk["species"].map(COMPARA_SPECIES_TO_ORGANISM_ID)
            org2 = chunk["homology_species"].map(COMPARA_SPECIES_TO_ORGANISM_ID)
            chunk = chunk[org1.isin(compara_only) | org2.isin(compara_only)]

            high_confidence = chunk.get("is_high_confidence", pd.Series("0", index=chunk.index)) == "1"
            frames.append(pd.DataFrame({
                "org1": chunk["species"].map(COMPARA_SPECIES_TO_ORGANISM_ID),
                "id1": chunk["gene_stable_id"],
                "org2": chunk["homology_species"].map(COMPARA_SPECIES_TO_ORGANISM_ID),
                "id2": chunk["homology_gene_stable_id"],
                "score": compara_support_score(chunk["homology_type"], high_confidence),
            }))

    columns = ["org1", "id1", "org2", "id2", "score"]
    if not frames:
        return pd.DataFrame(columns=columns)

    forward = pd.concat(frames, ignore_index=True)
    reverse = forward.rename(columns={"org1": "org2", "id1": "id2", "org2": "org1", "id2": "id1"})
    orthologs = pd.concat([forward, reverse[columns]], ignore_index=True)

    orthologs = orthologs.sort_values("score", ascending=False, kind="stable")
    return orthologs.drop_duplicates(subset=["org1", "id1", "org2", "id2"]).reset_index(drop=True)


def build_compara_orthomap_df(orthologs, gear_genes, organism_id1, organism_id2):
    """
    Builds the orthology map from organism_id1 (query) to organism_id2 (target) out of
    load_compara_orthologs() output, in the format written to the HDF5 files. Gene symbols
    come from gear_genes (organism ID -> {Ensembl ID: symbol}, gEAR's gene table). Rows whose
    IDs aren't there are dropped; a gene there without a symbol keeps an empty symbol. A
    gene's orthologs are listed best first.
    """
    pair_df = orthologs[(orthologs["org1"] == organism_id1) & (orthologs["org2"] == organism_id2)].copy()
    genes1 = gear_genes.get(organism_id1, {})
    genes2 = gear_genes.get(organism_id2, {})

    # Drop rows whose IDs gEAR doesn't have. Genes gEAR has without a symbol (unnamed Ensembl
    # genes) are kept with an empty symbol: projections map by ID, and the symbol lookups in
    # lib/gear/orthology.py skip empty symbols.
    known = pair_df["id1"].isin(list(genes1)) & pair_df["id2"].isin(list(genes2))
    total = len(pair_df)
    pair_df = pair_df[known].copy()

    pair_df["gs1"] = pair_df["id1"].map(genes1)
    pair_df["gs2"] = pair_df["id2"].map(genes2)
    without_symbol = pair_df[["gs1", "gs2"]].isna().any(axis=1).sum()
    print("\t\t{0} of {1} orthologs dropped: an ID isn't in gEAR's gene table; {2} kept without a gene symbol".format(
        total - len(pair_df), total, without_symbol), file=sys.stderr)

    pair_df["algorithms_match_count"] = pair_df["score"].astype(int)
    pair_df = pair_df.sort_values(["id1", "algorithms_match_count", "id2"], ascending=[True, False, True])

    return pair_df[ORTHOMAP_COLUMNS].reset_index(drop=True)


def build_compara_orthomaps(work_dir, output_directory, releases, gear_genes):
    """
    Builds and writes every orthomap that includes an organism in COMPARA_ONLY_ORGANISM_IDS,
    from the Compara files in work_dir. Organisms with no genes in gEAR's gene table are
    skipped.
    """
    paths = compara_file_paths(work_dir, releases)
    missing = [path for path in paths.values() if not os.path.exists(path)]
    if len(missing) == len(paths):
        print("WARNING: no Compara homology files in {0}, so the chicken and marmoset maps were not built".format(work_dir),
              file=sys.stderr)
        return
    if missing:
        sys.exit("ERROR: missing Compara homology files (each species pair is in only one of the two species' files):\n  "
                 + "\n  ".join(missing))

    orthologs = load_compara_orthologs(list(paths.values()))

    organism_ids = sorted(set(COMPARA_SPECIES_TO_ORGANISM_ID.values()))
    for organism_id1 in organism_ids:
        for organism_id2 in organism_ids:
            if organism_id1 == organism_id2 or not {organism_id1, organism_id2} & COMPARA_ONLY_ORGANISM_IDS:
                continue
            if not gear_genes.get(organism_id1) or not gear_genes.get(organism_id2):
                print("\t\tSkipping Compara orthomap between organisms {0} and {1}: no genes in gEAR's gene table".format(
                    organism_id1, organism_id2), file=sys.stderr)
                continue

            print("\t\tProcessing Compara orthomap between organisms {0} and {1}".format(organism_id1, organism_id2),
                  file=sys.stderr)
            pair_df = build_compara_orthomap_df(orthologs, gear_genes, organism_id1, organism_id2)
            write_orthomap(pair_df, output_directory, organism_id1, organism_id2)


if __name__ == '__main__':
    main()
