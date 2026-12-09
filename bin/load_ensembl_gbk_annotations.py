#!/opt/bin/python3

"""

This is a unified, all-purpose annotation loader for the gEAR database.  It can be
used to load new annotation for any organism as long as an entry has already been
created for the organism.  Now also supports versioning so previous annotation
releases from different Ensembl builds are kept rather than updated.

The input is Ensembl's GenBank files (*.dat.gz) for one species and release. Either point
-i at a directory that already has them, or give -s with the Ensembl species name and the
script downloads them from the Ensembl FTP site (into --download_dir if given, otherwise a
temporary directory that is deleted afterward).

A release that is already loaded for the organism is refused, since loading it again would
duplicate every gene.

Usage (from the bin/ directory, so gear.ini and lib/ are found):

./load_ensembl_gbk_annotations.py -s rattus_norvegicus -id 6 -r 116
./load_ensembl_gbk_annotations.py -i /path/to/genbank_files -id 6 -r 116

"""

import argparse
import gzip
import os
import re
import shutil
import sys
import tempfile
import urllib.request

from biocode import annotation
import mysql.connector

# Found from this file's own location, so it works however the script is run
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
import geardb

from Bio import SeqIO

ENSEMBL_GENBANK_URL = "https://ftp.ensembl.org/pub/release-{release}/genbank/{species}/"
HTTP_TIMEOUT_SECONDS = 300
HTTP_USER_AGENT = "gEAR-annotation-loader"

def main():
    parser = argparse.ArgumentParser( description='Annotation loader for the gEAR')
    parser.add_argument('-i', '--input_dir', type=str, help='Path to a directory that already has the GenBank (*.dat.gz) files' )
    parser.add_argument('-s', '--species', type=str,
                        help='Ensembl species name (e.g. rattus_norvegicus) to download the GenBank files for, instead of -i' )
    parser.add_argument('--download_dir', type=str,
                        help='With -s, keep the downloaded files in this directory (default: a temporary directory, deleted afterward)' )
    parser.add_argument('-id', '--organism_id', type=int, required=True, help='Database row ID for the organism being updated')
    parser.add_argument('-r', '--release_number', type=int, required=True, help='The number portion of the Ensembl release ID')
    args = parser.parse_args()

    if bool(args.input_dir) == bool(args.species):
        parser.error("give either -i/--input_dir or -s/--species")
    if args.download_dir and not args.species:
        parser.error("--download_dir is only used with -s/--species")
    # The species name goes into a URL, so only allow what Ensembl uses (e.g. rattus_norvegicus)
    if args.species and not re.fullmatch(r"[a-z0-9_]+", args.species):
        parser.error("species should look like 'rattus_norvegicus'")

    cnx = geardb.Connection()
    cursor = cnx.get_cursor()

    # Checked before downloading, so a mistake doesn't cost a large download
    if release_is_loaded(cursor, args.organism_id, args.release_number):
        sys.exit("ERROR: Ensembl release {0} is already loaded for organism {1}. Loading it again would duplicate "
                 "every gene.".format(args.release_number, args.organism_id))

    if args.input_dir:
        load_annotation_files(cnx, cursor, args.input_dir, args.organism_id, args.release_number)
    elif args.download_dir:
        os.makedirs(args.download_dir, exist_ok=True)
        download_genbank_files(args.species, args.release_number, args.download_dir)
        load_annotation_files(cnx, cursor, args.download_dir, args.organism_id, args.release_number)
    else:
        with tempfile.TemporaryDirectory(prefix="ensembl_genbank_") as download_dir:
            download_genbank_files(args.species, args.release_number, download_dir)
            load_annotation_files(cnx, cursor, download_dir, args.organism_id, args.release_number)

    cursor.close()
    cnx.close()


def release_is_loaded(cursor, organism_id, release_number):
    """True if the gene table already has rows for this organism and Ensembl release."""
    cursor.execute("SELECT 1 FROM gene WHERE organism_id = %s AND ensembl_release = %s LIMIT 1",
                   (organism_id, release_number))
    return cursor.fetchone() is not None


def molecule_from_file_name(file_name):
    """
    Returns the molecule (chromosome) name in an Ensembl GenBank file name, or None if the
    name has none of the expected patterns. Examples:

      Rattus_norvegicus.GRCr8.116.primary_assembly.20.dat.gz   ->  20   (release 116 naming)
      Rattus_norvegicus.Rnor_6.0.94.chromosome.20.dat.gz       ->  20   (older releases)
      Rattus_norvegicus.GRCr8.116.nonchromosomal.dat.gz        ->  nonchromosomal
    """
    if re.search(r"\.nonchromosomal\.dat\.gz$", file_name):
        return "nonchromosomal"

    m = re.search(r"\.(?:primary_assembly|chromosome)\.(\w+)\.dat\.gz$", file_name)
    if m:
        return m.group(1)

    return None


def download_genbank_files(species, release_number, download_dir):
    """Downloads every GenBank (*.dat.gz) file of an Ensembl species and release into download_dir."""
    base_url = ENSEMBL_GENBANK_URL.format(release=release_number, species=species)

    request = urllib.request.Request(base_url, headers={"User-Agent": HTTP_USER_AGENT})
    with urllib.request.urlopen(request, timeout=HTTP_TIMEOUT_SECONDS) as response:
        listing = response.read().decode("utf-8", errors="replace")

    file_names = sorted(set(re.findall(r'href="([^"/]+\.dat\.gz)"', listing)))
    if not file_names:
        sys.exit("ERROR: found no GenBank files at {0}".format(base_url))

    for file_name in file_names:
        file_path = os.path.join(download_dir, file_name)
        partial_path = file_path + ".part"
        print("Downloading {0}".format(base_url + file_name), file=sys.stderr)

        # Write to a .part file first, so an interrupted download never looks complete
        request = urllib.request.Request(base_url + file_name, headers={"User-Agent": HTTP_USER_AGENT})
        with urllib.request.urlopen(request, timeout=HTTP_TIMEOUT_SECONDS) as response, open(partial_path, "wb") as out:
            shutil.copyfileobj(response, out)
        os.replace(partial_path, file_path)


def load_annotation_files(cnx, cursor, input_dir, organism_id, release_number):
    """Loads every GenBank (*.dat.gz) file in input_dir into the gene, gene_go_link and gene_dbxref tables."""
    files = [file for file in os.listdir(input_dir) if file.endswith('.dat.gz')]

    # For use when debugging
    DO_DB_LOAD = True

    if len(files) == 0:
        sys.exit("ERROR: No GenBank (*.dat.gz) files found in {0}".format(input_dir))

    # Check every file name before loading anything, so a bad name can't leave a release half loaded
    unrecognized = [file for file in files if molecule_from_file_name(file) is None]
    if unrecognized:
        sys.exit("ERROR: can't tell the chromosome from these file names: {0}. Expected '.primary_assembly.<name>', "
                 "'.chromosome.<name>' or '.nonchromosomal' before '.dat.gz'".format(", ".join(sorted(unrecognized))))

    gene_insert_qry = """
        INSERT INTO gene (ensembl_id, ensembl_version, ensembl_release, genbank_acc, 
                          organism_id, molecule, start, stop, gene_symbol, product, 
                          biotype) 
             VALUES (%s, %s, %s, %s, %s, %s, %s, %s, %s, %s, %s)
    """

    go_insert_qry = """
        INSERT INTO gene_go_link (gene_id, go_id)
             VALUES (%s, %s)
    """

    dbxref_insert_qry = """
        INSERT INTO gene_dbxref (gene_id, dbxref)
             VALUES (%s, %s)
    """

    for file in sorted(files):
        if file.endswith('.dat.gz'):
            genes_inserted = 0

            fpath = "{0}/{1}".format(input_dir, file)
            print("Processing file: {0} ... ".format(fpath), file=sys.stderr, end='')

            chr_name = molecule_from_file_name(file)

            with gzip.open(fpath, 'rt') as fh:
                for gb_record in SeqIO.parse(fh, "genbank"):
                    annotations = process_gb_record(gb_record)

                    for ann in annotations:
                        if 'genbank_acc' not in ann.other_attributes:
                            ann.other_attributes['genbank_acc'] = None

                        # make sure the product name isn't too long
                        if ann.product_name is not None and len(ann.product_name) > 255:
                            ann.product_name = ann.product_name[:255]

                        # make sure the gene product isn't too long
                        if ann.gene_symbol is not None and len(ann.gene_symbol) > 20:
                            ann.gene_symbol = ann.gene_symbol[:20]

                        if DO_DB_LOAD:
                            cursor.execute(gene_insert_qry, (ann.other_attributes['ensembl_id'], ann.other_attributes['ensembl_version'], 
                                               release_number, ann.other_attributes['genbank_acc'],
                                               organism_id, chr_name, ann.other_attributes['loc']['fmin'],
                                               ann.other_attributes['loc']['fmax'], ann.gene_symbol, ann.product_name,
                                               ann.other_attributes['biotype']))
                            gene_id = cursor.lastrowid
                        genes_inserted += 1

                        # The Ensembl records have many, many verified duplications in the annotation.  Keep this list
                        #  so we only load one of each.
                        go_ids_inserted = list()
                        for go_annot in ann.go_annotations:
                            if go_annot.go_id not in go_ids_inserted:
                                if DO_DB_LOAD:
                                    cursor.execute(go_insert_qry, (gene_id, "GO:{0}".format(go_annot.go_id)))
                                go_ids_inserted.append(go_annot.go_id)

                        dbxrefs_inserted = list()
                        for dbxref in ann.dbxrefs:
                            label = "{0}:{1}".format(dbxref.db, dbxref.identifier)
                            if label not in dbxrefs_inserted:
                                if DO_DB_LOAD:
                                    cursor.execute(dbxref_insert_qry, (gene_id, label))
                                dbxrefs_inserted.append(label)

            print("{0} genes added".format(genes_inserted), file=sys.stderr)
        cnx.commit()

def get_biotype(feat):
    """
    For the misc_RNA feature types the actual subtype is stored as the first /note value.  Example:
     misc_RNA        complement(2623651..2623758)
                     /gene="ENSGALG00000026164.1"
                     /db_xref="RefSeq_ncRNA:NR_105442"
                     /note="miRNA"
                     /note="transcript_id=ENSGALT00000044715.1"
    """
    biotype = None

    if 'note' in feat.qualifiers:
        biotype = feat.qualifiers['note'][0]

    return biotype

    
def get_coordinates(feat):
    fmin = int(feat.location.start)
    fmax = int(feat.location.end)

    if feat.location.strand == 1:
        strand = '+'
    elif feat.location.strand == -1:
        strand = '-'
    else:
        strand = None

    return {'fmin': fmin, 'fmax': fmax, 'strand': strand}

def get_dbxrefs(feat):
    """
    Looks for sections like this to extract DB xrefs.  Here are some unique ones within a single CDS entry:

     CDS             join(91298396..91298448,91300528..91300640, ...
                     /gene="ENSMUSG00000026307.12"
                     /db_xref="CCDS:CCDS15159"
                     /db_xref="RefSeq_peptide:NP_057926"
                     /db_xref="RefSeq_mRNA:NM_016717"
                     /db_xref="RefSeq_mRNA_predicted:XM_006529743"
                     /db_xref="RefSeq_ncRNA_predicted:XR_387181"
                     /db_xref="RefSeq_peptide_predicted:XP_006529806"
                     /db_xref="Uniprot/SPTREMBL:A0A0R4J069"
                     /db_xref="UCSC:uc007caf.1"
                     /db_xref="EMBL:AC102874"
                     /db_xref="GO:0003824"
                     /db_xref="MGI_trans_name:Scly-201"
                     /db_xref="Vega_translation:181101"
                     /db_xref="KEGG_Enzyme:00730+2.8.1.7"
                     /db_xref="Reactome:R-MMU-1430728"
                     /db_xref="UniParc:UPI0000022876"

    Duplicates from the same source are expected and allowed in the schema.  So, two references to EMBL is
    OK, but not if both have the same value.  That sort of duplicate is simply skipped.

    Sources skipped because they are handled elsewhere:  GO

    """
    dbxref_sources_to_skip = ['GO']
    dbxrefs = list()

    if 'db_xref' in feat.qualifiers:
        for dbxref in feat.qualifiers['db_xref']:
            # Split at the first colon: release 116 writes some GO xrefs as "GO:GO:0006412", and the
            #  source must still read "GO" so it's skipped
            m = re.match('(.+?):(.+)', dbxref)
            if m:
                if m.group(1) not in dbxref_sources_to_skip:
                    dbxrefs.append(annotation.Dbxref(db=m.group(1), identifier=m.group(2)))

    return dbxrefs

def get_genbank_acc(feat):
    """
    Looks for sections like this:

         CDS             742516..743481
                     /gene="ENSGALG00000045828.1"
                     /db_xref="RefSeq_mRNA_predicted:XM_425093"

    And extracts out the RefSeq_mRNA_predicted accession
    """
    if 'db_xref' in feat.qualifiers:
        for dbxref in feat.qualifiers['db_xref']:
            m = re.match('RefSeq_mRNA_predicted:(.+)', dbxref)
            if m:
                return m.group(1)

    return None

def get_go_annotations(feat):
    """
    Looks for sections like this to extract GO terms

     CDS             join(3366667..3366969,3463389..3463463)
                     /gene="ENSMUSG00000040653.6"
                     /protein_id="ENSMUSP00000149688.1"
                     /db_xref="EMBL:AC162384"
                     /db_xref="EMBL:CH466562"
                     /db_xref="GO:0005737"
                     /db_xref="GO:0042325"
    """
    go_terms = list()

    if 'db_xref' in feat.qualifiers:
        for dbxref in feat.qualifiers['db_xref']:
            m = re.match('GO:(.+)', dbxref)
            if m:
                go_terms.append(annotation.GOAnnotation(go_id=m.group(1)))

    return go_terms

def get_go_index(curs):
    """
    Creates an index of exiting GO terms in the database, where the key is the 
    GO id (like 'GO:013454') and the value is simply True for all entries, allowing
    for an O(1) hash lookup
    """
    qry = "SELECT go_id FROM go"
    curs.execute(qry)

    idx = dict()
    for row in curs:
        idx[row[0]] = True

    return idx
                

def get_gene_sym(feat):
    if 'locus_tag' in feat.qualifiers:
        for locus_tag in feat.qualifiers['locus_tag']:
            # take off anything after the space, if present
            return locus_tag.split(' ')[0]

    return None

def get_product(feat):
    product = None

    if 'note' in feat.qualifiers:
        product = feat.qualifiers['note'][0]

        # skip the products like this:
        #   /note="transcript_id=ENSGALT00000058308.1"
        if product.startswith('transcript_id='):
            return None

        # process the mouse products, which are like: limb and neural patterns [Source:MGI Symbol;Acc:MGI:1918115]
        # taking off everything starting with [Source:
        m = re.match(r'(.+) \[Source', product)
        if m:
            product = m.group(1)

    return product

def process_gb_record(record):
    mol_id = record.name
    annotations = list()
    current_annot = None

    for feat in record.features:
        if feat.type == 'source': continue
        
        # Only do the features associated with a gene
        if 'gene' not in feat.qualifiers:
            continue

        if feat.type == 'gene':
            # append the gene we've been working on and reset.
            if current_annot is not None:
                annotations.append(current_annot)
            
            current_annot = process_gb_gene(feat)

        elif feat.type == 'mRNA':
            current_annot.other_attributes['biotype'] = 'mRNA'
        
        elif feat.type == 'misc_RNA':
            # here expect lincRNA, miRNA, snoRNA, etc.
            # annotation['biotype'] = get_biotype(feat)
            biotype = get_biotype(feat)
            if biotype is not None:
                current_annot.other_attributes['biotype'] = biotype
            else:
                # Skip biotypes that gEAR is not currently interested in
                continue

        elif feat.type == 'CDS':
            current_annot.other_attributes['genbank_acc'] = get_genbank_acc(feat)
            current_annot.go_annotations = get_go_annotations(feat)
            current_annot.dbxrefs = get_dbxrefs(feat)

    # Don't forget the last one, rookie
    if current_annot is not None:
        annotations.append(current_annot)

    return annotations

def process_gb_gene(gene):
    annot = annotation.FunctionalAnnotation()
    annot.other_attributes['ensembl_version'] = gene.qualifiers['gene'][0]

    m = re.match(r'(.+)\.\d+', annot.other_attributes['ensembl_version'])
    if m:
        annot.other_attributes['ensembl_id'] = m.group(1)
    else:
        annot.other_attributes['ensembl_id'] = annot.other_attributes['ensembl_version']
        annot.other_attributes['ensembl_version'] = "{0}.0".format(annot.other_attributes['ensembl_id'])

    annot.gene_symbol = get_gene_sym(gene)
    annot.product_name = get_product(gene)
    annot.other_attributes['loc'] = get_coordinates(gene)

    return annot
    
            
if __name__ == '__main__':
    main()







