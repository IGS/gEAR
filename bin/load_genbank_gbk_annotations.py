#!/opt/bin/python3

"""

Loads NCBI GenBank annotation (.gbff or .gbk files, gzipped or not) into the gEAR gene,
gene_go_link and gene_dbxref tables for one organism. The organism row must already exist.

This is for genomes Ensembl doesn't annotate. Prefer load_ensembl_gbk_annotations.py
whenever Ensembl has the species: gEAR's dataset mapping and orthology use Ensembl IDs.
Unlike the Ensembl loader, the molecule (chromosome) comes from each record's source
feature rather than the file name.

What goes in the gene table:
- ensembl_id holds the NCBI GeneID (from the gene's "GeneID:" db_xref), or with -a the value
  of another gene qualifier, such as locus_tag for bacterial genomes without GeneIDs.
- ensembl_release holds the NCBI release as a negative number: -r 106 is stored as -106.
  Without -r no release number applies, and -1 ("not applicable") is stored. Negative releases keep these rows
  apart from Ensembl releases, and gear.utils.gene_mapping only maps to releases of 1 or
  more, so GeneIDs are never mistaken for Ensembl IDs.

A release that is already loaded for the organism is refused, since loading it again would
duplicate every gene.

Known gaps compared with the Ensembl loader:
- GenBank gene records don't have versioned identifiers.
- misc_RNA features don't say which kind of RNA they are, so they are skipped.

Usage (from the bin/ directory):

./load_genbank_gbk_annotations.py -i /path/to/gbff_files -id 8 -r 106
./load_genbank_gbk_annotations.py -f /path/to/genome.gbff.gz -id 8 -r 106 -a locus_tag --dry_run

"""

import argparse
import gzip
import os
import re
import sys

from biocode import annotation

# Found from this file's own location, so it works however the script is run
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
import geardb

from Bio import SeqIO

ANNOTATION_FILE_SUFFIXES = ('.gbff', '.gbk', '.gbff.gz', '.gbk.gz')

# Stored release for a load without -r ("not applicable"). -r 1 is refused, since it would be stored the same way.
NO_RELEASE = -1

GENE_INSERT_QRY = """
    INSERT INTO gene (ensembl_id, ensembl_version, ensembl_release, genbank_acc,
                      organism_id, molecule, start, stop, gene_symbol, product,
                      biotype)
         VALUES (%s, %s, %s, %s, %s, %s, %s, %s, %s, %s, %s)
"""

GO_INSERT_QRY = """
    INSERT INTO gene_go_link (gene_id, go_id)
         VALUES (%s, %s)
"""

DBXREF_INSERT_QRY = """
    INSERT INTO gene_dbxref (gene_id, dbxref)
         VALUES (%s, %s)
"""


def main():
    parser = argparse.ArgumentParser( description='GenBank annotation loader for the gEAR')
    input_type = parser.add_mutually_exclusive_group(required=True)
    input_type.add_argument('-i', '--input_dir', type=str, help='Path to a directory of .gbff/.gbk files (gzipped or not)' )
    input_type.add_argument('-f', '--input_file', type=str, help='Path to one .gbff/.gbk file (gzipped or not)' )
    parser.add_argument('-id', '--organism_id', type=int, required=True, help='Database row ID for the organism being updated')
    parser.add_argument('-r', '--release_number', type=int, required=False,
                        help='NCBI annotation release number (2 or more), stored as a negative number. Leave out if the annotation has no release number (stored as -1, not applicable).')
    parser.add_argument('-a', '--accession', type=str, required=False, default="db_xref",
                        help='The gene qualifier holding the ID to load in the "ensembl_id" field (default: the "GeneID:" db_xref)')
    parser.add_argument('-g', '--gene_symbol', type=str, required=False, default="gene",
                        help='The gene_symbol qualifier in the genbank file to use for loading in the "gene_symbol" field')
    parser.add_argument('--dry_run', action='store_true', help='If specified, will not write to the database')
    args = parser.parse_args()

    if args.release_number is None:
        stored_release = NO_RELEASE
    elif args.release_number < 2:
        parser.error("-r must be 2 or more (leave it out if the annotation has no release number)")
    else:
        stored_release = -args.release_number

    if args.input_dir:
        files = sorted(os.path.join(args.input_dir, file) for file in os.listdir(args.input_dir)
                       if file.endswith(ANNOTATION_FILE_SUFFIXES))
        if not files:
            sys.exit("ERROR: no annotation files ({0}) found in {1}".format(", ".join(ANNOTATION_FILE_SUFFIXES), args.input_dir))
    else:
        files = [args.input_file]

    cnx = geardb.Connection()
    cursor = cnx.get_cursor()

    if release_is_loaded(cursor, args.organism_id, stored_release):
        sys.exit("ERROR: release {0} (stored as {1}) is already loaded for organism {2}. Loading it again would "
                 "duplicate every gene.".format(args.release_number or "not applicable", stored_release, args.organism_id))

    for fpath in files:
        load_annotation_file(cnx, cursor, fpath, args.organism_id, stored_release,
                             args.accession, args.gene_symbol, do_db_load=not args.dry_run)

    cursor.close()
    cnx.close()


def release_is_loaded(cursor, organism_id, stored_release):
    """True if the gene table already has rows for this organism and (stored) release."""
    cursor.execute("SELECT 1 FROM gene WHERE organism_id = %s AND ensembl_release = %s LIMIT 1",
                   (organism_id, stored_release))
    return cursor.fetchone() is not None


def open_annotation_file(fpath):
    """Opens a GenBank file as text, unzipping it on the fly if it ends in .gz."""
    if fpath.endswith('.gz'):
        return gzip.open(fpath, 'rt')
    return open(fpath, 'r')


def load_annotation_file(cnx, cursor, fpath, organism_id, stored_release, accession, gene_symbol, do_db_load=True):
    """Loads every gene in one GenBank file into the gene, gene_go_link and gene_dbxref tables."""
    genes_inserted = 0
    gene_id = None
    print("Processing file: {0} ... ".format(fpath), file=sys.stderr, end='')

    with open_annotation_file(fpath) as fh:
        for gb_record in SeqIO.parse(fh, "genbank"):
            source = gb_record.features[0] if gb_record.features else None

            # Records without a chromosome (plasmids, unplaced scaffolds) are loaded with no molecule
            chr_name = None
            if source is not None and source.type == 'source':
                for qualifier in ('chromosome', 'molecule'):
                    if qualifier in source.qualifiers:
                        chr_name = source.qualifiers[qualifier][0]
                        break

            for ann in process_gb_record(gb_record, accession, gene_symbol):
                if 'genbank_acc' not in ann.other_attributes:
                    ann.other_attributes['genbank_acc'] = None

                # make sure the product name isn't too long
                if ann.product_name is not None and len(ann.product_name) > 255:
                    ann.product_name = ann.product_name[:255]

                # make sure the gene symbol isn't too long
                if ann.gene_symbol is not None and len(ann.gene_symbol) > 20:
                    ann.gene_symbol = ann.gene_symbol[:20]

                if 'biotype' not in ann.other_attributes:
                    ann.other_attributes['biotype'] = None

                if do_db_load:
                    cursor.execute(GENE_INSERT_QRY, (ann.other_attributes['ensembl_id'], ann.other_attributes['ensembl_version'],
                                                     stored_release, ann.other_attributes['genbank_acc'],
                                                     organism_id, chr_name, ann.other_attributes['loc']['fmin'],
                                                     ann.other_attributes['loc']['fmax'], ann.gene_symbol, ann.product_name,
                                                     ann.other_attributes['biotype']))
                    gene_id = cursor.lastrowid
                genes_inserted += 1

                # Annotation can repeat the same GO term or xref, so load each only once
                go_ids_inserted = list()
                for go_annot in ann.go_annotations:
                    if go_annot.go_id not in go_ids_inserted:
                        if do_db_load:
                            cursor.execute(GO_INSERT_QRY, (gene_id, "GO:{0}".format(go_annot.go_id)))
                        go_ids_inserted.append(go_annot.go_id)

                dbxrefs_inserted = list()
                for dbxref in ann.dbxrefs:
                    label = "{0}:{1}".format(dbxref.db, dbxref.identifier)
                    if label not in dbxrefs_inserted:
                        if do_db_load:
                            cursor.execute(DBXREF_INSERT_QRY, (gene_id, label))
                        dbxrefs_inserted.append(label)

    if do_db_load:
        cnx.commit()
    print("{0} genes {1}".format(genes_inserted, "added" if do_db_load else "found (dry run, nothing written)"),
          file=sys.stderr)


def get_biotype(feat):
    """
    In Ensembl the misc_RNA feature types the actual subtype is stored as the first /note value.  Example:
     misc_RNA        complement(2623651..2623758)
                     /gene="ENSGALG00000026164.1"
                     /db_xref="RefSeq_ncRNA:NR_105442"
                     /note="miRNA"
                     /note="transcript_id=ENSGALT00000044715.1"

    In GBK flat files tested so far there's no way to discern:

     misc_RNA        complement(join(19342..20740,20823..21179,41658..45048))
                     /gene="LOC107049475"
                     /product="uncharacterized LOC107049475, transcript variant
                     X4"
                     /note="Derived by automated computational analysis using
                     gene prediction method: Gnomon. Supporting evidence
                     includes similarity to: 4 ESTs, 1 long SRA read, and 100%
                     coverage of the annotated genomic feature by RNAseq
                     alignments, including 16 samples with support for all
                     annotated introns"
                     /transcript_id="XR_001461861.2"
                     /db_xref="GeneID:107049475"
    """
    # Can't get these from NCBI right now for msc RNAs
    return None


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
                     /db_xref="Uniprot/SPTREMBL:A0A0R4J069"
                     /db_xref="GO:0003824"

    Duplicates from the same source are expected and allowed in the schema.  So, two references to EMBL is
    OK, but not if both have the same value.  That sort of duplicate is simply skipped.

    Sources skipped because they are handled elsewhere:  GO

    """
    dbxref_sources_to_skip = ['GO']
    dbxrefs = list()

    if 'db_xref' in feat.qualifiers:
        for dbxref in feat.qualifiers['db_xref']:
            # Split at the first colon, so a value that has its own prefix (such as "GO:GO:0006412")
            # keeps its source ("GO") and is skipped like any other GO xref
            m = re.match(r'(.+?):(.+)', dbxref)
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
            m = re.match(r'RefSeq_mRNA_predicted:(.+)', dbxref)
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
                     /db_xref="GO:0005737"
                     /db_xref="GO:0042325"
    """
    go_terms = list()

    if 'db_xref' in feat.qualifiers:
        for dbxref in feat.qualifiers['db_xref']:
            m = re.match(r'GO:(.+)', dbxref)
            if m:
                go_terms.append(annotation.GOAnnotation(go_id=m.group(1)))

    return go_terms


def get_gene_sym(feat, qual="gene"):
    if qual in feat.qualifiers:
        return feat.qualifiers[qual][0].split(' ')[0]

    return None


def get_product(feat):
    # For Genbank records, product is a 'product' attribute on mRNA and CDS features
    product = None

    if 'product' in feat.qualifiers:
        product = feat.qualifiers['product'][0]

    return product


def process_gb_record(record, accession, gene_symbol):
    annotations = list()
    current_annot = None

    for feat in record.features:
        if feat.type == 'source':
            continue

        # Only do the features associated with a gene
        if gene_symbol not in feat.qualifiers:
            continue

        if feat.type == 'gene':
            # append the gene we've been working on and reset.
            if current_annot is not None:
                annotations.append(current_annot)

            current_annot = process_gb_gene(feat, accession, gene_symbol)

        elif current_annot is None:
            # A transcript or CDS before any gene feature has nothing to attach to
            continue

        elif feat.type == 'mRNA':
            current_annot.other_attributes['biotype'] = 'mRNA'
            if not current_annot.product_name:
                current_annot.product_name = get_product(feat)

        elif feat.type == 'misc_RNA':
            # here expect lincRNA, miRNA, snoRNA, etc.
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
            if not current_annot.product_name:
                current_annot.product_name = get_product(feat)

    # Don't forget the last one, rookie
    if current_annot is not None:
        annotations.append(current_annot)

    return annotations


def process_gb_gene(gene, accession="db_xref", gene_symbol="gene"):
    """Generates a FunctionalAnnotation object from a Genbank gene feature

    Args:
        gene (SeqFeature): Genbank gene feature
        accession (str): Qualifier holding the gene's ID; "db_xref" means its "GeneID:" db_xref
        gene_symbol (str): Qualifier holding the gene symbol

    Returns:
        a FunctionalAnnotation object
    """
    annot = annotation.FunctionalAnnotation()
    ensembl_id = None

    if accession == "db_xref" and 'db_xref' in gene.qualifiers:
        for dbxref in gene.qualifiers['db_xref']:
            m = re.match(r"GeneID:(\d+)", dbxref)
            if m:
                ensembl_id = m.group(1)
                break

    # If db_xref is not present, then we attempt to use locus_tags
    elif accession in gene.qualifiers:
        ensembl_id = gene.qualifiers[accession][0]

    annot.other_attributes['ensembl_id'] = ensembl_id

    # Can't find anything like this for NCBI
    annot.other_attributes['ensembl_version'] = None
    annot.gene_symbol = get_gene_sym(gene, gene_symbol)
    annot.other_attributes['loc'] = get_coordinates(gene)

    return annot


if __name__ == '__main__':
    main()
