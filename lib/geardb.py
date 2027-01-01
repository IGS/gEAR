"""
geardb.py - Object model and database access layer for the gEAR MySQL database.

Defines classes for users, datasets, displays, layouts, gene carts, genes, organisms
and folders, along with module-level helper functions that query or update them.
"""

import csv
import datetime
import io
import json
import os
import re
import sys
import typing
import uuid
from collections import defaultdict
from dataclasses import dataclass, field
from json import JSONEncoder
from typing import overload

gear_lib_path = os.path.dirname(os.path.realpath(__file__))
sys.path.append(gear_lib_path)
import gear.db  # noqa: E402

# https://stackoverflow.com/a/35904211/1368079
this = sys.modules[__name__]

from gear import plot_types  # noqa: E402
from gear.serverconfig import ServerConfig  # noqa: E402

setattr(this, "servercfg", ServerConfig().parse())

# This is where things specific to dynamic analyses will be stored, such as intermediate
#  H5AD files, images, etc.
setattr(this, "analysis_base_dir", "/tmp")

if typing.TYPE_CHECKING:
    from mysql.connector.cursor import MySQLCursor, MySQLCursorDict

# Overrides the json module so JSONEncoder.default() automatically checks for to_json()
#  in any class to be directly serializable.
#  Ref: https://stackoverflow.com/a/38764817/1368079
# TODO: Change to CustomJSONEncoder as suggested by Copilot
def _default(self, obj):
    try:
        return getattr(obj.__class__, "_serialize_json", _default.default)(obj)
    except Exception:
        return str(obj)


_default.default = JSONEncoder().default
JSONEncoder.default = _default  # type: ignore


def _read_site_domain_config():
    """Convert site domain preferences into a dictionary."""
    this_dir = os.path.dirname(os.path.abspath(__file__))
    try:
        with open("{0}/../www/site_domain_prefs.json".format(this_dir)) as json_file:
            return json.loads(json_file.read())
    except FileNotFoundError:
        # Not every deployment (e.g. RabbitMQ consumer containers) mounts the full
        # www/ tree, so this file may not be present. Fall back to empty prefs.
        return {}


def _read_domain_url():
    json_conf = _read_site_domain_config()
    # Can build a longer URL off of this one
    return json_conf.get("domain_url")


def _read_domain_label():
    json_conf = _read_site_domain_config()
    return json_conf.get("domain_label")


def _read_domain_links_out():
    json_conf = _read_site_domain_config()
    return json_conf.get("links_out")


def _read_domain_short_label():
    json_conf = _read_site_domain_config()
    return json_conf.get("domain_short_display_label")


# For those functional differences we have depending on the site domain
#  Current values are gear, nemo.  Value kept in www/site_domain_prefs.json
# TODO: each of these, as currently implemented, causes file I/O and shouldn't.
setattr(this, "domain_url", _read_domain_url())
setattr(this, "domain_label", _read_domain_label())
setattr(this, "domain_short_label", _read_domain_short_label())
setattr(this, "links_out", _read_domain_links_out())


def check_verification_code(long_form, short_form):
    """
    To prevent fake users from creating accounts, we now employ e-mail verification.
    We don't want to store a temp verification code in the database, so we generate
    a full UUID in javascript and then hash it to a short form for user's verification
    e-mail.  This function checks if the long form matches the short form.
    """
    if get_verification_code_short_form(long_form) == short_form:
        return True
    else:
        return False


def get_verification_code_short_form(long_form):
    """
    Get the hashed/short form of the full verification code. If you want to ensure
    anyone who can see the repo in GitHub can't script account creation still, you
    can just modify the string this function returns for your own site.
    """
    return "".join([x[0] for x in long_form.split("-")])


def get_dataset_by_id(d_id=None, include_shape=None) -> "Dataset | None":
    """
    Given a dataset ID string this returns a Dataset object with all attributes
    populated which come directly from the table.  Secondary things, such as tags,
    must be loaded separately.

    Returns None if no dataset of that ID is found.
    """

    conn = Connection()
    cursor = conn.get_cursor()

    qry = """
         SELECT id, owner_id, title, organism_id, pubmed_id, geo_id, is_public, is_downloadable, ldesc, date_added,
                dtype, schematic_image, share_id, marked_for_removal, load_status,
                has_h5ad, log_transformation
           FROM dataset
          WHERE id = %s
    """
    cursor.execute(qry, (d_id,))
    dataset = None

    row = cursor.fetchone()
    if row:
        (
            d_id,
            owner_id,
            title,
            organism_id,
            pubmed_id,
            geo_id,
            is_public,
            is_downloadable,
            ldesc,
            date_added,
            dtype,
            schematic_image,
            share_id,
            marked_for_removal,
            load_status,
            has_h5ad,
            log_transformation,
        ) = row
        dataset = Dataset(
            id=d_id,
            owner_id=owner_id,
            title=title,
            organism_id=organism_id,
            pubmed_id=pubmed_id,
            geo_id=geo_id,
            is_public=is_public,
            is_downloadable=is_downloadable,
            ldesc=ldesc,
            date_added=date_added,
            dtype=dtype,
            schematic_image=schematic_image,
            share_id=share_id,
            marked_for_removal=marked_for_removal,
            load_status=load_status,
            has_h5ad=has_h5ad,
            log_transformation=log_transformation,
        )

    if include_shape == "1" and dataset:
        dataset.get_shape()

    cursor.close()
    conn.close()
    return dataset


def get_dataset_by_share_id(share_id=None, include_shape=None) -> "Dataset | None":
    """
    Given a dataset share ID string this returns a Dataset object with all attributes
    populated which come directly from the table.  Secondary things, such as tags,
    must be loaded separately.

    Returns None if no dataset of that shareID is found.
    """

    conn = Connection()
    cursor = conn.get_cursor()

    qry = """
         SELECT id, owner_id, title, organism_id, pubmed_id, geo_id, is_public, is_downloadable, ldesc, date_added,
                dtype, schematic_image, share_id, marked_for_removal, load_status,
                has_h5ad, log_transformation
           FROM dataset
          WHERE share_id = %s
    """
    cursor.execute(qry, (share_id,))
    dataset = None

    row = cursor.fetchone()
    if row:
        (
            d_id,
            owner_id,
            title,
            organism_id,
            pubmed_id,
            geo_id,
            is_public,
            is_downloadable,
            ldesc,
            date_added,
            dtype,
            schematic_image,
            share_id,
            marked_for_removal,
            load_status,
            has_h5ad,
            log_transformation,
        ) = row
        dataset = Dataset(
            id=d_id,
            owner_id=owner_id,
            title=title,
            organism_id=organism_id,
            pubmed_id=pubmed_id,
            geo_id=geo_id,
            is_public=is_public,
            is_downloadable=is_downloadable,
            ldesc=ldesc,
            date_added=date_added,
            dtype=dtype,
            schematic_image=schematic_image,
            share_id=share_id,
            marked_for_removal=marked_for_removal,
            load_status=load_status,
            has_h5ad=has_h5ad,
            log_transformation=log_transformation,
        )

    if include_shape == "1" and dataset:
        dataset.get_shape()

    cursor.close()
    conn.close()
    return dataset


def get_dataset_by_title(title=None, include_shape=None) -> "Dataset | None":
    """
    Given a dataset title string this returns a Dataset object with all attributes
    populated which come directly from the table.  Secondary things, such as tags,
    must be loaded separately.

    Returns None if no dataset of that title is found.

    Throws an exception if more than one dataset with that same title is found
    """

    conn = Connection()
    cursor = conn.get_cursor()

    qry = """
         SELECT id, owner_id, title, organism_id, pubmed_id, geo_id, is_public, is_downloadable, ldesc, date_added,
                dtype, schematic_image, share_id, marked_for_removal, load_status,
                has_h5ad
           FROM dataset
          WHERE title = %s
            AND marked_for_removal = 0
    """
    cursor.execute(qry, (title,))
    dataset = None

    found = 0

    rows = cursor.fetchall()
    if not rows or len(rows) == 0:
        cursor.close()
        conn.close()
        return None

    for (
        d_id,
        owner_id,
        title,
        organism_id,
        pubmed_id,
        geo_id,
        is_public,
        is_downloadable,
        ldesc,
        date_added,
        dtype,
        schematic_image,
        share_id,
        marked_for_removal,
        load_status,
        has_h5ad,
    ) in rows:
        dataset = Dataset(
            id=d_id,
            owner_id=owner_id,
            title=title,
            organism_id=organism_id,
            pubmed_id=pubmed_id,
            geo_id=geo_id,
            is_public=is_public,
            is_downloadable=is_downloadable,
            ldesc=ldesc,
            date_added=date_added,
            dtype=dtype,
            schematic_image=schematic_image,
            share_id=share_id,
            marked_for_removal=marked_for_removal,
            load_status=load_status,
            has_h5ad=has_h5ad,
        )
        found += 1

    cursor.close()
    conn.close()

    if found == 1:
        if include_shape == "1" and dataset:
            dataset.get_shape()

        return dataset
    raise Exception(
        "Error: More than one dataset found with the same title: {0}".format(title)
    )

def get_dtype_by_share_id(share_id=None):
    """
    Given a dataset share ID string this returns the datatype string for that dataset.
    """

    if not share_id:
        return None

    conn = Connection()
    cursor = conn.get_cursor()

    qry = """
         SELECT dtype
           FROM dataset
          WHERE share_id = %s
    """

    cursor.execute(qry, (share_id,))

    dtype = None
    row = cursor.fetchone()
    if row:
        (
            dtype,
        ) = row

    cursor.close()
    conn.close()

    return dtype

def get_metadata_by_share_id(share_id=None):
    """
    Given a dataset share ID string this returns the dataset's metadata as CSV text
    (field,value rows), for downloading alongside the data.

    Returns None if no dataset of that shareID is found.
    """

    conn = Connection()
    cursor = conn.get_cursor(use_dict=True)

    qry = """
         SELECT id, title, organism_id, pubmed_id, geo_id, ldesc, dtype, share_id, platform_id, instrument_model,
                library_selection, library_source, library_strategy, contact_email, contact_institute, contact_name,
                annotation_source, annotation_release, repository_accession, device, assay, library_cons_method,
                rna_extraction_method, microarray_hybridization_protocol, normalization_method, log_transformation,
                primary_analysis_completed, file_format, pi_name
           FROM dataset
          WHERE share_id = %s
    """

    cursor.execute(qry, (share_id,))
    row = cursor.fetchone()
    if not row:
        cursor.close()
        conn.close()
        return None

    terms = get_dataset_ontology_terms(row["id"], cursor=cursor)
    ontology_labels = get_ontology_term_labels([row["device"], row["assay"]] + [t for ts in terms.values() for t in ts],
                                               cursor=cursor)
    cursor.close()
    conn.close()

    def with_label(term_id):
        if not term_id:
            return None
        label = ontology_labels.get(term_id)
        return f"{term_id} ({label})" if label else term_id

    primary_analysis = {1: "Yes", 0: "No"}.get(row["primary_analysis_completed"])

    metadata = {
        "title": row["title"],
        "organism": get_organism_label(row["organism_id"]),
        "pubmed_id": row["pubmed_id"],
        "geo_id": row["geo_id"],
        "repository_accession": row["repository_accession"],
        "description": row["ldesc"],
        "datatype": row["dtype"],
        "permalink": f"{this.domain_url}/p?s={row['share_id']}",
        "contact_email": row["contact_email"],
        "contact_institute": row["contact_institute"],
        "contact_name": row["contact_name"],
        "pi_name": row["pi_name"],
        "annotation_source": row["annotation_source"],
        "annotation_release": row["annotation_release"],
        "assay": with_label(row["assay"]),
        "device": with_label(row["device"]),
        "library_cons_method": row["library_cons_method"],
        "rna_extraction_method": row["rna_extraction_method"],
        "microarray_hybridization_protocol": row["microarray_hybridization_protocol"],
        "normalization_method": row["normalization_method"],
        "log_transformation": row["log_transformation"],
        "primary_analysis_completed": primary_analysis,
        "file_format": row["file_format"],
        "tissue_type": "; ".join(with_label(t) for t in terms.get("tissue_type", [])) or None,
        "cell_type": "; ".join(with_label(t) for t in terms.get("cell_type", [])) or None,
        # Fields of the v1 metadata template, kept for older datasets
        "platform_id": row["platform_id"],
        "instrument_model": row["instrument_model"],
        "library_selection": row["library_selection"],
        "library_source": row["library_source"],
        "library_strategy": row["library_strategy"],
    }

    output = io.StringIO()
    writer = csv.writer(output)

    for key, value in metadata.items():
        writer.writerow([key, "N/A" if value is None else value])

    return output.getvalue()


def get_dataset_ontology_terms(dataset_id, cursor=None) -> dict:
    """
    Return a dataset's ontology terms from dataset_ontology_term, like
    {'tissue_type': ['UBERON:0002227'], 'cell_type': ['CL:0000601', ...]}.
    """
    conn = None
    if cursor is None:
        conn = Connection()
        cursor = conn.get_cursor(use_dict=True)

    cursor.execute("SELECT field, term_id FROM dataset_ontology_term WHERE dataset_id = %s ORDER BY field, term_id",
                   (dataset_id,))
    terms = defaultdict(list)
    for row in cursor.fetchall():
        field_name, term_id = (row["field"], row["term_id"]) if isinstance(row, dict) else row
        terms[field_name].append(term_id)

    if conn:
        cursor.close()
        conn.close()
    return dict(terms)


def get_ontology_term_labels(term_ids, cursor=None) -> dict:
    """Return {term_id: label} for the given term IDs that are in the ontology_term cache."""
    term_ids = sorted({t for t in term_ids if t})
    if not term_ids:
        return {}

    conn = None
    if cursor is None:
        conn = Connection()
        cursor = conn.get_cursor(use_dict=True)

    placeholders = ", ".join(["%s"] * len(term_ids))
    cursor.execute(f"SELECT term_id, label FROM ontology_term WHERE term_id IN ({placeholders})", tuple(term_ids))
    labels = {}
    for row in cursor.fetchall():
        term_id, label = (row["term_id"], row["label"]) if isinstance(row, dict) else row
        labels[term_id] = label

    if conn:
        cursor.close()
        conn.close()
    return labels

def get_dataset_collection(ids=None):
    """
    Placeholder for retrieving a dataset collection; not yet implemented.
    """
    # TODO: implement
    return 1


def get_dataset_count():
    """
    Return the number of datasets not marked for removal, or None if the query returns no row.
    """
    conn = Connection()
    cursor = conn.get_cursor()

    qry = "SELECT count(id) FROM dataset WHERE marked_for_removal = 0"
    cursor.execute(qry)

    count = None
    row = cursor.fetchone()
    if row:
        count = row[0]

    cursor.close()
    conn.close()
    return count


def get_dataset_id_from_share_id(share_id):
    """
    Given a share_id passed this returns a numeric dataset.id if a corresponding one
    is found. Otherwise, None is returned
    """
    conn = Connection()
    cursor = conn.get_cursor()
    dataset_id = None

    qry = "SELECT id FROM dataset WHERE share_id = %s"
    cursor.execute(qry, (share_id,))

    row = cursor.fetchone()
    if row:
        dataset_id = row[0]

    cursor.close()
    conn.close()

    return dataset_id


def get_gene_by_id(gene_id):
    """
    Given a gene_id passed this returns a Gene object with all attributes populated. Returns
    None if no gene is found with that ID.
    """
    conn = Connection()
    cursor = conn.get_cursor()

    qry = """
          SELECT g.id, g.ensembl_id, g.genbank_acc, g.organism_id, gs.label, g.product, g.biotype
            FROM gene g
                 JOIN gene_symbol gs ON gs.gene_id=g.id
           WHERE gs.is_primary = 1
             AND g.id = %s
    """
    cursor.execute(qry, (gene_id,))
    gene = None

    row = cursor.fetchone()
    if row:
        (id, ensembl_id, genbank_acc, organism_id, gene_symbol, product, biotype) = row
        gene = Gene(
            id=id,
            ensembl_id=ensembl_id,
            genbank_acc=genbank_acc,
            organism_id=organism_id,
            gene_symbol=gene_symbol,
            product=product,
            biotype=biotype,
        )

    cursor.close()
    conn.close()
    return gene


def get_gene_cart_by_id(gc_id):
    """
    Given a gene_cart_id passed this returns a GeneCart object with all attributes populated. Returns
    None if no cart is found with that ID.
    """
    conn = Connection()
    cursor = conn.get_cursor()

    qry = """
          SELECT id, user_id, organism_id, gctype, label, ldesc, share_id, is_public, date_added
            FROM gene_cart
           WHERE id = %s
    """
    cursor.execute(qry, (gc_id,))
    gc = None

    row = cursor.fetchone()
    if row:
        (
            id,
            user_id,
            organism_id,
            gctype,
            label,
            ldesc,
            share_id,
            is_public,
            date_added,
        ) = row
        gc = GeneCart(
            id=id,
            user_id=user_id,
            organism_id=organism_id,
            gctype=gctype,
            label=label,
            ldesc=ldesc,
            share_id=share_id,
            is_public=is_public,
            date_added=date_added,
        )

    cursor.close()
    conn.close()
    return gc


def get_gene_cart_by_share_id(share_id):
    """
    Given a gene_cart_id passed this returns a GeneCart object with all attributes populated. Returns
    None if no cart is found with that ID.
    """
    conn = Connection()
    cursor = conn.get_cursor()

    qry = """
          SELECT id, user_id, organism_id, gctype, label, ldesc, share_id, is_public, date_added
            FROM gene_cart
           WHERE share_id = %s
    """
    cursor.execute(qry, (share_id,))
    gc = None

    row = cursor.fetchone()
    if row:
        (
            id,
            user_id,
            organism_id,
            gctype,
            label,
            ldesc,
            share_id,
            is_public,
            date_added,
        ) = row
        gc = GeneCart(
            id=id,
            user_id=user_id,
            organism_id=organism_id,
            gctype=gctype,
            label=label,
            ldesc=ldesc,
            share_id=share_id,
            is_public=is_public,
            date_added=date_added,
        )

    cursor.close()
    conn.close()
    return gc


def get_layout_by_id(layout_id):
    """
    Given a passed layout_id returns a Layout object with all attributes
    populated.  Returns None if no layout is found with that ID.
    """
    conn = Connection()
    cursor = conn.get_cursor()
    layout = None

    qry = """
          SELECT id, user_id, label, is_current, is_domain, share_id, is_public
          FROM layout
          WHERE id = %s
    """
    cursor.execute(qry, (layout_id,))

    row = cursor.fetchone()
    if row:
        (id, user_id, label, is_current, is_domain, share_id, is_public) = row
        layout = Layout(
            id=id,
            user_id=user_id,
            is_domain=is_domain,
            label=label,
            is_current=is_current,
            share_id=share_id,
            is_public=is_public,
        )

    cursor.close()
    conn.close()
    return layout


def get_layout_by_share_id(layout_share_id):
    """
    Given a passed layout_share_id returns a Layout object with all attributes
    populated.  Returns None if no layout is found with that ID.
    """
    conn = Connection()
    cursor = conn.get_cursor()
    layout = None

    qry = """
          SELECT id, user_id, label, is_current, is_domain, share_id, is_public
          FROM layout
          WHERE share_id = %s
    """
    cursor.execute(qry, (layout_share_id,))

    row = cursor.fetchone()
    if row:
        (id, user_id, label, is_current, is_domain, share_id, is_public) = row
        layout = Layout(
            id=id,
            user_id=user_id,
            is_domain=is_domain,
            label=label,
            is_current=is_current,
            share_id=share_id,
            is_public=is_public,
        )

    cursor.close()
    conn.close()
    return layout

def get_organism_id_by_taxon_id(taxon_id) -> int | None:
    """
    Given a taxon_id passed this returns a numeric organism.id if a corresponding one
    is found. Otherwise, None is returned
    """
    conn = Connection()
    cursor = conn.get_cursor()
    organism_id = None

    qry = "SELECT id FROM organism WHERE taxon_id = %s"
    cursor.execute(qry, (taxon_id,))

    row = cursor.fetchone()
    if row:
        organism_id = row[0]

    cursor.close()
    conn.close()

    return organism_id

def get_user_count():
    """
    Return the total number of users, or None if the query returns no row.
    """
    conn = Connection()
    cursor = conn.get_cursor()

    qry = "SELECT count(id) FROM guser"
    cursor.execute(qry)

    row = cursor.fetchone()
    count = None

    if row:
        count = row[0]

    cursor.close()
    conn.close()
    return count


def get_user_by_id(user_id: int | None) -> "User | None":
    """
    Given a user_id string this returns a User object with
    all attributes populated.  Returns None if no user with
    that ID is found.
    """
    conn = Connection()
    cursor = conn.get_cursor()

    if user_id is None:
        cursor.close()
        conn.close()
        return None

    qry = """
          SELECT g.id, g.user_name, g.email, g.institution, g.pass, g.updates_wanted,
                 g.is_admin, g.default_org_id, g.is_curator, g.help_id, g.colorblind_mode,
                 l.share_id
            FROM guser g
                 LEFT JOIN layout l ON g.layout_id=l.id
           WHERE g.id = %s
    """
    cursor.execute(qry, (user_id,))

    user = None
    row = cursor.fetchone()
    if row:
        (
            id,
            user_name,
            email,
            institution,
            password,
            updates_wanted,
            is_admin,
            default_org_id,
            is_curator,
            help_id,
            colorblind_mode,
            layout_share_id,
        ) = row
        user = User(
            id=id,
            user_name=user_name,
            email=email,
            institution=institution,
            password=password,
            updates_wanted=updates_wanted,
            is_admin=is_admin,
            default_org_id=default_org_id,
            is_curator=is_curator,
            help_id=help_id,
            colorblind_mode=colorblind_mode,
            layout_share_id=layout_share_id,
        )

    cursor.close()
    conn.close()
    return user


def get_user_from_session_id(session_id: str | None) -> "User | None":
    """
    Retrieve a User object based on the provided session ID.

    Args:
        session_id (str | None): The session ID associated with the user session.

    Returns:
        User | None: A User object if a matching session is found; otherwise, None.

    Queries the database to find a user associated with the given session ID by joining
    the `guser`, `user_session`, and `layout` tables. Returns a User object populated
    with user details if a valid session is found, or None if not.

    """

    conn = Connection()
    cursor = conn.get_cursor()

    if not session_id:
        cursor.close()
        conn.close()
        return None

    qry = """
          SELECT g.id, g.user_name, g.email, g.institution, g.pass, g.updates_wanted,
                 g.is_admin, g.default_org_id, g.is_curator, g.help_id, g.colorblind_mode,
                 l.share_id
            FROM guser g
                 JOIN user_session us ON g.id=us.user_id
                 LEFT JOIN layout l ON g.layout_id=l.id
           WHERE us.session_id = %s
    """
    cursor.execute(qry, (session_id,))

    user = None

    row = cursor.fetchone()
    if row is None:
        cursor.close()
        conn.close()
        return None

    (
        id,
        user_name,
        email,
        institution,
        password,
        updates_wanted,
        is_admin,
        default_org_id,
        is_curator,
        help_id,
        colorblind_mode,
        layout_share_id,
    ) = row

    user = User(
        id=id,
        user_name=user_name,
        email=email,
        institution=institution,
        password=password,
        updates_wanted=updates_wanted,
        is_admin=is_admin,
        default_org_id=default_org_id,
        is_curator=is_curator,
        help_id=help_id,
        colorblind_mode=colorblind_mode,
        layout_share_id=layout_share_id,
    )

    cursor.close()
    conn.close()
    return user


def get_display_by_id(display_id):
    """Given user id, return all datasets representations from dataset display table."""
    conn = Connection()
    cursor = conn.get_cursor()
    qry = "SELECT * from dataset_display where id = %s"
    cursor.execute(qry, (display_id,))

    row = cursor.fetchone()
    if row is None:
        cursor.close()
        conn.close()
        return {}

    (id, dataset_id, user_id, label, plot_type, plotly_config) = row
    cursor.close()
    conn.close()
    return dict(
        id=id,
        dataset_id=dataset_id,
        user_id=user_id,
        label=label,
        plot_type=plot_type,
        plotly_config=json.loads(plotly_config),
    )


def get_default_display(user_id, dataset_id, is_multigene=0):
    """Return user's display preference for given dataset."""
    conn = Connection()
    cursor = conn.get_cursor()
    qry = """
        SELECT display_id FROM dataset_preference
        where user_id = %s and dataset_id = %s and is_multigene = %s
    """
    cursor.execute(qry, (user_id, dataset_id, is_multigene))
    row = cursor.fetchone()
    default_display_id = None

    if row:
        (default_display_id,) = row
    cursor.close()
    conn.close()
    return default_display_id


# Embedding plots (tSNE/UMAP/PCA) need room to be readable, so auto-arranged
# layouts give them the full row. They are marked "full_width" in the plot-type registry (www/plot_types.json).
AUTO_LAYOUT_EMBEDDING_WIDTH = 12

# Minimum share of a display's uses a width needs to be preferred over the most common one
AUTO_LAYOUT_WIDTH_THRESHOLD = 0.25


def get_auto_layout_width(display_id):
    """
    Choose the grid width (out of 12) for a display placed in an automatically arranged layout.

    Rules, in order:
      1. Full-width plot types (the embedding plots; "full_width" in www/plot_types.json) get 12.
      2. Otherwise, look at every width this display has been given in saved dataset collections
         and use the widest one accounting for at least AUTO_LAYOUT_WIDTH_THRESHOLD of those uses.
         This lets a width people deliberately chose for a wide plot win over many narrow
         placements in multi-dataset collections, while keeping displays that are almost always
         narrow narrow.
      3. If the display is in no collection, return None so the caller uses its own default.

    Returns:
        dict: {width: int | None, rule: str, width_counts: {width: count}}
    """
    conn = Connection()
    cursor = conn.get_cursor()

    cursor.execute("SELECT plot_type FROM dataset_display WHERE id = %s", (display_id,))
    row = cursor.fetchone()
    plot_type = row[0] if row else None

    cursor.execute("""
        SELECT grid_width, COUNT(*)
          FROM layout_displays
         WHERE display_id = %s
      GROUP BY grid_width
      ORDER BY grid_width DESC
    """, (display_id,))
    width_counts = {width: count for width, count in cursor.fetchall()}
    cursor.close()
    conn.close()

    if plot_types.is_full_width(plot_type):
        return dict(width=AUTO_LAYOUT_EMBEDDING_WIDTH, rule=f"full-width plot type '{plot_type}'", width_counts=width_counts)

    if not width_counts:
        return dict(width=None, rule="display is in no saved collection", width_counts=width_counts)

    total = sum(width_counts.values())
    for width, count in width_counts.items():   # widest first
        if count / total >= AUTO_LAYOUT_WIDTH_THRESHOLD:
            return dict(
                width=width,
                rule=f"widest width used by >= {int(AUTO_LAYOUT_WIDTH_THRESHOLD * 100)}% of uses ({count}/{total})",
                width_counts=width_counts,
            )

    # Unreachable in practice (the most common width is always >= 1/len), but keep a safe fallback
    return dict(width=max(width_counts, key=width_counts.get), rule="most common width", width_counts=width_counts)


def get_displays_by_user_id(user_id, dataset_id):
    """Given user id, return all datasets representations from dataset display table."""
    conn = Connection()
    cursor = conn.get_cursor()
    qry = "SELECT * from dataset_display where user_id = %s and dataset_id = %s"
    cursor.execute(qry, (user_id, dataset_id))

    rows = cursor.fetchall()
    if not rows:
        cursor.close()
        conn.close()
        return []

    displays = [
        dict(
            id=id,
            dataset_id=dataset_id,
            user_id=user_id,
            label=label,
            plot_type=plot_type,
            plotly_config=json.loads(plotly_config),
        )
        for (id, dataset_id, user_id, label, plot_type, plotly_config) in rows
    ]
    cursor.close()
    conn.close()
    return displays


def get_user_id_from_session_id(session_id):
    """Return the user id for the given session."""
    conn = Connection()
    cursor = conn.get_cursor()
    qry = "SELECT user_id FROM user_session WHERE session_id = %s"
    cursor.execute(qry, (session_id,))
    user_id = None

    row = cursor.fetchone()
    if row:
        (user_id,) = row
    cursor.close()
    conn.close()
    return user_id


def get_organism_label(organism_id: int | None) -> str:
    """Return the label for the given organism ID."""
    if organism_id is None:
        return "N/A"

    conn = Connection()
    cursor = conn.get_cursor()

    try:
        cursor.execute("SELECT label FROM organism WHERE id = %s", (organism_id,))
        row = cursor.fetchone()
        return row[0] if row and row[0] is not None else "N/A"
    except Exception as e:
        print(e, file=sys.stderr)
        return "N/A"
    finally:
        cursor.close()
        conn.close()


def get_gene_by_gene_symbol(gene_symbol, dataset_id) -> "Gene | None":
    """
    Look up a gene by symbol within the organism of the given dataset.

    Genes are ordered by Ensembl release, so the most recent annotation is used.

    Args:
        gene_symbol (str): Gene symbol to search for.
        dataset_id (str): Dataset whose organism restricts the search.

    Returns:
        Gene | None: The matching gene, or None if not found.

    Raises:
        ValueError: If no organism is found for the dataset.
    """
    qry_org_id = "SELECT organism_id from dataset where id = %s"

    conn = Connection()
    cursor = conn.get_cursor()
    cursor.execute(qry_org_id, (dataset_id,))

    row = cursor.fetchone()
    if row is None:
        cursor.close()
        conn.close()
        raise ValueError("No organism found for dataset ID {0}".format(dataset_id))

    (org_id,) = row

    qry_gene_location = """
            SELECT id, ensembl_id, ensembl_version, ensembl_release, genbank_acc, organism_id, molecule, start, stop, gene_symbol, product, biotype
            FROM gene
            WHERE gene_symbol = %s and organism_id = %s order by ensembl_release DESC
        """

    cursor.execute(
        qry_gene_location,
        (
            gene_symbol,
            org_id,
        ),
    )

    row = cursor.fetchone()
    gene = None

    if row:
        (
            id,
            ensembl_id,
            ensembl_version,
            ensembl_release,
            genbank_acc,
            organism_id,
            molecule,
            start,
            stop,
            gene_symbol,
            product,
            biotype,
        ) = row

        gene = Gene(
            id=id,
            ensembl_id=ensembl_id,
            ensembl_version=ensembl_version,
            ensembl_release=ensembl_release,
            genbank_acc=genbank_acc,
            organism_id=organism_id,
            molecule=molecule,
            start=start,
            stop=stop,
            gene_symbol=gene_symbol,
            product=product,
            biotype=biotype,
        )

    cursor.close()
    conn.close()

    return gene

def add_spatial_panel_curation(dataset_id: str, user: "User", config: dict) -> None:
    """
    Adds a spatial_panel display curation for the specified dataset and user.
    """

    if not user or not user.id:
        raise ValueError("Valid user with an ID must be provided to add a default spatial curation.")

    # add file to both dataset and dataset_epiviz
    cnx = Connection()
    cursor = cnx.get_cursor()

    #  insert into dataset_display
    dataset_display_sql = """
        INSERT INTO dataset_display (dataset_id, user_id, label, plot_type, plotly_config)
        VALUES (%s, %s, %s, %s, %s)
    """

    # Insert dataset_spatial info to database
    cursor.execute(dataset_display_sql, (dataset_id, user.id, "Spatial curation", "spatial_panel", json.dumps(config)))
    cnx.commit()

    #  set preference
    dataset_preference_sql = """
        INSERT INTO dataset_preference (user_id, dataset_id, display_id)
        VALUES (%s, %s, %s)
    """

    # Insert dataset_epiviz info to database
    cursor.execute(dataset_preference_sql, (user.id, dataset_id, cursor.lastrowid,))
    cnx.commit()

    # close connection
    cursor.close()
    cnx.close()

def add_gosling_display_curation(dataset_id: str, user: "User", config: dict) -> int:
    """
    Adds a gosling display curation for the specified dataset and user, and makes it
    that user's single-gene default display for the dataset.

    Returns:
        int: The ID of the new dataset_display row.
    """

    if not user or not user.id:
        raise ValueError("Valid user with an ID must be provided to add a gosling display curation.")

    cnx = Connection()
    cursor = cnx.get_cursor()

    try:
        dataset_display_sql = """
            INSERT INTO dataset_display (dataset_id, user_id, label, plot_type, plotly_config)
            VALUES (%s, %s, %s, %s, %s)
        """
        cursor.execute(dataset_display_sql, (dataset_id, user.id, "Gosling curation", "gosling", json.dumps(config),))
        display_id = cursor.lastrowid

        # The user may already have a single-gene default for this dataset (e.g. finalize was re-run)
        dataset_preference_sql = """
            INSERT INTO dataset_preference (user_id, dataset_id, display_id, is_multigene)
            VALUES (%s, %s, %s, 0)
            ON DUPLICATE KEY UPDATE display_id = VALUES(display_id)
        """
        cursor.execute(dataset_preference_sql, (user.id, dataset_id, display_id,))

        # One commit, so a display is never left without its preference row
        cnx.commit()
    finally:
        cursor.close()
        cnx.close()

    return display_id

class Connection:
    """
    Wrapper around a MySQL connection to the gEAR database.

    The connection is opened on instantiation and closed when the object is deleted.
    """
    def __init__(self):
        self.mysql_cnx = gear.db.MySQLDB().connect()

    def commit(self):
        """
        Commit the current transaction.
        """
        self.mysql_cnx.commit()

    def rollback(self):
        """
        Roll back the current transaction.
        """
        self.mysql_cnx.rollback()

    def close(self):
        """
        Close the MySQL connection if it is still open.
        """
        if self.mysql_cnx.is_connected():
            self.mysql_cnx.close()

    @overload
    def get_cursor(self, use_dict: bool = False) -> "MySQLCursor": ...

    @overload
    def get_cursor(self, use_dict: bool = True) -> "MySQLCursorDict": ...

    def get_cursor(self, use_dict=False):
        """
        Return a new cursor on the connection.

        Args:
            use_dict (bool): If True, return a dictionary cursor whose rows are dicts.

        Returns:
            MySQLCursor | MySQLCursorDict: The new cursor.
        """
        if use_dict:
            return self.mysql_cnx.cursor(dictionary=True)   # type: ignore[call-arg]
        else:
            return self.mysql_cnx.cursor()

    def __del__(self):
        if hasattr(self, "mysql_cnx"):
            self.close()


class Organism:
    """
    An organism supported by gEAR, such as mouse or human.
    """
    def __init__(
        self, id=None, label=None, genus=None, species=None, strain=None, taxon_id=None
    ):
        self.id = id
        self.label = label
        self.genus = genus
        self.species = species
        self.strain = strain
        self.taxon_id = taxon_id

    def __repr__(self):
        return json.dumps(self.__dict__)


@dataclass
class OrganismCollection:
    """
    A collection of Organism objects.
    """
    organisms: list["Organism"] = field(default_factory=list)

    def __repr__(self):
        return json.dumps(self.__dict__)

    def _serialize_json(self):
        # Called when json modules attempts to serialize
        return self.__dict__

    def get_all(self):
        """
        Gets the full collection of organisms within the database, often used to generate
        select boxes on the interface.

        Populates the self.organisms list and returns the actual list of organisms
        """
        conn = Connection()
        cursor = conn.get_cursor()

        qry = """
              SELECT id, label, genus, species, strain, taxon_id
                FROM organism
            ORDER BY label
        """
        cursor.execute(qry)

        rows = cursor.fetchall()
        if not rows:
            # No organisms found, return empty list
            cursor.close()
            conn.close()
            return self.organisms

        for row in rows:
            org = Organism(
                id=row[0],
                label=row[1],
                genus=row[2],
                species=row[3],
                strain=row[4],
                taxon_id=row[5],
            )
            self.organisms.append(org)

        cursor.close()
        conn.close()

        return self.organisms


class Layout:
    """
    A dataset layout (profile): a named, shareable arrangement of dataset displays.
    """
    def __init__(
        self,
        id=None,
        user_id=None,
        is_domain=None,
        label=None,
        is_current=None,
        share_id=None,
        members=[],
        folder_id=None,
        folder_parent_id=None,
        folder_label=None,
        is_public=None,
    ):
        self.id = id
        self.user_id = user_id
        self.label = label
        self.is_current = is_current
        self.is_domain = is_domain
        self.is_public = is_public
        self.share_id = share_id

        # The are derived, populated by LayoutCollection methods
        self.folder_id = folder_id
        self.folder_parent_id = folder_parent_id
        self.folder_label = folder_label

        self.dataset_count = 0

        self.singlegene_members = list()
        self.multigene_members = list()

        # This should be a list of LayoutDisplays objects
        self.members = list()
        if members:
            self.members = members

        # handle defaults
        # TODO: If is_current = 1 we really need to reset all the other layouts by this user
        if not is_current:
            self.is_current = 0

        if not is_domain:
            self.is_domain = 0

        if not share_id:
            self.share_id = str(uuid.uuid4()).split("-")[0]

    def __repr__(self):
        return json.dumps(self.__dict__)

    def add_member(self, member):
        """
        Adds a LayoutDisplay to the database as part of this Layout
        """
        conn = Connection()
        cursor = conn.get_cursor()

        if member is None:
            raise Exception(
                "ERROR: Attempted to add a None member to Layout {0}".format(self.id)
            )

        qry = """
             INSERT INTO layout_displays (layout_id, display_id, grid_position, start_col, grid_width, start_row, grid_height)
                VALUES (%s, %s, %s, %s, %s, %s, %s)
        """
        cursor.execute(
            qry,
            (
                self.id,
                member.display_id,
                member.grid_position,
                member.start_col,
                member.grid_width,
                member.start_row,
                member.grid_height,
            ),
        )
        member.id = cursor.lastrowid
        if not self.members:
            self.members = list()

        self.members.append(member)

        cursor.close()
        conn.commit()
        conn.close()

    def dataset_ids(self):
        """
        Returns a list of the unique dataset IDs belonging to this layout
        """
        ids = set()

        if not self.members:
            return list(ids)

        for ds in self.members:
            ds.get_dataset_id()
            ids.add(ds.dataset_id)
        return list(ids)

    def display_ids(self):
        """
        Returns a list of the unique display IDs belonging to this layout
        """
        ids = set()

        if not self.members:
            return list(ids)

        for ds in self.members:
            if ds.display_id not in ids:
                ids.add(ds.display_id)

        return list(ids)

    def get_members(self, scope="all"):
        """
        Gets all members from the database and populates the 'members' attribute as a
        list of LayoutDisplay objects

        scope: "all" -> get all members, "single" -> get single-gene displays, "multi" -> get multi-gene displays

        """
        conn = Connection()
        cursor = conn.get_cursor()

        self.members = list()

        if scope not in ["all", "single", "multi"]:
            raise Exception(
                "ERROR: Invalid scope '{0}' passed to Layout.get_members()".format(
                    scope
                )
            )

        qry = """
            SELECT lm.id, lm.display_id, lm.grid_position, lm.start_col, lm.grid_width, lm.start_row, lm.grid_height
              FROM layout_displays lm
                   JOIN dataset_display d ON lm.display_id=d.id
                   JOIN dataset ds ON d.dataset_id=ds.id
             WHERE lm.layout_id = %s
                   AND ds.marked_for_removal = 0
        """

        cursor.execute(qry, (self.id,))

        rows = cursor.fetchall()
        if not rows:
            # No members found, return empty list
            cursor.close()
            conn.close()
            return self.members

        for row in rows:
            lm = LayoutDisplay(
                id=row[0],
                display_id=row[1],
                grid_position=row[2],
                start_col=row[3],
                grid_width=row[4],
                start_row=row[5],
                grid_height=row[6],
            )

            lm.get_dataset_id()
            lm.get_is_multigene()

            if lm.is_multigene:
                self.multigene_members.append(lm)
            else:
                self.singlegene_members.append(lm)

            if scope == "single" and lm.is_multigene:
                continue
            if scope == "multi" and not lm.is_multigene:
                continue

            self.members.append(lm)
        cursor.close()
        conn.close()

    def get_singlegene_members(self):
        """
        Populate self.members with only the single-gene displays of this layout.
        """
        return self.get_members(scope="single")

    def get_multigene_members(self):
        """
        Populate self.members with only the multi-gene displays of this layout.
        """
        return self.get_members(scope="multi")

    def load(self):
        """
        If you only have the ID of layout and create an object from it, this method loads
        all the rest of the attributes, including layout members.
        """
        self.members = list()

        conn = Connection()
        cursor = conn.get_cursor()

        qry = """
              SELECT user_id, label, is_current, is_domain, share_id
                FROM layout
               WHERE id = %s
        """
        cursor.execute(qry, (self.id,))

        row = cursor.fetchone()
        if not row:
            raise Exception("ERROR: No layout found with ID {0}".format(self.id))

        (self.user_id, self.label, self.is_current, self.is_domain, self.share_id) = row

        self.get_members()

        cursor.close()
        conn.close()

    def remove(self):
        """
        Deletes the current layout from the database, along with its layout members.
        """
        self.remove_all_members()

        conn = Connection()
        cursor = conn.get_cursor()

        # First remove this as any user's default so it doesn't cause issues
        qry = "UPDATE guser SET layout_id = NULL WHERE layout_id = %s"
        cursor.execute(qry, (self.id,))

        qry = """
              DELETE FROM layout
              WHERE id = %s
        """
        cursor.execute(qry, (self.id,))

        cursor.close()
        conn.commit()
        conn.close()

    def remove_all_members(self):
        """
        Deletes all members for this layout from the database in one query
        """
        conn = Connection()
        cursor = conn.get_cursor()

        qry = """
              DELETE FROM layout_displays
              WHERE layout_id = %s
        """
        cursor.execute(qry, (self.id,))

        cursor.close()
        conn.commit()
        conn.close()

        self.members = []

    def remove_member_by_display_id(self, display_id):
        """Deletes a member for a given display ID from the database."""

        conn = Connection()
        cursor = conn.get_cursor()

        # limit removal to 1 member. TIe-breaker is highest grid_position
        qry = """
              DELETE FROM layout_displays
              WHERE display_id = %s
                AND layout_id = %s
                ORDER BY grid_position DESC LIMIT 1
        """
        cursor.execute(qry, (display_id, self.id))

        # ? Would be nice to delete empty rows, but then we have to figure out
        #  if this was a single or multigene display, then adjust the start_row for that type

        cursor.close()
        conn.commit()
        conn.close()

        # Reload after commit; get_members() uses its own connection and would otherwise still see the deleted row.
        # It fills self.members itself (and returns None when there are members).
        self.get_members()

    def remove_members_by_dataset_id(self, dataset_id):
        """Deletes all members where the display ID belongs to a given dataset ID from the database."""

        conn = Connection()
        cursor = conn.get_cursor()

        qry = """
              DELETE FROM layout_displays
              WHERE display_id IN (SELECT
                                    id
                                    FROM dataset_display
                                    WHERE dataset_id = %s)
                AND layout_id = %s
        """

        cursor.execute(qry, (dataset_id, self.id))

        # ? Would be nice to dynamically adjust the start_row afterwards to remove gaps

        cursor.close()
        conn.commit()
        conn.close()

        # Reload after commit; get_members() uses its own connection and would otherwise still see the deleted rows.
        # It fills self.members itself (and returns None when there are members).
        self.get_members()

    def save(self):
        """
        Will perform a save or an update depending on whether the ID attribute is
        defined.  If ID is already present, it's assumed to be an existing row which
        needs to be updated.
        """
        conn = Connection()
        cursor = conn.get_cursor()

        if self.id is None:
            layout_insert_qry = """
            INSERT INTO layout (user_id, label, is_current, is_domain, share_id)
            VALUES (%s, %s, %s, %s, %s)
            """
            cursor.execute(
                layout_insert_qry,
                (
                    self.user_id,
                    self.label,
                    self.is_current,
                    self.is_domain,
                    self.share_id,
                ),
            )
            self.id = cursor.lastrowid
        else:
            # ID already populated

            # Update layout properties
            sql = """
                  UPDATE layout
                     SET user_id = %s,
                         label = %s,
                         is_current = %s,
                         is_domain = %s,
                         share_id = %s
                   WHERE id = %s
            """
            cursor.execute(
                sql,
                (
                    self.user_id,
                    self.label,
                    self.is_current,
                    self.is_domain,
                    self.share_id,
                    self.id,
                ),
            )

            # TODO: delete existing members, add current ones

        cursor.close()
        conn.commit()
        conn.close()

    def save_change(self, attribute=None, value=None):
        """
        Update a layout attribute, both in the object and the relational database
        """
        if self.id is None:
            raise Exception("Error: no layout id. Cannot save change.")
        if attribute is None:
            raise Exception("Error: no attribute given. Cannot save change.")

        ## quick sanitization of attribute
        attribute = re.sub("[^a-zA-Z0-9_]", "_", attribute)
        setattr(self, attribute, value)

        conn = Connection()
        cursor = conn.get_cursor()

        save_sql = """
            UPDATE layout
            SET {0} = %s
            WHERE id = %s
        """.format(attribute)
        cursor.execute(save_sql, (str(value), self.id))

        conn.commit()
        cursor.close()
        conn.close()

    # TODO: Need a function to take a DatasetCollection and populate
    #  information on it within a layout


@dataclass
class LayoutCollection:
    """
    A collection of Layout objects, with folder indexes used to place layouts in folders.

    Keeps a shared database connection open while its methods run.
    """
    # keep an index of folder IDs and their parent-most root IDs (tree walk needed here)
    root_folder_idx: dict = field(default_factory=dict, repr=False)

    # a simple index of folders and their parent IDs (this is a simple db query)
    folder_idx: dict = field(default_factory=dict, repr=False)

    layouts: list["Layout"] = field(default_factory=list)

    # should dataset-populating methods called (adds overhead if you only need layout names)
    include_datasets: bool = True

    # Many of this class's methods query the database, and a CGI may build several collections, so
    #  they share one connection per process. It is opened on first use rather than when the module
    #  is imported, so importing geardb doesn't connect, and reopened if the server has dropped it.
    _shared_cnx: typing.ClassVar[Connection | None] = None

    @property
    def _cnx(self) -> Connection:
        cls = type(self)
        if cls._shared_cnx is None or not cls._shared_cnx.mysql_cnx.is_connected():
            cls._shared_cnx = Connection()
        return cls._shared_cnx

    def __post_init__(self):
        if len(self.folder_idx) == 0:
            self._populate_folder_index()
            self._populate_root_folder_index()

    def __repr__(self):
        return json.dumps(self.__dict__)

    def _serialize_json(self):
        # Called when json modules attempts to serialize
        return self.__dict__

    def _get_root_folder_id(self, folder_id):
        """
        Recursive function to drive to the parent-most folder ID of
        any folder in the tree.
        Assumes self.folder_idx and self.root_folder_idx have been populated
        """

        # if the entry in folder_idx has a value, it's not a root node, so recurse.
        if self.folder_idx[folder_id]:
            return self._get_root_folder_id(self.folder_idx[folder_id])
        else:
            # else this is a root node
            return folder_id

    def _populate_folder_index(self):
        """
        Populates the self.folder_idx attribute with a dictionary where the index is
        folder ID and value is that folder's parent ID.
        """
        self.folder_idx = dict()

        qry = "SELECT id, parent_id FROM folder"
        cursor = self._cnx.get_cursor()
        cursor.execute(qry)

        rows = cursor.fetchall()
        if rows is None:
            # No folders in the database, return empty index
            cursor.close()
            return

        for row in rows:
            self.folder_idx[row[0]] = row[1]

        cursor.close()

    def _populate_root_folder_index(self):
        """
        Populates the self.root_folder_idx attribute with a dictionary where the index is
        folder ID and value is root folder ID the ones in gear.ini[folders]
        """
        if len(self.folder_idx):
            return

        qry = "SELECT id, parent_id FROM folder"
        cursor = self._cnx.get_cursor()
        cursor.execute(qry)

        rows = cursor.fetchall()
        if rows is None:
            # No folders in the database, return empty index
            cursor.close()
            return

        for row in rows:
            # if the parent_id is empty, we don't need to store it because it's a top-level node
            if row[1]:
                self.root_folder_idx[row[0]] = self._get_root_folder_id(row[1])

        cursor.close()

    def get_by_share_id(self, share_id=None):
        """
        Gets the layout from the passed share_id, if any.
        TODO: f.parent_id, f.label can be removed from all these get_by* methods
        """
        if not share_id:
            return self.layouts

        cursor = self._cnx.get_cursor()

        qry = """
              SELECT l.id, l.label, l.is_current, l.user_id, l.share_id, l.is_domain, l.is_public
                FROM layout l
               WHERE l.share_id = %s
        """
        cursor.execute(qry, (share_id,))

        rows = cursor.fetchall()
        if not rows:
            # No layouts for this share_id, return empty list
            cursor.close()
            return self.layouts

        for row in rows:
            layout = Layout(
                id=row[0],
                label=row[1],
                is_current=row[2],
                user_id=row[3],
                share_id=row[4],
                is_domain=row[5],
                is_public=row[6],
            )

            if self.include_datasets:
                layout.get_members()
                layout.dataset_count = len(
                    layout.members or []
                )  # Excludes datasets marked for removal

            self.layouts.append(layout)

        cursor.close()
        return self.layouts

    def get_by_share_ids(self, share_ids=None):
        """
        Gets the layouts with the passed share IDs, in the order the IDs were given. Share IDs
        with no layout (e.g. a deleted one) are skipped.
        """
        if not share_ids:
            return self.layouts

        cursor = self._cnx.get_cursor()

        placeholders = ", ".join(["%s"] * len(share_ids))
        qry = f"""
              SELECT l.id, l.label, l.is_current, l.user_id, l.share_id, l.is_domain, l.is_public
                FROM layout l
               WHERE l.share_id IN ({placeholders})
        """
        cursor.execute(qry, tuple(share_ids))

        layouts_by_share_id = {}
        for row in cursor.fetchall():
            layouts_by_share_id[row[4]] = Layout(
                id=row[0],
                label=row[1],
                is_current=row[2],
                user_id=row[3],
                share_id=row[4],
                is_domain=row[5],
                is_public=row[6],
            )
        cursor.close()

        for share_id in share_ids:
            layout = layouts_by_share_id.get(share_id)
            if layout is None:
                continue

            if self.include_datasets:
                layout.get_members()
                layout.dataset_count = len(
                    layout.members or []
                )  # Excludes datasets marked for removal

            self.layouts.append(layout)

        return self.layouts

    def get_by_user(self, user=None):
        """
        Gets all the layouts owned by a user
        """
        if not isinstance(user, User):
            raise Exception(
                "LayoutCollection.get_by_user() requires an instance of User to be passed."
            )

        cursor = self._cnx.get_cursor()

        qry = """
              SELECT l.id, l.label, l.is_current, l.user_id, l.share_id, l.is_domain, l.is_public
                FROM layout l
               WHERE l.user_id = %s
        """
        cursor.execute(qry, (user.id,))

        rows = cursor.fetchall()
        if not rows:
            # No layouts for this user, return empty list
            cursor.close()
            return self.layouts

        for row in rows:
            layout = Layout(
                id=row[0],
                label=row[1],
                is_current=row[2],
                user_id=row[3],
                share_id=row[4],
                is_domain=row[5],
                is_public=row[6],
            )

            if self.include_datasets:
                layout.get_members()
                layout.dataset_count = len(
                    layout.members or []
                )  # Excludes datasets marked for removal
                print(layout.members, file=sys.stderr)

            self.layouts.append(layout)

        cursor.close()
        return self.layouts

    def get_by_users_groups(self, user=None, append=True):
        """
        Queries the DB to get all the groups of which the passed user is a member, then
        gets all layouts in those groups.
        If the append argument is set to False, the class' layouts attribute will be
        cleared before these are aded.
        """
        if not isinstance(user, User):
            raise Exception(
                "LayoutCollection.get_by_users_groups() requires an instance of User to be passed."
            )

        if not append:
            self.layouts = list()

        cursor = self._cnx.get_cursor()

        qry = """
              SELECT l.id, l.label, l.is_current, l.user_id, l.share_id, l.is_domain, l.is_public
                FROM ggroup g
                     JOIN user_group_membership ugm ON ugm.group_id=g.id
                     JOIN guser u ON u.id=ugm.user_id
                     JOIN layout_group_membership lgm ON lgm.group_id=g.id
                     JOIN layout l ON lgm.layout_id=l.id
               WHERE u.id = %s
        """
        cursor.execute(qry, (user.id,))

        rows = cursor.fetchall()
        if not rows:
            # No layouts in groups, return empty list
            cursor.close()
            return self.layouts

        for row in rows:
            layout = Layout(
                id=row[0],
                label=row[1],
                is_current=row[2],
                user_id=row[3],
                share_id=row[4],
                is_domain=row[5],
                is_public=row[6],
            )

            if self.include_datasets:
                layout.get_members()
                layout.dataset_count = len(
                    layout.members or []
                )  # Excludes datasets marked for removal

            self.layouts.append(layout)

        cursor.close()
        return self.layouts

    def get_domains(self):
        """
        Queries the DB to get all the site domain layouts.
        """
        cursor = self._cnx.get_cursor()

        qry = """
              SELECT l.id, l.label, l.is_current, l.user_id, l.share_id, l.is_domain, l.is_public
                FROM layout l
               WHERE l.is_domain = 1
        """

        cursor.execute(qry)

        rows = cursor.fetchall()
        if not rows:
            # No domain layouts, return empty list
            cursor.close()
            return self.layouts

        for row in rows:
            layout = Layout(
                id=row[0],
                label=row[1],
                is_current=row[2],
                user_id=row[3],
                share_id=row[4],
                is_domain=row[5],
                is_public=row[6],
            )

            if self.include_datasets:
                layout.get_members()
                layout.dataset_count = len(
                    layout.members or []
                )  # Excludes datasets marked for removal

            self.layouts.append(layout)

        cursor.close()
        return self.layouts

    def get_public(self):
        """
        Queries the DB to get all the public layouts.
        """
        cursor = self._cnx.get_cursor()

        qry = """
              SELECT l.id, l.label, l.is_current, l.user_id, l.share_id, l.is_domain, l.is_public
                FROM layout l
               WHERE l.is_public = 1
        """

        cursor.execute(qry)

        rows = cursor.fetchall()
        if not rows:
            # No public layouts, return empty list
            cursor.close()
            return self.layouts

        for row in rows:
            layout = Layout(
                id=row[0],
                label=row[1],
                is_current=row[2],
                user_id=row[3],
                share_id=row[4],
                is_domain=row[5],
                is_public=row[6],
            )

            if self.include_datasets:
                layout.get_members()
                layout.dataset_count = len(
                    layout.members or []
                )  # Excludes datasets marked for removal

            self.layouts.append(layout)

        cursor.close()
        return self.layouts


@dataclass
class Folder:
    """
    A folder used to organize layouts, gene carts and other items.
    """
    id: int | None = None
    parent_id: int | None = None
    label: str | None = None

    def __repr__(self):
        return json.dumps(self.__dict__)

    def _serialize_json(self):
        return self.__dict__


@dataclass
class FolderCollection:
    """
    A collection of Folder objects.
    """
    folders: list["Folder"] = field(default_factory=list)

    def __repr__(self):
        return json.dumps(self.__dict__)

    def _serialize_json(self):
        # Called when json modules attempts to serialize
        return self.__dict__

    def get_by_folder_ids(self, ids=None):
        """
        Populates the self.folders attribute with a dictionary where the index is
        folder ID and value is that folder's parent ID.
        """
        conn = Connection()
        cursor = conn.get_cursor(use_dict=True)
        self.folders = list()

        if not ids or len(ids) == 0:
            # If no IDs were passed, return empty list
            cursor.close()
            conn.close()
            return self.folders

        ## Sanitize the IDs
        cleaned = [str(x) for x in ids if isinstance(x, int)]

        qry = """
              SELECT id, parent_id, label
                FROM folder
               WHERE id in ({0})
        """.format(",".join(cleaned))

        cursor.execute(qry)

        rows = cursor.fetchall()
        if not rows:
            # No rows, return empty list
            cursor.close()
            conn.close()
            return self.folders

        for row in rows:
            folder = Folder(row)
            self.folders.append(folder)

        cursor.close()
        conn.close()
        return self.folders

    def get_root_folders(self, folder_type=None):
        """
        Returns a list of Folder elements for the root folders.
        These should all map to entries within gear.ini -> [folders]
        folder_type should be either 'cart' or 'profile'
        """
        conn = Connection()
        cursor = conn.get_cursor(use_dict=True)

        qry = "SELECT id, label FROM folder WHERE parent_id IS NULL"
        cursor.execute(qry)

        # Create an index of all the root folders.  Still need to filter/map
        # them based on their type
        rfs = dict()

        rows = cursor.fetchall()
        if not rows:
            # No root folders, return empty list
            cursor.close()
            conn.close()
            return self.folders

        for row in rows:
            rfs[row["id"]] = row["label"]

        for scope in ["domain", "user", "group", "shared", "public"]:
            config_key = "{0}_{1}_master_id".format(folder_type, scope)
            folder_id = int(this.servercfg["folders"][config_key])

            if folder_id in rfs:
                folder = Folder(id=folder_id, parent_id=None, label=rfs[folder_id])
                self.folders.append(folder)

        cursor.close()
        conn.close()
        return self.folders

    def get_tree_by_folder_ids(self, ids=None, folder_type=None):
        """
        Similar to get_by_folder_ids() but this gets the entire tree for any folder IDs
        passed. Higher query cost than just running get_by_folder_ids().
        Also always returns the root folders, even if they're empty.
        This link looked like a good solution to handle within the database directly but
        couldn't get it to work across MySQL/MariaDB and versions.  Too delicate:
        https://stackoverflow.com/a/60019201/1368079
        """
        conn = Connection()
        cursor = conn.get_cursor(use_dict=True)
        self.get_root_folders(folder_type=folder_type)
        all_ids = list()

        # Remember the root folders so we don't duplicate them
        for folder in self.folders:
            all_ids.append(folder.id)

        new_ids_found = ids

        if new_ids_found is None or len(new_ids_found) == 0:
            # If no IDs were passed, just return the root folders
            return self.folders

        # If IDs were passed, we need to find all the folders that are parents of these
        #  IDs, and then recursively find their parents until we reach the root folders.
        while len(new_ids_found) > 0:
            cleaned = [str(x) for x in new_ids_found if isinstance(x, int)]

            qry = """
                  SELECT id, parent_id, label
                    FROM folder
                   WHERE id in ({0})
            """.format(",".join(cleaned))

            cursor.execute(qry)
            new_ids_found = list()

            rows = cursor.fetchall()
            if not rows:
                # No rows, break out of the loop
                break

            for row in rows:
                folder = Folder(
                    id=row["id"], parent_id=row["parent_id"], label=row["label"]
                )

                if folder.id not in all_ids:
                    all_ids.append(folder.id)
                    self.folders.append(folder)

                if folder.parent_id and folder.parent_id not in all_ids:
                    new_ids_found.append(folder.parent_id)

        cursor.close()
        conn.close()
        return self.folders


@dataclass
class DatasetLink:
    """
    An external link (resource) associated with a dataset.
    """
    id: int | None = None
    dataset_id: str | None = None
    resource: str | None = None
    label: str | None = None
    url: str | None = None

    def __repr__(self):
        return json.dumps(self.__dict__)

    def _serialize_json(self):
        return self.__dict__


@dataclass
class DatasetDisplay:
    """
    A saved plot display configuration for a dataset.
    """
    id: int | None = None
    dataset_id: str | None = None
    user_id: int | None = None
    label: str | None = None
    plot_type: str | None = None
    plotly_config: str | None = None

    def __repr__(self):
        return json.dumps(self.__dict__)

    def _serialize_json(self):
        return self.__dict__

    def save(self):
        """
        Currently assumes the display already exists and what you're saving here is a change
        to it.
        """
        if self.id is None:
            # TODO: implement new saves
            raise Exception(
                "Can only save changes to existing dataset displays currently"
            )
        else:
            conn = Connection()
            cursor = conn.get_cursor()

            sql = """
                  UPDATE dataset_display
                     SET dataset_id = %s,
                         user_id = %s,
                         label = %s,
                         plot_type = %s,
                         plotly_config = %s
                   WHERE id = %s
            """
            cursor.execute(
                sql,
                (
                    self.dataset_id,
                    self.user_id,
                    self.label,
                    self.plot_type,
                    self.plotly_config,
                    self.id,
                ),
            )

            conn.commit()
            cursor.close()
            conn.close()

    def remove(self):
        """
        Deletes the current display from the database.
        """
        conn = Connection()
        cursor = conn.get_cursor()

        # first remove any layout_display entries
        qry = """
                DELETE FROM layout_displays
                WHERE display_id = %s
        """
        cursor.execute(qry, (self.id,))

        # Then remove from anly dataset_preference entries
        qry = """
                DELETE FROM dataset_preference
                WHERE display_id = %s
        """
        cursor.execute(qry, (self.id,))

        # Then remove the display itself
        qry = """
                DELETE FROM dataset_display
                WHERE id = %s
        """
        cursor.execute(qry, (self.id,))

        cursor.close()
        conn.commit()
        conn.close()


@dataclass
class Dataset:
    """
    A dataset stored in gEAR, mirroring the dataset table plus some derived attributes.
    """
    id: str
    owner_id: int | None = None
    title: str | None = None
    organism_id: int | None = None
    pubmed_id: str | None = None
    geo_id: str | None = None
    is_public: int | None = None
    is_downloadable: int | None = None
    ldesc: str | None = None
    date_added: datetime.datetime | None = None
    dtype: str | None = None
    schematic_image: str | None = None
    share_id: str | None = None
    marked_for_removal: int | None = None
    load_status: str | None = None
    has_h5ad: int | None = None
    platform_id: str | None = None
    instrument_model: str | None = None
    library_selection: str | None = None
    library_source: str | None = None
    library_strategy: str | None = None
    contact_email: str | None = None
    contact_institute: str | None = None
    contact_name: str | None = None
    annotation_source: str | None = None
    plot_default: str | None = None
    annotation_release: str | None = None
    user_pii_affirmed: int | None = None
    # v2 metadata template fields (#390), see lib/gear/metadata_fields.py
    repository_accession: str | None = None
    device: str | None = None
    assay: str | None = None
    library_cons_method: str | None = None
    rna_extraction_method: str | None = None
    microarray_hybridization_protocol: str | None = None
    normalization_method: str | None = None
    log_transformation: str | None = None
    primary_analysis_completed: int | None = None
    file_format: str | None = None
    metadata_version: str | None = None
    metadata_source: str | None = None
    curation_flags: str | None = None
    pi_name: str | None = None
    # derived, here for convenience
    gene_count: int | None = None
    obs_count: int | None = None
    has_tarball: int = 0
    displays: list["DatasetDisplay"] = field(default_factory=list)
    tags: list[str] = field(default_factory=list)
    layouts: list["Layout"] = field(default_factory=list)
    links: list["DatasetLink"] = field(default_factory=list)
    user_name: str | None = None
    is_permalink: int | None = None

    # properties used elsewhere (like in the DatasetCollection methods)
    organism: str | None = None  # organism label
    access: str | None = None  # access level
    dataset_id: str | None = None
    user_id: int | None = None
    preview_image_url: str | None = None
    mg_preview_image_url: str | None = None
    is_owner: bool = False


    def __repr__(self):
        return json.dumps(self.__dict__)

    def _serialize_json(self):
        return self.__dict__

    def get_displays(self):
        """
        Populates the dataset displays attribute, a list of DatasetDisplay objects
        related to this dataset.
        """
        conn = Connection()
        cursor = conn.get_cursor()

        qry = """
              SELECT id, user_id, label, plot_type, plotly_config
                FROM dataset_display
               WHERE dataset_id = %s
        """
        cursor.execute(qry, (self.id,))
        self.displays.clear()

        rows = cursor.fetchall()
        if rows is None or len(rows) == 0:
            cursor.close()
            conn.close()
            return self.displays

        for display_id, user_id, label, plot_type, plotly_config in rows:
            display = DatasetDisplay(
                id=display_id,
                dataset_id=self.id,
                user_id=user_id,
                label=label,
                plot_type=plot_type,
                plotly_config=plotly_config,
            )

            self.displays.append(display)

        cursor.close()
        conn.close()

        return self.displays

    def get_owner_display(self, is_multigene=False):
        """
        Returns the display object for the owner of the dataset.
        """
        if self.owner_id is None:
            return None

        qry = """
              SELECT dd.id, dd.label, dd.plot_type, dd.plotly_config
                FROM dataset d
                    JOIN dataset_display dd ON d.id = dd.dataset_id
                    JOIN dataset_preference dp ON d.id=dp.dataset_id
                WHERE dp.user_id = d.owner_id
                AND dd.user_id = d.owner_id
                AND dp.is_multigene = %s
                AND d.id = %s;
        """
        conn = Connection()
        cursor = conn.get_cursor()

        cursor.execute(qry, (is_multigene, self.id))

        rows = cursor.fetchall()
        if rows is None or len(rows) == 0:
            cursor.close()
            conn.close()
            return None

        for row in rows:
            display = DatasetDisplay(
                id=row[0],
                dataset_id=self.id,
                user_id=self.owner_id,
                label=row[1],
                plot_type=row[2],
                plotly_config=row[3],
            )

            cursor.close()
            conn.close()
            return display

        return None

    def get_file_path(self, session_id=None):
        """
        Returns the file path for the dataset based on its type, presence of an h5ad file, and optional session ID.

        If the dataset type (`self.dtype`) is "spatial" and it does not have an h5ad file (`self.has_h5ad == 0`),
        returns the path to the corresponding .zarr file. Otherwise, returns the path to the .h5ad file.

        Parameters:
            session_id (str, optional): The session identifier. If provided, constructs the path within the session's
                analysis directory. If not provided, constructs the path in the default datasets directory.

        Returns:
            str: The absolute file path to the .zarr or .h5ad file for the dataset.
        """

        if self.dtype == "spatial":
            if session_id is None:
                zarr_file_path = "{0}/../www/datasets/spatial/{1}.zarr".format(
                    os.path.dirname(os.path.abspath(__file__)), self.id
                )
            else:
                zarr_file_path = "{0}/{1}/spatial/{2}.zarr".format(
                    this.analysis_base_dir, session_id, self.id
                )
            return zarr_file_path

        if session_id is None:
            h5ad_file_path = "{0}/../www/datasets/{1}.h5ad".format(
                os.path.dirname(os.path.abspath(__file__)), self.id
            )
        else:
            h5ad_file_path = "{0}/{1}/{2}.h5ad".format(
                this.analysis_base_dir, session_id, self.id
            )

        return h5ad_file_path

    def get_source_archive_path(self):
        """
        Returns the path of the dataset's original uploaded archive if one exists, else None.

        MEX/3-tab archives are kept with the extension they were uploaded with (.tar.gz, .tar
        or .zip), so this checks each of those next to get_tarball_path().
        """
        base_path = self.get_tarball_path().removesuffix(".tar.gz")

        for extension in (".tar.gz", ".tar", ".zip"):
            if os.path.exists(base_path + extension):
                return base_path + extension

        return None

    def get_tarball_path(self):
        """
        This returns where the path of where a dataset's tarball SHOULD be, it doesn't check that
        it's actually there. This allows for it to be used also for any process which wants to
        know where to write it.
        """
        tarball_file_path = "{0}/../www/datasets/{1}.tar.gz".format(
            os.path.dirname(os.path.abspath(__file__)), self.id
        )

        if self.dtype == "spatial":
            tarball_file_path = "{0}/../www/datasets/spatial/{1}.tar.gz".format(
                os.path.dirname(os.path.abspath(__file__)), self.id
            )

        return tarball_file_path

    def get_layouts(self, user=None, include_public=False):
        """
        Populates the dataset layouts attribute, a list of Layout objects in which
        this dataset can be found (only those which the user has rights to see.)

        First checks to see if self.layouts is empty.  If already populated, it is
        just returned.
        """
        if len(self.layouts) < 1:
            conn = Connection()
            cursor = conn.get_cursor()

            if user:
                qry = """
                      SELECT DISTINCT l.id, l.user_id, l.is_domain, l.label, l.is_current, l.share_id
                        FROM layout l
                             JOIN layout_displays lm ON lm.layout_id=l.id
                             JOIN dataset_display dd ON dd.id =lm.display_id
                       WHERE dd.dataset_id = %s
                             AND (l.is_domain = 1 OR l.user_id = %s)
                    ORDER BY l.label
                """
                cursor.execute(qry, (self.id, user.id))
            else:
                qry = """
                      SELECT DISTINCT l.id, l.user_id, l.is_domain, l.label, l.is_current, l.share_id
                        FROM layout l
                             JOIN layout_displays lm ON lm.layout_id=l.id
                             JOIN dataset_display dd ON dd.id =lm.display_id
                       WHERE dd.dataset_id = %s
                             AND l.is_domain = 1
                    ORDER BY l.label
                """
                cursor.execute(qry, (self.id,))

            rows = cursor.fetchall()
            if rows is None or len(rows) == 0:
                cursor.close()
                conn.close()
                return

            for row in rows:
                layout_obj = Layout(
                    id=row[0],
                    user_id=row[1],
                    is_domain=row[2],
                    label=row[3],
                    is_current=row[4],
                    share_id=row[5],
                )
                self.layouts.append(layout_obj)

            if include_public:
                qry = """
                      SELECT DISTINCT l.id, l.user_id, l.is_domain, l.label, l.is_current, l.share_id
                        FROM layout l
                             JOIN layout_displays lm ON lm.layout_id=l.id
                             JOIN dataset_display dd ON dd.id =lm.display_id
                       WHERE dd.dataset_id = %s
                             AND l.is_public = 1
                             AND l.is_domain = 0
                    ORDER BY l.label
                """
                cursor.execute(qry, (self.id,))

                rows = cursor.fetchall()
                if rows is None or len(rows) == 0:
                    cursor.close()
                    conn.close()
                    return

                for row in rows:
                    layout_obj = Layout(
                        id=row[0],
                        user_id=row[1],
                        is_domain=row[2],
                        label=row[3],
                        is_current=row[4],
                        share_id=row[5],
                    )
                    self.layouts.append(layout_obj)

            # deduplicate based on a layout's ID (in case user and public layouts overlap)
            # (normal set->list conversion doesn't work for objects)
            self.layouts = list(
                {layout_obj.id: layout_obj for layout_obj in self.layouts}.values()
            )

            cursor.close()
            conn.close()

        return self.layouts

    def get_links(self):
        """
        Populates the dataset links attribute, a list of DatasetLink objects
        associated with this dataset.

        First checks to see if self.links is empty.  If already populated, it is
        just returned.
        """
        if len(self.links) < 1:
            conn = Connection()
            cursor = conn.get_cursor()

            qry = "SELECT id, resource, label, url FROM dataset_link WHERE dataset_id = %s"
            cursor.execute(qry, (self.id,))

            rows = cursor.fetchall()
            if rows is None or len(rows) == 0:
                cursor.close()
                conn.close()
                return

            for id, resource, label, url in rows:
                dsl = DatasetLink(
                    dataset_id=self.id, resource=resource, label=label, url=url
                )
                self.links.append(dsl)

            cursor.close()
            conn.close()

        return self.links

    def get_shape(self, session_id=None, tuple_only=False):
        """
        Queries the dataset's source expression matrix in order to get its shape.

        This updates the gene_count and obs_count attributes, returns a string
        like '10000x20000' in format genes x obs
        """
        if self.dtype is None:
            raise Exception("Error: can't get shape for a dataset of unknown type")
        elif self.has_h5ad:
            ## File is under datasets/${id}.h5ad
            h5ad_file_path = self.get_file_path(session_id=session_id)

            from shadows import AnnDataShadow

            adata = AnnDataShadow(h5ad_file_path)
            (n_obs, n_vars) = adata.shape
            adata.close()

            if tuple_only:
                return (n_obs, n_vars)

            self.gene_count = n_vars  # type: ignore
            self.obs_count = n_obs  # type: ignore

            return "{0}x{1}".format(self.gene_count, self.obs_count)
        elif self.dtype == "spatial":
            zarr_file_path = self.get_file_path(session_id=session_id)
            table_path = "{0}/tables/table".format(zarr_file_path)

            import anndata
            try:
                adata = anndata.read_zarr(table_path)
            except FileNotFoundError:
                raise FileNotFoundError(f"No 'table' found in SpatialData tables at {table_path}")

            (n_obs, n_vars) = adata.shape

            if tuple_only:
                return (n_obs, n_vars)

            self.gene_count = n_vars  # type: ignore
            self.obs_count = n_obs  # type: ignore

    def to_json(self):
        """
        Return the string (JSON) representation of the dataset.
        """
        return str(self)

    def remove(self):
        """
        Removes a dataset and its dependencies from the database
        """
        raise Exception("Support not yet added to remove dataset via the API")

    def save_change(self, attribute=None, value=None):
        """
        Update a dataset attribute, both in the object and the relational database
        """
        if self.id is None:
            raise Exception("Error: no dataset id. Cannot save change.")
        if attribute is None:
            raise Exception("Error: no attribute given. Cannot save change.")

        ## quick sanitization of attribute
        attribute = re.sub("[^a-zA-Z0-9_]", "_", attribute)
        setattr(self, attribute, value)

        conn = Connection()
        cursor = conn.get_cursor()

        save_sql = """
            UPDATE dataset
            SET {0} = %s
            WHERE id = %s
        """.format(attribute)
        cursor.execute(save_sql, (str(value), self.id))

        conn.commit()
        cursor.close()
        conn.close()


@dataclass
class DatasetCollection:
    """
    A collection of Dataset objects.
    """
    datasets: list["Dataset"] = field(default_factory=list)

    def __repr__(self):
        return json.dumps(self.__dict__)

    def _serialize_json(self):
        # Called when json modules attempts to serialize
        return self.__dict__

    def filter_by_types(self, types=None):
        """
        Filters the collection by one or more dataset types (a list).
        """
        datasets_to_keep = []

        if types is None or len(types) == 0:
            # If no types are passed, keep all datasets
            return datasets_to_keep

        for dataset in self.datasets:
            if dataset.dtype in types:
                datasets_to_keep.append(dataset)

        self.datasets = datasets_to_keep

    def get_by_dataset_ids(self, ids=None, get_links=False):
        """
        Populate the collection with datasets matching the given IDs.

        Datasets marked for removal are skipped. Supplemental attributes such as organism,
        tags, user_name, has_tarball and has_h5ad are also set on each dataset.

        Args:
            ids (list): Dataset IDs to retrieve.
            get_links (bool): If True, also load each dataset's external links.

        Returns:
            list: The populated list of Dataset objects.
        """
        conn = Connection()
        cursor = conn.get_cursor()

        if not ids or len(ids) == 0:
            # If no IDs are passed, return an empty collection
            cursor.close()
            conn.close()
            self.datasets = []
            return self.datasets

        # I tried but couldn't make this work in a single query with IN () instead.
        qry = """
           SELECT d.id, d.title, o.label, d.pubmed_id, d.geo_id, d.is_public, d.is_downloadable, d.ldesc,
                  d.dtype, u.id, u.user_name, d.schematic_image, d.share_id,
                  d.marked_for_removal, d.date_added, d.load_status,
                  IFNULL(GROUP_CONCAT(t.label), 'NULL') as tags,
                  d.annotation_source, d.annotation_release, d.organism_id
             FROM dataset d
                  JOIN organism o ON d.organism_id=o.id
                  JOIN guser u ON d.owner_id=u.id
                  LEFT JOIN dataset_tag dt ON dt.dataset_id = IFNULL(d.id, 'NULL')
                  LEFT JOIN tag t ON t.id = IFNULL(dt.tag_id, 'NULL')
            WHERE d.id = %s
              AND d.marked_for_removal != 1
        GROUP BY d.id, d.title, o.label, d.pubmed_id, d.geo_id, d.is_public, d.is_downloadable, d.ldesc,
                   d.dtype, u.id, u.user_name, d.schematic_image, d.share_id,
                   d.marked_for_removal, d.date_added, d.load_status,
                   d.annotation_source, d.annotation_release, d.organism_id
        """
        for id in ids:
            cursor.execute(qry, (id,))

            rows = cursor.fetchall()
            if rows is None or len(rows) == 0:
                continue

            for row in rows:
                # valid pubmed IDs are numeric
                m = re.match(r"\d+", str(row[3]))
                if m:
                    pubmed_id = row[3]
                else:
                    pubmed_id = None

                date_added = row[14].isoformat()

                dataset = Dataset(
                    id=row[0],
                    title=row[1],
                    organism_id=row[19],
                    pubmed_id=pubmed_id,
                    geo_id=row[4],
                    is_public=row[5],
                    is_downloadable=row[6],
                    ldesc=row[7],
                    dtype=row[8],
                    owner_id=row[9],
                    schematic_image=row[11],
                    share_id=row[12],
                    date_added=date_added,
                    load_status=row[15],
                    annotation_source=row[17],
                    annotation_release=row[18],
                )

                # Add supplemental attributes this method created previously
                dataset.organism = row[2]
                dataset.tags = row[16].split(",")
                dataset.access = "access_level"
                dataset.user_name = row[10]

                if dataset.get_source_archive_path():
                    dataset.has_tarball = 1
                else:
                    dataset.has_tarball = 0

                # Check if the dataset file actually exists
                # If path is .zarr then it obviously is not h5ad
                # If .h5ad, check if it exists
                ds_file_path = dataset.get_file_path()
                if ds_file_path.endswith(".h5ad"):
                    dataset.has_h5ad = 1 if os.path.exists(ds_file_path) else 0
                else:
                    dataset.has_h5ad = 0

                #  TODO: These all need to be tracked through the code and removed
                dataset.dataset_id = dataset.id
                dataset.user_id = dataset.owner_id
                # plot_default needs to be removed everywhere
                # load_status needs to be removed everywhere
                # schematic_image ?

                if get_links:
                    dataset.get_links()

                self.datasets.append(dataset)

        cursor.close()
        conn.close()
        return self.datasets

    def get_public(self, has_h5ad=None, n=None, order_by=None, types=None):
        """
        Populates the DatasetCollection's datasets list with those datasets which are marked
        as public (with optional filtering arguments.)

        Does NOT clear the existing internal list first, so a few methods could be called to
        make custom collections.

        order_by: ['title' (default), 'date_added']

        types: ['single-cell-rnaseq', 'microarray']

        If ordering by date_added, the newest will be first.
        """

        if order_by is None:
            order_by = "title"

        conn = Connection()
        cursor = conn.get_cursor(use_dict=True)

        qry = """
              SELECT id, owner_id, title, organism_id, pubmed_id, geo_id, is_public, is_downloadable, ldesc,
                     date_added, dtype, schematic_image, share_id, marked_for_removal,
                     load_status, has_h5ad, log_transformation
                FROM dataset d
               WHERE d.is_public = 1
                 AND d.marked_for_removal = 0
        """
        qry_args = []

        if has_h5ad is not None:
            qry += " AND d.has_h5ad = %s"
            qry_args.append(has_h5ad)

        if order_by == "title":
            qry += " ORDER BY d.title"
        elif order_by == "date_added":
            qry += " ORDER BY d.date_added DESC"

        if n is not None:
            qry += " LIMIT {0}".format(n)

        cursor.execute(qry, qry_args)

        rows = cursor.fetchall()
        if rows is None or len(rows) == 0:
            cursor.close()
            conn.close()
            self.datasets = []
            return

        for r in rows:
            dataset = Dataset(
                id=r["id"],
                owner_id=r["owner_id"],
                title=r["title"],
                organism_id=r["organism_id"],
                pubmed_id=r["pubmed_id"],
                geo_id=r["geo_id"],
                is_public=r["is_public"],
                is_downloadable=r["is_downloadable"],
                ldesc=r["ldesc"],
                date_added=r["date_added"],
                dtype=r["dtype"],
                schematic_image=r["schematic_image"],
                share_id=r["share_id"],
                marked_for_removal=r["marked_for_removal"],
                load_status=r["load_status"],
                has_h5ad=r["has_h5ad"],
                log_transformation=r["log_transformation"],
            )
            self.datasets.append(dataset)

        if types is not None:
            self.filter_by_types(types=types)

        cursor.close()
        conn.close()

    def get_owned_by_user(self, has_h5ad=None, user=None, types=None):
        """
        Populate the collection with datasets owned by the given user.

        Args:
            has_h5ad (int): If given, only include datasets with this has_h5ad value.
            user (User): The owning user.
            types (list): If given, only keep datasets of these types.

        Raises:
            Exception: If no user is passed.
        """
        conn = Connection()
        cursor = conn.get_cursor(use_dict=True)

        if user is None:
            raise Exception(
                "Error: get_owned_by_user() requires a User object to be passed."
            )

        qry = """
              SELECT d.id, d.owner_id, d.title, organism_id, pubmed_id, geo_id, is_public, is_downloadable, ldesc,
                     date_added, dtype, schematic_image, share_id, marked_for_removal,
                     load_status, has_h5ad, log_transformation
                FROM dataset d
               WHERE d.owner_id = %s
                 AND d.marked_for_removal = 0
        """
        qry_args = [user.id]

        if has_h5ad is not None:
            qry += " AND d.has_h5ad = %s"
            qry_args.append(has_h5ad)

        qry += " ORDER BY d.title"

        cursor.execute(qry, qry_args)

        rows = cursor.fetchall()
        if rows is None or len(rows) == 0:
            cursor.close()
            conn.close()
            self.datasets = []
            return

        for r in rows:
            dataset = Dataset(
                id=r["id"],
                owner_id=r["owner_id"],
                title=r["title"],
                organism_id=r["organism_id"],
                pubmed_id=r["pubmed_id"],
                geo_id=r["geo_id"],
                is_public=r["is_public"],
                is_downloadable=r["is_downloadable"],
                ldesc=r["ldesc"],
                date_added=r["date_added"],
                dtype=r["dtype"],
                schematic_image=r["schematic_image"],
                share_id=r["share_id"],
                marked_for_removal=r["marked_for_removal"],
                load_status=r["load_status"],
                has_h5ad=r["has_h5ad"],
                log_transformation=r["log_transformation"],
            )
            self.datasets.append(dataset)

        if types is not None:
            self.filter_by_types(types=types)

        cursor.close()
        conn.close()

    def get_shared_with_user(self, has_h5ad=None, user=None, types=None):
        """
        Populate the collection with datasets explicitly shared with the given user.

        Args:
            has_h5ad (int): If given, only include datasets with this has_h5ad value.
            user (User): The user the datasets are shared with.
            types (list): If given, only keep datasets of these types.

        Raises:
            Exception: If no user is passed.
        """
        conn = Connection()
        cursor = conn.get_cursor(use_dict=True)

        if user is None:
            raise Exception(
                "Error: get_shared_with_user() requires a User object to be passed."
            )

        qry = """
              SELECT d.id, d.owner_id, d.title, organism_id, pubmed_id, geo_id, is_public, is_downloadable, ldesc,
                     date_added, dtype, schematic_image, share_id, marked_for_removal,
                     load_status, has_h5ad, log_transformation
                FROM dataset d
                     JOIN dataset_shares ds ON d.id=ds.dataset_id
               WHERE ds.user_id = %s
                 AND ds.is_allowed = 1
                 AND d.marked_for_removal = 0
        """
        qry_args = [user.id]

        if has_h5ad is not None:
            qry += " AND d.has_h5ad = %s"
            qry_args.append(has_h5ad)

        qry += " ORDER BY d.title"

        cursor.execute(qry, qry_args)
        rows = cursor.fetchall()
        if rows is None or len(rows) == 0:
            cursor.close()
            conn.close()
            self.datasets = []
            return

        for r in rows:
            dataset = Dataset(
                id=r["id"],
                owner_id=r["owner_id"],
                title=r["title"],
                organism_id=r["organism_id"],
                pubmed_id=r["pubmed_id"],
                geo_id=r["geo_id"],
                is_public=r["is_public"],
                is_downloadable=r["is_downloadable"],
                ldesc=r["ldesc"],
                date_added=r["date_added"],
                dtype=r["dtype"],
                schematic_image=r["schematic_image"],
                share_id=r["share_id"],
                marked_for_removal=r["marked_for_removal"],
                load_status=r["load_status"],
                has_h5ad=r["has_h5ad"],
                log_transformation=r["log_transformation"],
            )
            self.datasets.append(dataset)

        if types is not None:
            self.filter_by_types(types=types)

        cursor.close()
        conn.close()

    def to_json(self):
        """
        Return the string (JSON) representation of the collection.
        """
        return str(self)


@dataclass
class Gene:
    """
    A gene annotation record, with optionally loaded GO terms, dbxrefs and aliases.
    """
    id: int | None = None
    ensembl_id: list[str] | None = None
    ensembl_version: str | None = None
    ensembl_release: int | None = None
    genbank_acc: str | None = None
    organism_id: int | None = None
    molecule: str | None = None
    start: int | None = None
    stop: int | None = None
    gene_symbol: str | None = None
    product: str | None = None
    biotype: str | None = None

    # derived, not in the relational DB
    go_terms: list[dict] = field(default_factory=list)
    dbxrefs: list[dict] = field(default_factory=list)
    aliases: list[dict] = field(default_factory=list)

    def __repr__(self):
        return json.dumps(self.__dict__)

    def load_aliases(self):
        """
        Load the non-primary gene symbols for this gene into self.aliases.
        """
        self.aliases = list()

        qry = "SELECT label FROM gene_symbol WHERE gene_id = %s AND is_primary = 0"
        conn = Connection()
        cursor = conn.get_cursor()
        cursor.execute(qry, (self.id,))

        rows = cursor.fetchall()
        if rows is None or len(rows) == 0:
            # No aliases found, return empty list
            cursor.close()
            conn.close()
            return

        for (alias,) in rows:
            self.aliases.append({"label": alias})

        cursor.close()
        conn.close()

    def load_dbxrefs(self):
        """
        Load this gene's database cross-references into self.dbxrefs (without URLs).
        """
        self.dbxrefs = list()

        qry = "SELECT dbxref FROM gene_dbxref WHERE gene_id = %s"
        conn = Connection()
        cursor = conn.get_cursor()
        cursor.execute(qry, (self.id,))

        rows = cursor.fetchall()
        if rows is None or len(rows) == 0:
            # No dbxrefs found, return empty list
            cursor.close()
            conn.close()
            return

        for (dbxref,) in rows:
            dbxref_parts = dbxref.split(":")
            source = dbxref_parts[0]
            identifier = dbxref_parts[1]
            self.dbxrefs.append(
                {"source": source, "identifier": identifier, "url": None}
            )

        cursor.close()
        conn.close()

    def load_dbxref_links(self):
        """
        Loads the database references for the current gene and also forms URL strings for
        each where we have a mapping from the source to a URL.  If there are no current
        dbxrefs it pulls them first.  If some are present, it trusts that is the list
        to use and doesn't query the database for them.

        Each link element has these attributes:

        - source: The label which will show
        - identifier: What will be used in URL building, usually the gene symbol
        - url: Well, the URL
        - title: What shows on hover, often an expansion of the source (optional)
        """
        if len(self.dbxrefs) == 0:
            self.load_dbxrefs()

        # Do the Ensembl one
        self.dbxrefs.append(
            {
                "source": "ENSEMBL",
                "identifier": self.ensembl_id,
                "url": "https://www.ensembl.org/id/{0}".format(self.ensembl_id),
            }
        )

        # Add a PubMed search term link
        self.dbxrefs.append(
            {
                "source": "PubMed",
                "identifier": self.gene_symbol,
                "url": "http://www.ncbi.nlm.nih.gov/pubmed/?term={0}".format(
                    self.gene_symbol
                ),
            }
        )

        # Does the user want Homologene links?
        if "HomoloGene" in this.links_out and this.links_out["HomoloGene"] is True:
            if self.gene_symbol is not None:
                hg_url = (
                    "https://www.ncbi.nlm.nih.gov/datasets/gene/taxon/1/?search="
                    + self.gene_symbol.upper()
                )
                self.dbxrefs.append(
                    {
                        "source": "HomoloGene",
                        "identifier": self.gene_symbol,
                        "url": hg_url,
                    }
                )

        if this.domain_label == "gear":
            # Add one for the SHIELD
            self.dbxrefs.append(
                {"source": "SHIELD", "identifier": self.gene_symbol, "url": None}
            )

            # Hack to add DVD links until they have SSL enabled and we can use their API instead
            if "DVD" in this.links_out and this.links_out["DVD"] is True:
                dvd_genes = [
                    "ACTG1",
                    "ADCY1",
                    "ADGRV1",
                    "GPR98",
                    "AIFM1",
                    "ALMS1",
                    "ATP2B2",
                    "ATP6V1B1",
                    "BDP1",
                    "BSND",
                    "C10orf2",
                    "CABP2",
                    "CACNA1D",
                    "CCDC50",
                    "CD164",
                    "CDC14A",
                    "CDH23",
                    "CEACAM16",
                    "CIB2",
                    "CISD2",
                    "CLDN14",
                    "CLIC5",
                    "CLPP",
                    "CLRN1",
                    "COCH",
                    "COL11A1",
                    "COL11A2",
                    "COL2A1",
                    "COL4A3",
                    "COL4A4",
                    "COL4A5",
                    "COL4A6",
                    "COL9A1",
                    "COL9A2",
                    "CRYM",
                    "DCDC2",
                    "DFNA5",
                    "DFNB31 (WHRN)",
                    "DFNB59 (PJVK)",
                    "DIABLO",
                    "DIAPH1",
                    "DIAPH3",
                    "DSPP",
                    "EDN3",
                    "EDNRB",
                    "ELMOD3",
                    "EPS8",
                    "EPS8L2",
                    "ESPN",
                    "ESRRB",
                    "EYA1",
                    "EYA4",
                    "FAM65B",
                    "FGF3",
                    "FGFR1",
                    "FGFR2",
                    "FOXI1",
                    "GATA3",
                    "GIPC3",
                    "GJB2",
                    "GJB3",
                    "GJB6",
                    "GPSM2",
                    "GRHL2",
                    "GRXCR1",
                    "GRXCR2",
                    "HARS2",
                    "HGF",
                    "HOMER2",
                    "HSD17B4",
                    "ILDR1",
                    "KARS",
                    "KCNE1",
                    "KCNJ10",
                    "KCNQ1",
                    "KCNQ4",
                    "KITLG",
                    "LARS2",
                    "LHFPL5",
                    "LOXHD1",
                    "LOXL3",
                    "LRTOMT",
                    "MARVELD2",
                    "MCM2",
                    "MET",
                    "MIR96",
                    "MITF",
                    "MSRB3",
                    "MT-RNR1",
                    "MT-TL1",
                    "MT-TS1",
                    "MYH14",
                    "MYH9",
                    "MYO15A",
                    "MYO3A",
                    "MYO6",
                    "MYO7A",
                    "NARS2",
                    "NLRP3",
                    "OPA1",
                    "OSBPL2",
                    "OTOA",
                    "OTOF",
                    "OTOG",
                    "OTOGL",
                    "P2RX2",
                    "PAX3",
                    "PCDH15",
                    "PDZD7",
                    "PEX1",
                    "PEX6",
                    "PNPT1",
                    "POLR1C",
                    "POLR1D",
                    "POU3F4",
                    "POU4F3",
                    "PRPS1",
                    "PTPRQ",
                    "RDX",
                    "ROR1",
                    "S1PR2",
                    "SERPINB6",
                    "SIX1",
                    "SIX5",
                    "SLC17A8",
                    "SLC22A4",
                    "SLC26A4",
                    "SLC26A5",
                    "SLITRK6",
                    "SMPX",
                    "SNAI2",
                    "SOX10",
                    "STRC",
                    "SYNE4",
                    "TBC1D24",
                    "TBX1",
                    "TCOF1",
                    "TECTA",
                    "TECTB",
                    "TIMM8A",
                    "TJP2",
                    "TMC1",
                    "TMEM132E",
                    "TMIE",
                    "TMPRSS3",
                    "TNC",
                    "TPRN",
                    "TRIOBP",
                    "TSPEAR",
                    "USH1C",
                    "USH1G",
                    "USH2A",
                    "WFS1",
                ]
                if self.gene_symbol and self.gene_symbol.upper() in dvd_genes:
                    dvd_url = (
                        "http://deafnessvariationdatabase.org/gene/"
                        + self.gene_symbol.upper()
                    )
                    self.dbxrefs.append(
                        {
                            "source": "DVD",
                            "identifier": self.gene_symbol,
                            "url": dvd_url,
                            "title": "Deafness Variation Database",
                        }
                    )

        elif this.domain_label == "nemo":
            pass

        for dbxref in self.dbxrefs:
            source = dbxref["source"]

            if source == "CCDS":
                dbxref["url"] = (
                    "https://www.ncbi.nlm.nih.gov/CCDS/CcdsBrowse.cgi?REQUEST=CCDS&GO=MainBrowse&DATA={0}".format(
                        dbxref["identifier"]
                    )
                )
            elif source == "SHIELD":
                dbxref["url"] = (
                    "https://shield.hms.harvard.edu/viewgene.html?gene={0}".format(
                        dbxref["identifier"]
                    )
                )
            elif source == "UCSC":
                if self.organism_id == 1:
                    dbxref["url"] = (
                        "http://genome.ucsc.edu/cgi-bin/hgTracks?org=mouse&db=mm10&"
                        "singleSearch=knownCanonical&position={0}".format(
                            dbxref["identifier"]
                        )
                    )
            elif source == "UniParc":
                dbxref["url"] = "https://www.uniprot.org/uniparc/{0}?sort=score".format(
                    dbxref["identifier"]
                )
            elif source == "Uniprot/SWISSPROT":
                dbxref["url"] = "https://www.uniprot.org/uniprot/{0}".format(
                    dbxref["identifier"]
                )

                # Bonus, all swissprot entries are also indexed in Phosphosite
                phospho_url = (
                    "https://www.phosphosite.org/uniprotAccAction?id={0}".format(
                        dbxref["identifier"]
                    )
                )
                self.dbxrefs.append(
                    {
                        "source": "PhosphoSite",
                        "identifier": self.gene_symbol,
                        "url": phospho_url,
                    }
                )

    def load_go_terms(self):
        """
        Load the GO terms linked to this gene into self.go_terms.
        """
        self.go_terms = list()

        qry = """
              SELECT go.go_id, go.name
               FROM gene_go_link ggl
                    JOIN go ON ggl.go_id = go.go_id
               WHERE ggl.gene_id = %s
        """
        conn = Connection()
        cursor = conn.get_cursor()
        cursor.execute(qry, (self.id,))

        rows = cursor.fetchall()
        if not rows or len(rows) == 0:
            cursor.close()
            conn.close()
            return

        for go_id, go_name in rows:
            self.go_terms.append({"go_id": go_id, "name": go_name})

        cursor.close()
        conn.close()


@dataclass
class GeneCollection:
    """
    A collection of Gene objects.
    """
    genes: list["Gene"] = field(default_factory=list)

    def add_gene(self, gene):
        """
        Append a Gene to the collection.
        """
        self.genes.append(gene)

    def get_by_gene_symbol(
        self, gene_symbol=None, exact=None, organism_id=None
    ):
        """
        Searches the database by gene symbol and populates the GeneCollection.genes attribute.

        The 'gene_symbol' argument can be a space-separated list
        """
        conn = Connection()
        cursor = conn.get_cursor()

        # Keeps track of those we've found already so we don't show duplicates.
        #  The count is how many of that gene symbol were in that release.
        # h{gene_symbol}{organism_id} = {'ensembl_release': 93, count: 3}
        found = defaultdict(dict)

        if gene_symbol is None or len(gene_symbol) == 0:
            cursor.close()
            conn.close()
            return

        gene_symbols = gene_symbol.split(" ")

        org_addendum = ""
        if organism_id:
            org_addendum = "AND organism_id = {} ".format(organism_id)

        for gene_symbol in gene_symbols:
            if len(gene_symbol) == 0:
                continue

            qry_select = """
              SELECT id, ensembl_id, ensembl_version, ensembl_release, genbank_acc, organism_id,
                     molecule, start, stop, gene_symbol, product, biotype
                FROM gene
            """
            qry_order = "ORDER BY gene_symbol, organism_id, ensembl_release DESC"


            # this comes from javascript as a string true/false
            if exact in [True, "true", 1, "1"]:
                qry_where = "WHERE gene_symbol = %s"
                qry_param = (gene_symbol,)
            else:
                qry_where = "WHERE gene_symbol LIKE %s"
                qry_param = ("%" + gene_symbol + "%",)

            qry = qry_select + qry_where + " " + org_addendum + qry_order

            cursor.execute(qry, qry_param)

            rows = cursor.fetchall()
            if rows is None or len(rows) == 0:
                continue
            for (
                id,
                ensembl_id,
                ensembl_version,
                ensembl_release,
                genbank_acc,
                organism_id,
                molecule,
                start,
                stop,
                gene_symbol,
                product,
                biotype,
            ) in rows:
                lc_gene_symbol = gene_symbol.lower()

                if organism_id in found[lc_gene_symbol]:
                    if (
                        found[lc_gene_symbol][organism_id]["ensembl_release"]
                        == ensembl_release
                    ):
                        found[lc_gene_symbol][organism_id]["count"] += 1

                    continue
                else:
                    found[lc_gene_symbol][organism_id] = {
                        "ensembl_release": ensembl_release,
                        "count": 1,
                    }

                gene = Gene(
                    id=id,
                    ensembl_id=ensembl_id,
                    ensembl_version=ensembl_version,
                    ensembl_release=ensembl_release,
                    genbank_acc=genbank_acc,
                    organism_id=organism_id,
                    molecule=molecule,
                    start=start,
                    stop=stop,
                    gene_symbol=gene_symbol,
                    product=product,
                    biotype=biotype,
                )

                self.add_gene(gene)

        cursor.close()
        conn.close()


class GeneCart:
    """
    A gene cart (gene list) owned by a user, either unweighted or weighted.
    """
    def __init__(
        self,
        id=None,
        user_id=None,
        gctype=None,
        label=None,
        ldesc=None,
        organism_id=None,
        genes=None,
        share_id=None,
        is_public=None,
        is_domain=None,
        date_added=None,
        folder_id=None,
        folder_parent_id=None,
        folder_label=None,
    ):
        self.id = id
        self.user_id = user_id
        self.gctype = gctype
        self.label = label
        self.organism_id = organism_id
        self.ldesc = ldesc
        self.share_id = share_id
        self.is_public = is_public
        self.is_domain = is_domain
        self.date_added = date_added

        if not share_id:
            self.share_id = str(uuid.uuid4()).split("-")[0]

        # TODO: This should be a reference to a GeneCollection
        self.genes = list()
        self.num_genes = len(self.genes)

        # The are derived, populated by GeneCartCollection methods
        self.folder_id = folder_id
        self.folder_parent_id = folder_parent_id
        self.folder_label = folder_label

        # Derived from other scripts (i.e. search_gene_carts.cgi)
        self.user_name: str | None = None
        self.organism: str | None = None
        self.is_owner = False

    def __repr__(self):
        return json.dumps(self.__dict__)

    def add_gene(self, gene):
        """
        Append a gene to the cart's gene list.
        """
        self.genes.append(gene)

    def get_genes(self):
        """
        Load the gene symbols of this cart into self.genes and update num_genes.

        Only works for unweighted-list gene carts.
        """
        # Only works for unweighted-list gctype.
        conn = Connection()
        cursor = conn.get_cursor()

        qry = "SELECT gene_symbol FROM gene_cart_member WHERE gene_cart_id = %s"
        cursor.execute(qry, (self.id,))

        self.genes = list()

        rows = cursor.fetchall()
        if rows is None or len(rows) == 0:
            self.num_genes = 0
            cursor.close()
            conn.close()
            return

        for row in rows:
            self.genes.append(row[0])

        self.num_genes = len(self.genes)

        cursor.close()
        conn.close()

    def get_gene_counts(self):
        """
        Set self.num_genes without loading the genes themselves.

        Weighted carts are counted from their cart file; unweighted carts from the database.
        """
        conn = Connection()
        cursor = conn.get_cursor()

        if self.gctype == "weighted-list":
            current_dir = os.path.dirname(os.path.abspath(__file__))
            CARTS_DIR = os.path.abspath(os.path.join(current_dir, '..', 'www', 'carts'))
            # Find cart file in directory, read in and count the rows
            file_path = os.path.join(CARTS_DIR, f"cart.{self.share_id}.tab")
            if os.path.isfile(file_path):
                with open(file_path, 'r') as ifh:
                    # Remove header
                    ifh.readline()
                    # Not saving weighted genes to return.  We don't need them (and it's too much data)
                    self.num_genes = len(ifh.readlines())
        elif self.gctype == "unweighted-list":
            qry = "SELECT COUNT(*) FROM gene_cart_member WHERE gene_cart_id = %s"
            cursor.execute(qry, (self.id,))
            result = cursor.fetchone()
            self.num_genes = result[0] if result is not None else 0
        else:
            print("Error: unknown gctype {0}".format(self.gctype), file=sys.stderr)
            self.num_genes = 0

        cursor.close()
        conn.close()

    def remove(self):
        """
        Removes a gene cart and its dependencies from the database.  Requires object's
        'id' attribute to be defined.
        """
        if not self.id:
            raise Exception("Failed to delete a gene cart without an ID")

        # gene_cart_member entries are deleted by foreign key cascade
        conn = Connection()
        cursor = conn.get_cursor()

        sql = "DELETE FROM gene_cart WHERE id = %s"
        cursor.execute(sql, (self.id,))

        conn.commit()
        cursor.close()
        conn.close()

    def remove_all_members(self, cursor=None):
        """
        Remove all members from the gene cart.

        If a cursor is passed, the delete runs on it and the caller is responsible for
        committing.  Otherwise a new connection is opened and committed here.
        """
        sql = "DELETE FROM gene_cart_member WHERE gene_cart_id = %s"

        if cursor is not None:
            cursor.execute(sql, (self.id,))
            return

        conn = Connection()
        cursor = conn.get_cursor()
        cursor.execute(sql, (self.id,))

        conn.commit()
        cursor.close()
        conn.close()

    def save(self):
        """
        Will perform a save or an update depending on whether the ID attribute is
        defined.
        """
        conn = Connection()
        cursor = conn.get_cursor()

        if self.id is None:
            # ID is empty, this is a new one
            #  Insert the cart and then add the members
            gc_insert_qry = """
                            INSERT INTO gene_cart (user_id, label, organism_id, share_id, is_public, is_domain, gctype, ldesc)
                            VALUES (%s, %s, %s, %s, %s, %s, %s, %s)
            """

            cursor.execute(
                gc_insert_qry,
                (
                    self.user_id,
                    self.label,
                    self.organism_id,
                    self.share_id,
                    self.is_public,
                    self.is_domain,
                    self.gctype,
                    self.ldesc,
                ),
            )
            self.id = cursor.lastrowid

            # Save the members of the cart in the same transaction as the cart itself
            if self.gctype == "unweighted-list":
                self.save_members(cursor=cursor)
        else:
            # ID already populated
            # TODO: Update cart properties.  Members can be replaced with save_members()
            raise Exception("Called feature not yet implemented")

        cursor.close()
        conn.commit()
        conn.close()

    def save_members(self, cursor=None):
        """
        Replace the members of the cart in the database with self.genes.  Only works for
        unweighted-list carts.  Duplicate gene symbols are only saved once.

        If a cursor is passed, the writes run on it and the caller is responsible for
        committing.  Otherwise a new connection is opened, and the delete and inserts are
        committed together so a failed insert does not leave the cart emptied.
        """
        if self.id is None:
            raise Exception("Error: no gene cart id. Cannot save members.")

        # Only save unweighted-list genes as members.  Weighted lists will have lots more members
        # and can be read from disk instead of storing in the db.
        if self.gctype != "unweighted-list":
            raise Exception(
                "Error: save_members() only works for unweighted-list carts."
            )

        conn = None
        if cursor is None:
            conn = Connection()
            cursor = conn.get_cursor()

        gcm_insert_qry = (
            "INSERT INTO gene_cart_member (gene_cart_id, gene_symbol) VALUES (%s, %s)"
        )

        # Remove any existing members first
        self.remove_all_members(cursor=cursor)

        # dict.fromkeys removes duplicates while keeping the original order
        gene_symbols = dict.fromkeys(gene.gene_symbol for gene in self.genes)
        for gene_symbol in gene_symbols:
            cursor.execute(gcm_insert_qry, (self.id, gene_symbol))

        if conn is not None:
            conn.commit()
            cursor.close()
            conn.close()

    def save_change(self, attribute=None, value=None):
        """
        Update a cart attribute, both in the object and the relational database
        """
        if self.id is None:
            raise Exception("Error: no gene cart id. Cannot save change.")
        if attribute is None:
            raise Exception("Error: no attribute given. Cannot save change.")

        ## quick sanitization of attribute
        attribute = re.sub("[^a-zA-Z0-9_]", "_", attribute)
        setattr(self, attribute, value)

        conn = Connection()
        cursor = conn.get_cursor()

        save_sql = """
            UPDATE gene_cart
            SET {0} = %s
            WHERE id = %s
        """.format(attribute)
        cursor.execute(save_sql, (str(value), self.id))

        conn.commit()
        cursor.close()
        conn.close()

    def update_from_json(self, json_obj):
        """
        Takes an existing GeneCart object and updates/overrides any attributes provided by the
        passed data structure.

        Assumes json_obj is a parsed version of a string like this:
        {"label": "Test",
         "session_id": "e385305c-4387-433e-8b62-4bcf7c30ac52",
         "genes":
           [{"id": 2804, "gene_symbol": "Otor"},
            {"id": 2957, "gene_symbol": "Tgfbi"},
            {"id": 15772, "gene_symbol": "H19"},
            {"id": 168014, "gene_symbol": "Kctd12"}]
        }
        """
        if "label" in json_obj:
            self.label = json_obj["label"]

        if "organism_id" in json_obj:
            self.organism_id = json_obj["organism_id"]

        if "session_id" in json_obj and not self.user_id:
            user_logged_in = get_user_from_session_id(json_obj["session_id"])
            if user_logged_in is None:
                raise Exception(
                    "Error: No user logged in with session_id {0}".format(
                        json_obj["session_id"]
                    )
                )
            self.user_id = user_logged_in.id

        if "gctype" in json_obj:
            self.gctype = json_obj["gctype"]

        if "is_public" in json_obj:
            self.is_public = json_obj["is_public"]

        if "is_domain" in json_obj:
            self.is_domain = json_obj["is_domain"]

        if "genes" in json_obj:
            self.genes = list()

            for gene_dict in json_obj["genes"]:
                gene = Gene(gene_symbol=gene_dict["gene_symbol"])
                self.add_gene(gene)


@dataclass
class GeneCartCollection:
    """
    A collection of GeneCart objects.

    If include_genes is False, only gene counts are loaded for each cart.
    """
    carts: list["GeneCart"] = field(default_factory=list)

    # should gene-populating methods called to include gene members (lots of overhead)
    include_genes: bool = True

    def __repr__(self):
        return json.dumps(self.__dict__)

    def _serialize_json(self):
        # Called when json modules attempts to serialize
        return self.__dict__

    def _row_to_cart_object(self, row):
        """
        Utility function so we don't have to repeat the SQL->Python object conversion
        """
        cart = GeneCart(
            id=row["id"],
            user_id=row["user_id"],
            organism_id=row["organism_id"],
            gctype=row["gctype"],
            label=row["label"],
            ldesc=row["ldesc"],
            share_id=row["share_id"],
            is_public=row["is_public"],
            is_domain=row["is_domain"],
            date_added=row["date_added"].isoformat(),
            folder_id=row["folder_id"],
            folder_parent_id=row["parent_id"],
            folder_label=row["folder_label"],
        )

        return cart

    def get_by_cart_ids(self, ids=[]):
        """
        Populate the collection with gene carts matching the given cart IDs.

        Returns:
            list: The populated list of GeneCart objects.

        Raises:
            Exception: If no IDs are provided.
        """
        if not ids:
            raise Exception("No cart IDs provided to get_by_cart_ids")

        conn = Connection()
        cursor = conn.get_cursor(use_dict=True)

        qry = """
              SELECT gc.id, gc.user_id, gc.organism_id, gc.gctype, gc.label, gc.ldesc, gc.share_id,
                     gc.is_public, gc.is_domain, gc.date_added, f.id as folder_id, f.parent_id,
                     f.label as folder_label
                FROM gene_cart gc
                     LEFT JOIN folder_member fm ON fm.item_id=gc.id
                     LEFT JOIN folder f ON f.id=fm.folder_id
               WHERE gc.id = %s
                 AND (fm.item_type = 'genecart' or fm.item_type is NULL)
            ORDER BY gc.label
        """

        for id in ids:
            cursor.execute(qry, (id,))

            rows = cursor.fetchall()
            if not rows:
                cursor.close()
                conn.close()
                # No carts found, return empty list
                self.carts = []
                return self.carts

            for row in rows:
                cart = self._row_to_cart_object(row)

                if self.include_genes:
                    cart.get_genes()
                else:
                    cart.get_gene_counts()

                self.carts.append(cart)

        cursor.close()
        conn.close()
        return self.carts

    def get_by_share_ids(self, share_ids=[]):
        """
        Populate the collection with gene carts matching the given share IDs.

        Returns:
            list: The populated list of GeneCart objects.

        Raises:
            Exception: If no share IDs are provided.
        """
        if not share_ids:
            raise Exception("No share_ids provided to get_by_share_ids")

        conn = Connection()
        cursor = conn.get_cursor(use_dict=True)

        qry = """
              SELECT gc.id, gc.user_id, gc.organism_id, gc.gctype, gc.label, gc.ldesc, gc.share_id,
                     gc.is_public, gc.is_domain, gc.date_added, f.id as folder_id, f.parent_id,
                     f.label as folder_label
                FROM gene_cart gc
                     LEFT JOIN folder_member fm ON fm.item_id=gc.id
                     LEFT JOIN folder f ON f.id=fm.folder_id
               WHERE gc.share_id = %s
                 AND (fm.item_type = 'genecart' or fm.item_type is NULL)
            ORDER BY gc.label
        """

        for share_id in share_ids:
            cursor.execute(qry, (share_id,))

            rows = cursor.fetchall()
            if not rows:
                cursor.close()
                conn.close()
                # No carts found, return empty list
                self.carts = []
                return self.carts

            for row in rows:
                cart = self._row_to_cart_object(row)
                if self.include_genes:
                    cart.get_genes()
                else:
                    cart.get_gene_counts()

                self.carts.append(cart)

        cursor.close()
        conn.close()
        return self.carts

    def get_by_user(self, user=None):
        """
        Populate the collection with gene carts owned by the given user.

        Returns:
            list: The populated list of GeneCart objects.

        Raises:
            Exception: If no user is provided.
        """
        if not user:
            raise Exception("User not provided to get_by_user")

        conn = Connection()
        cursor = conn.get_cursor(use_dict=True)

        qry = """
              SELECT gc.id, gc.user_id, gc.organism_id, gc.gctype, gc.label, gc.ldesc, gc.share_id,
                     gc.is_public, gc.is_domain, gc.date_added, f.id as folder_id, f.parent_id,
                     f.label as folder_label
                FROM gene_cart gc
                     LEFT JOIN folder_member fm ON fm.item_id=gc.id
                     LEFT JOIN folder f ON f.id=fm.folder_id
               WHERE gc.user_id = %s
                 AND (fm.item_type = 'genecart' or fm.item_type is NULL)
            ORDER BY gc.label
        """

        cursor.execute(qry, (user.id,))

        rows = cursor.fetchall()
        if not rows:
            cursor.close()
            conn.close()
            # No carts found, return empty list
            self.carts = []
            return self.carts

        for row in rows:
            cart = self._row_to_cart_object(row)

            if self.include_genes:
                cart.get_genes()
            else:
                cart.get_gene_counts()

            self.carts.append(cart)

        cursor.close()
        conn.close()
        return self.carts

    def get_by_user_groups(self, user=None):
        """
        Put here as it will be needed in the future. User groups not yet supported.
        """

        if not user:
            raise Exception("User not provided to get_by_user_groups")

        conn = Connection()
        cursor = conn.get_cursor(use_dict=True)

        qry = """
              SELECT gc.id, gc.user_id, gc.organism_id, gc.gctype, gc.label, gc.ldesc,
                     gc.share_id, gc.is_public, gc.is_domain, gc.date_added, f.id as folder_id,
                     f.parent_id, f.label as folder_label
                FROM ggroup g
                     JOIN user_group_membership ugm ON ugm.group_id=g.id
                     JOIN guser u ON u.id=ugm.user_id
                     JOIN gene_cart_group_membership gcgm ON gcgm.group_id=g.id
                     JOIN gene_cart gc ON gcgm.gene_cart_id=gc.id
                     LEFT JOIN folder_member fm ON fm.item_id=gc.id
                     LEFT JOIN folder f ON f.id=fm.folder_id
               WHERE u.id = %s
                 AND (fm.item_type = 'genecart' or fm.item_type is NULL)
            ORDER BY gc.label
        """
        cursor.execute(qry, (user.id,))

        rows = cursor.fetchall()
        if not rows:
            cursor.close()
            conn.close()
            # No carts found, return empty list
            self.carts = []
            return self.carts

        for row in rows:
            cart = self._row_to_cart_object(row)

            if self.include_genes:
                cart.get_genes()
            else:
                cart.get_gene_counts()

            self.carts.append(cart)

        cursor.close()
        conn.close()
        return self.carts

    def get_by_user_recent(self, user=None, n=None):
        """
        Populate the collection with the user's gene carts, most recently added first.

        Args:
            user (User): The owning user.
            n (int): Maximum number of carts to return. All are returned if None.

        Returns:
            list: The populated list of GeneCart objects.

        Raises:
            Exception: If no user is provided.
        """
        if not user:
            raise Exception("No user provided to get_by_user_recent")

        conn = Connection()
        cursor = conn.get_cursor(use_dict=True)

        qry = """
              SELECT gc.id, gc.user_id, gc.organism_id, gc.gctype, gc.label, gc.ldesc, gc.share_id,
                     gc.is_public, gc.is_domain, gc.date_added, f.id as folder_id, f.parent_id,
                     f.label as folder_label
                FROM gene_cart gc
                     LEFT JOIN folder_member fm ON fm.item_id=gc.id
                     LEFT JOIN folder f ON f.id=fm.folder_id
               WHERE gc.user_id = %s
                 AND (fm.item_type = 'genecart' or fm.item_type is NULL)
            ORDER BY gc.date_added DESC
        """
        cursor.execute(qry, (user.id,))

        rows_returned = 0

        rows = cursor.fetchall()
        if not rows:
            cursor.close()
            conn.close()
            # No carts found, return empty list
            self.carts = []
            return self.carts

        for row in rows:
            cart = self._row_to_cart_object(row)

            if self.include_genes:
                cart.get_genes()
            else:
                cart.get_gene_counts()

            self.carts.append(cart)
            rows_returned += 1

            if n is not None and rows_returned >= n:
                break

        cursor.close()
        conn.close()
        return self.carts

    def get_domain(self):
        """
        Populate the collection with domain (site-wide curated) gene carts.

        Returns:
            list: The populated list of GeneCart objects.
        """
        conn = Connection()
        cursor = conn.get_cursor(use_dict=True)

        qry = """
              SELECT gc.id, gc.user_id, gc.organism_id, gc.gctype, gc.label, gc.ldesc, gc.share_id,
                     gc.is_public, gc.is_domain, gc.date_added, f.id as folder_id, f.parent_id,
                     f.label as folder_label
                FROM gene_cart gc
                     LEFT JOIN folder_member fm ON fm.item_id=gc.id
                     LEFT JOIN folder f ON f.id=fm.folder_id
               WHERE gc.is_domain = 1
                 AND (fm.item_type = 'genecart' or fm.item_type is NULL)
            ORDER BY gc.label
        """
        cursor.execute(qry)

        rows = cursor.fetchall()
        if not rows:
            cursor.close()
            conn.close()
            # No carts found, return empty list
            self.carts = []
            return self.carts

        for row in rows:
            cart = self._row_to_cart_object(row)

            if self.include_genes:
                cart.get_genes()
            else:
                cart.get_gene_counts()

            self.carts.append(cart)

        cursor.close()
        conn.close()
        return self.carts

    def get_public(self):
        """
        Populate the collection with public gene carts.

        Returns:
            list: The populated list of GeneCart objects.
        """
        conn = Connection()
        cursor = conn.get_cursor(use_dict=True)

        qry = """
              SELECT gc.id, gc.user_id, gc.organism_id, gc.gctype, gc.label, gc.ldesc, gc.share_id,
                     gc.is_public, gc.is_domain, gc.date_added, f.id as folder_id, f.parent_id,
                     f.label as folder_label
                FROM gene_cart gc
                     LEFT JOIN folder_member fm ON fm.item_id=gc.id
                     LEFT JOIN folder f ON f.id=fm.folder_id
               WHERE gc.is_public = 1
                 AND (fm.item_type = 'genecart' or fm.item_type is NULL)
            ORDER BY gc.label
        """
        cursor.execute(qry)

        rows = cursor.fetchall()

        if not rows:
            cursor.close()
            conn.close()
            # No carts found, return empty list
            self.carts = []
            return self.carts
        for row in rows:
            cart = self._row_to_cart_object(row)

            if self.include_genes:
                cart.get_genes()
            else:
                cart.get_gene_counts()

            self.carts.append(cart)

        cursor.close()
        conn.close()
        return self.carts


class LayoutMember:
    """
    A dataset placed in a layout, with grid positions for single- and multi-gene views.
    """
    def __init__(
        self,
        id=None,
        dataset_id=None,
        grid_position=None,
        mg_grid_position=None,
        start_col=None,
        mg_start_col=None,
        grid_width=None,
        mg_grid_width=None,
        start_row=None,
        mg_start_row=None,
        grid_height=None,
        mg_grid_height=None,
    ):
        self.id = id
        self.dataset_id = dataset_id
        self.grid_position = grid_position
        self.mg_grid_position = mg_grid_position
        self.start_col = start_col  # if not provided, fill into layout where it fits
        self.mg_start_col = mg_start_col
        self.grid_width = grid_width
        self.mg_grid_width = mg_grid_width
        self.start_row = start_row  # if not provided, fill into layout where it fits
        self.mg_start_row = mg_start_row
        self.grid_height = grid_height
        self.mg_grid_height = mg_grid_height

    def __repr__(self):
        return json.dumps(self.__dict__)

    def remove(self):
        """
        Deletes the current layout member from the database
        """
        conn = Connection()
        cursor = conn.get_cursor()

        qry = """
              DELETE FROM layout_members
              WHERE id = %s
        """
        cursor.execute(qry, (self.id,))

        cursor.close()
        conn.commit()
        conn.close()

    def save(self, layout=None):
        """
        Will perform a save or an update depending on whether the ID attribute is
        defined.  If ID is already present, it's assumed to be an existing row which
        needs to be updated.
        """
        if layout is None:
            raise Exception(
                "You must pass a layout member object to save a layout member"
            )

        conn = Connection()
        cursor = conn.get_cursor()

        if self.id is None:
            lm_insert_qry = """
            INSERT INTO layout_members (layout_id, dataset_id, grid_position, mg_grid_position, start_col, mg_start_col, grid_width, mg_grid_width, start_row, mg_start_row, grid_height, mg_grid_height)
            VALUES (%s, %s, %s, %s, %s, %s, %s, %s, %s, %s, %s, %s)
            """
            cursor.execute(
                lm_insert_qry,
                (
                    layout.id,
                    self.dataset_id,
                    self.grid_position,
                    self.mg_grid_position,
                    self.start_col,
                    self.mg_start_col,
                    self.grid_width,
                    self.mg_grid_width,
                    self.start_row,
                    self.mg_start_row,
                    self.grid_height,
                    self.mg_grid_height,
                ),
            )
            self.id = cursor.lastrowid
        else:
            # ID already populated
            # Update Layout properties, delete existing members, add current ones
            lm_update_qry = """
            UPDATE layout_members
            SET dataset_id = %s, grid_position = %s, mg_grid_position = %s, start_col = %s, mg_start_col = %s, grid_width = %s, mg_grid_width = %s, start_row = %s, mg_start_row = %s, grid_height = %s, mg_grid_height = %s
            WHERE id = %s and layout_id = %s
            """
            cursor.execute(
                lm_update_qry,
                (
                    self.dataset_id,
                    self.grid_position,
                    self.mg_grid_position,
                    self.start_col,
                    self.mg_start_col,
                    self.grid_width,
                    self.mg_grid_width,
                    self.start_row,
                    self.mg_start_row,
                    self.grid_height,
                    self.mg_grid_height,
                    self.id,
                    layout.id,
                ),
            )

        cursor.close()
        conn.commit()
        conn.close()


class LayoutDisplay:
    """
    A dataset display placed in a layout grid.
    """
    def __init__(
        self,
        id=None,
        display_id=None,
        grid_position=None,
        start_col=None,
        grid_width=None,
        start_row=None,
        grid_height=None,
    ):
        self.id = id
        self.display_id = display_id
        self.dataset_id = None
        self.is_multigene = None  # True if multi, False if single
        self.grid_position = grid_position
        self.start_col = start_col  # if not provided, fill into layout where it fits
        self.grid_width = grid_width
        self.start_row = start_row  # if not provided, fill into layout where it fits
        self.grid_height = grid_height

    def __repr__(self):
        return json.dumps(self.__dict__)

    def remove(self):
        """
        Deletes the current layout member from the database
        """
        conn = Connection()
        cursor = conn.get_cursor()

        qry = """
              DELETE FROM layout_displays
              WHERE id = %s
        """
        cursor.execute(qry, (self.id,))

        cursor.close()
        conn.commit()
        conn.close()

    def get_dataset_id(self):
        """
        Look up the dataset ID for this display and store it in self.dataset_id.
        """
        conn = Connection()
        cursor = conn.get_cursor()

        qry = "SELECT dataset_id FROM dataset_display WHERE id = %s"
        cursor.execute(qry, (self.display_id,))

        row = cursor.fetchone()
        if row:
            (dataset_id,) = row
            self.dataset_id = dataset_id

        cursor.close()
        conn.close()

    def get_is_multigene(self):
        """
        Set self.is_multigene based on the plot type of this display.

        Set to None if the display is not found.
        """
        qry = """
            SELECT plot_type from dataset_display WHERE id = %s
            """
        conn = Connection()
        cursor = conn.get_cursor()
        cursor.execute(qry, (self.display_id,))
        result = cursor.fetchone()
        if result is not None:
            (plot_type,) = result

            self.is_multigene = plot_types.is_multigene(plot_type)
        else:
            self.is_multigene = None

        cursor.close()
        conn.close()

    def save(self, layout=None):
        """
        Will perform a save or an update depending on whether the ID attribute is
        defined.  If ID is already present, it's assumed to be an existing row which
        needs to be updated.
        """
        if layout is None:
            raise Exception(
                "You must pass a layout member object to save a layout member"
            )

        conn = Connection()
        cursor = conn.get_cursor()

        if self.id is None:
            lm_insert_qry = """
            INSERT INTO layout_displays (layout_id, display_id, grid_position, start_col, grid_width, start_row, grid_height)
            VALUES (%s, %s, %s, %s, %s, %s, %s)
            """
            cursor.execute(
                lm_insert_qry,
                (
                    layout.id,
                    self.display_id,
                    self.grid_position,
                    self.start_col,
                    self.grid_width,
                    self.start_row,
                    self.grid_height,
                ),
            )
            self.id = cursor.lastrowid
        else:
            # ID already populated
            # Update Layout properties, delete existing members, add current ones
            lm_update_qry = """
            UPDATE layout_displays
            SET display_id = %s, grid_position = %s, start_col = %s, grid_width = %s, start_row = %s, grid_height = %s
            WHERE id = %s and layout_id = %s
            """
            cursor.execute(
                lm_update_qry,
                (
                    self.display_id,
                    self.grid_position,
                    self.start_col,
                    self.grid_width,
                    self.start_row,
                    self.grid_height,
                    self.id,
                    layout.id,
                ),
            )

        cursor.close()
        conn.commit()
        conn.close()


class User:
    """
    Important note.  Because 'pass' is a reserved word in Python this field differs from the database
    table column name.
    """

    def __init__(
        self,
        id=None,
        user_name=None,
        email=None,
        institution=None,
        password=None,
        updates_wanted=None,
        is_admin=None,
        default_org_id=None,
        is_curator=None,
        help_id=None,
        layout_share_id=None,
        colorblind_mode=None,
    ):
        self.id = id
        self.user_name = user_name
        self.email = email
        self.institution = institution
        self.password = password
        self.colorblind_mode = colorblind_mode
        self.updates_wanted = updates_wanted
        self.is_admin = is_admin
        self.default_org_id = default_org_id
        self.help_id = help_id
        self.layout_share_id = layout_share_id

        # This is a DatasetCollection and is NOT guaranteed to be all the user's datasets
        #  It depends on the options passed when calling self.datasets()
        self._datasets = None

        # This is a list of Layout objects
        self._layouts = None

        # Flag to determine if the user has super-curator privileges
        self.is_curator = is_curator if is_curator is not None else False

    def __repr__(self):
        return json.dumps(self.__dict__)

    def datasets(self, has_h5ad=None, types=None):
        """
        Return the user's owned datasets as a DatasetCollection, loading them on first call.

        Args:
            has_h5ad (int): If given, only include datasets with this has_h5ad value.
            types (list): If given, only keep datasets of these types.

        Returns:
            DatasetCollection: The user's cached dataset collection.
        """
        # populate it if we haven't already
        if self._datasets is None:
            self._datasets = DatasetCollection()
            self._datasets.get_owned_by_user(has_h5ad=has_h5ad, user=self, types=types)

        return self._datasets
