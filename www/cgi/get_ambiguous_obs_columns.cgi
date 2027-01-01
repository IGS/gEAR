#!/opt/bin/python3

"""
Used by the expression uploader's "Review column types" step, which also shows any
sample metadata warnings (missing columns, unknown ontology terms).

Returns the obs columns flagged as possibly-mislabeled numeric/categorical,
as already written into metadata.json by the anndata/spatial processor when
the dataset finished converting. No H5AD/Zarr file is opened here at all --
that scan already happened once during processing, so this is just a fast
metadata.json read to populate the review dropdowns.

Reads: ../uploads/files/<session_id>/<share_uid>/metadata.json
"""

import cgi
import json
import os
import sys
from pathlib import Path

lib_path = os.path.abspath(os.path.join('..', '..', 'lib'))
sys.path.append(lib_path)
import geardb
from gear.utils.obs import MAX_CATEGORIES
from werkzeug.utils import secure_filename

user_upload_file_base = '../uploads/files'


def main():
    print('Content-Type: application/json\n\n')

    form = cgi.FieldStorage()
    session_id = secure_filename(form.getfirst('session_id', ''))
    share_uid = secure_filename(form.getfirst('share_uid', ''))

    result = {'success': 0, 'message': '', 'questionable_columns': {}, 'reviewed': False,
              'sample_metadata_warnings': [], 'ontology_terms': {}}

    if not session_id or not share_uid:
        result['message'] = 'session_id and share_uid are required.'
        print(json.dumps(result))
        return

    user = geardb.get_user_from_session_id(session_id)
    if not user:
        result['message'] = 'Invalid session_id.'
        print(json.dumps(result))
        return

    uploads_base = Path(user_upload_file_base).resolve()
    metadata_file = (uploads_base / session_id / share_uid / 'metadata.json').resolve()
    if not metadata_file.is_relative_to(uploads_base):
        result['message'] = 'Invalid session_id or share_uid.'
        print(json.dumps(result))
        return

    if not metadata_file.is_file():
        result['message'] = 'No metadata JSON file found for this dataset.'
        print(json.dumps(result))
        return

    try:
        with open(metadata_file, 'r') as f:
            metadata = json.load(f)
    except (json.JSONDecodeError, IOError) as e:
        result['message'] = f'Error reading metadata: {e}'
        print(json.dumps(result))
        return

    result['success'] = 1
    result['questionable_columns'] = metadata.get('questionable_obs_columns', {})
    result['reviewed'] = metadata.get('obs_dtype_reviewed', False)
    # Written alongside by gear.ontology.annotate_upload_obs during processing
    result['sample_metadata_warnings'] = metadata.get('sample_metadata_warnings', [])
    result['ontology_terms'] = metadata.get('ontology_terms', {})
    # Columns the user can choose as the dataset's primary variable, and the choice so far (#435)
    result['primary_variable_candidates'] = metadata.get('primary_variable_candidates', {})
    result['primary_variable'] = metadata.get('primary_variable')
    result['primary_variable_reviewed'] = metadata.get('primary_variable_reviewed', False)
    # The most values a primary variable can have; flagged columns marked categorical are only
    # offered within it (columns named like "cluster" are flagged even with more values)
    result['primary_variable_max_values'] = MAX_CATEGORIES
    # How the genes were matched to Ensembl IDs, when the processor had to (#1420); None otherwise
    result['gene_mapping'] = metadata.get('gene_mapping')
    print(json.dumps(result))


if __name__ == '__main__':
    main()
