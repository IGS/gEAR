#!/opt/bin/python3

"""
Returns platform content statistics for the analytics dashboard:
- Storage used and average dataset size (in GB)
- Dataset counts (total, public/private, shared, by type, by date added)
- User, organism, gene list and layout counts
"""

import json
import os
import sys
import traceback

lib_path = os.path.abspath(os.path.join('..', '..', 'lib'))
sys.path.append(lib_path)

import geardb

BYTES_PER_GB = 1024 ** 3

DATASET_DIRS = ['datasets', 'datasets_uploaded', 'datasets_epigenetic']

# Several dtypes can share a label. Unlisted dtypes are shown as is.
DTYPE_LABELS = {
    'single-cell-rnaseq': 'Single-cell RNA-seq',
    'scRNA-seq': 'Single-cell RNA-seq',
    'sc-rna-seq': 'Single-cell RNA-seq',
    'singlecell-h5ad': 'Single-cell RNA-seq',
    'single-nucleus-rnaseq': 'Single-nucleus RNA-seq',
    'bulk-rnaseq': 'Bulk RNA-seq',
    'microarray': 'Microarray',
    'spatial': 'Spatial',
    'spatial-h5ad': 'Spatial',
    'gosling': 'Epigenome',
    'atac-seq': 'ATAC-seq',
    'chip-seq': 'ChIP-seq',
    'svg-expression': 'SVG expression'
}


def get_directory_size(path):
    """Return the total size of a directory in GB (0 if it doesn't exist)."""
    total_size = 0
    for dirpath, _, filenames in os.walk(path):
        for filename in filenames:
            try:
                total_size += os.path.getsize(os.path.join(dirpath, filename))
            except OSError:
                # File was removed or is unreadable
                pass
    return total_size / BYTES_PER_GB


def get_count(cursor, query):
    """Return the single value selected by a COUNT or SUM query (0 if NULL)."""
    cursor.execute(query)
    return cursor.fetchone()[0] or 0


def get_analytics(cursor):
    """Gather all statistics into the structure the dashboard expects."""
    public_count = get_count(cursor, "SELECT COUNT(*) FROM dataset WHERE marked_for_removal = 0 AND is_public = 1")
    dataset_count = get_count(cursor, "SELECT COUNT(*) FROM dataset WHERE marked_for_removal = 0")

    cursor.execute("""
        SELECT dtype, COUNT(*)
        FROM dataset
        WHERE marked_for_removal = 0
        GROUP BY dtype
        ORDER BY COUNT(*) DESC
    """)
    by_type = {}
    for dtype, count in cursor.fetchall():
        label = DTYPE_LABELS.get(dtype, dtype or 'Other')
        by_type.setdefault(label, {'count': 0})['count'] += count

    cursor.execute("""
        SELECT DATE(date_added), COUNT(*)
        FROM dataset
        WHERE marked_for_removal = 0 AND date_added IS NOT NULL
        GROUP BY DATE(date_added)
    """)
    dates_added = {date.isoformat(): count for date, count in cursor.fetchall() if date}

    datasets_size = sum(get_directory_size(os.path.abspath(os.path.join('..', name))) for name in DATASET_DIRS)
    database_size = float(get_count(cursor, """
        SELECT SUM(data_length + index_length)
        FROM information_schema.tables
        WHERE table_schema = DATABASE()
    """)) / BYTES_PER_GB

    return {
        'overview': {
            'totalSize': round(datasets_size + database_size, 2),
            'numberOfDatasets': dataset_count,
            'averageDatasetSize': round(datasets_size / max(dataset_count, 1), 4),
            'publicDatasets': public_count,
            'privateDatasets': dataset_count - public_count
        },
        'byType': by_type,
        'statistics': {
            'totalOrganisms': get_count(cursor, "SELECT COUNT(DISTINCT organism_id) FROM dataset WHERE marked_for_removal = 0"),
            'registeredUsers': get_count(cursor, "SELECT COUNT(*) FROM guser"),
            'sharedDatasets': get_count(cursor, "SELECT COUNT(DISTINCT dataset_id) FROM dataset_shares"),
            'totalShares': get_count(cursor, "SELECT COUNT(*) FROM dataset_shares"),
            'geneLists': get_count(cursor, "SELECT COUNT(*) FROM gene_cart"),
            'layouts': get_count(cursor, "SELECT COUNT(*) FROM layout"),
            'datesAdded': dates_added
        }
    }


def main():
    print('Content-Type: application/json\n\n')

    try:
        cnx = geardb.Connection()
        cursor = cnx.get_cursor()
        result = get_analytics(cursor)
        cursor.close()
        cnx.close()
    except Exception:
        traceback.print_exc()
        result = {'error': 'Failed to gather platform statistics'}

    print(json.dumps(result))


if __name__ == '__main__':
    main()
