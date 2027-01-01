#!/opt/bin/python3

"""
Returns the experimental methods already given for datasets, so the uploader's metadata form can
suggest them and the same kit or protocol is spelled one way.

Values come from public datasets and from the user's own datasets, most used first. Long values
(a pasted description of the method rather than a kit or protocol name) aren't suggested.

Optional parameter: session_id (without it, only public datasets are used)

Returns: {"success": 1,
          "methods": {"library_cons_method": ["Nextera XT (Illumina)", ...],
                      "rna_extraction_method": [...],
                      "microarray_hybridization_protocol": [...]}}
"""

import cgi
import json
import os
import sys

lib_path = os.path.abspath(os.path.join('..', '..', 'lib'))
sys.path.append(lib_path)
import geardb

# The dataset columns of the free-text method fields (names fixed here, so safe to put in the SQL)
METHOD_FIELDS = ("library_cons_method", "rna_extraction_method", "microarray_hybridization_protocol")

# Longer values are method descriptions, which would make unreadable suggestions
MAX_SUGGESTION_LENGTH = 200
MAX_SUGGESTIONS = 100


def method_suggestions(cursor, field: str, owner_id: int) -> list[str]:
    # GROUP BY ignores case and accents (column collation), so such variants come back as one value
    cursor.execute(f"""
        SELECT {field}, COUNT(*) AS dataset_count
          FROM dataset
         WHERE {field} IS NOT NULL AND TRIM({field}) != ''
           AND CHAR_LENGTH({field}) <= %s
           AND marked_for_removal = 0
           AND (is_public = 1 OR owner_id = %s)
         GROUP BY {field}
         ORDER BY dataset_count DESC, {field}
         LIMIT %s
    """, (MAX_SUGGESTION_LENGTH, owner_id, MAX_SUGGESTIONS))
    return [value for value, _count in cursor.fetchall()]


def main():
    print('Content-Type: application/json\n\n')
    form = cgi.FieldStorage()
    session_id = form.getfirst('session_id')

    user = geardb.get_user_from_session_id(session_id) if session_id else None
    owner_id = user.id if user else -1

    cnx = geardb.Connection()
    cursor = cnx.get_cursor()
    try:
        methods = {field: method_suggestions(cursor, field, owner_id) for field in METHOD_FIELDS}
    finally:
        cursor.close()
        cnx.close()

    print(json.dumps({'success': 1, 'methods': methods}))


if __name__ == '__main__':
    main()
