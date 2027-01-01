#!/opt/bin/python3

"""
Suggests devices (instruments) for the uploader's metadata form, so users can pick one by name
instead of looking up its OBI term ID (see lib/gear/device_search.py). The form loads them once and
the browser filters them as the user types.

Optional parameter: session_id (without it, only devices of public datasets come first)

Returns: {"success": 1,
          "devices": [{"id": "OBI:0002630", "label": "Illumina NovaSeq 6000", "source": "gear"}, ...]}
"source" is "gear" for devices other datasets use (listed first, most used first), or "obi" for the
other devices in OBI (by name).
"""

import cgi
import json
import os
import sys

lib_path = os.path.abspath(os.path.join('..', '..', 'lib'))
sys.path.append(lib_path)
import geardb
from gear.device_search import device_suggestions


def main():
    print('Content-Type: application/json\n\n')
    form = cgi.FieldStorage()
    session_id = form.getfirst('session_id')

    user = geardb.get_user_from_session_id(session_id) if session_id else None

    cnx = geardb.Connection()
    cursor = cnx.get_cursor()
    try:
        devices = device_suggestions(cursor, user.id if user else None)
    finally:
        cursor.close()
        cnx.close()

    print(json.dumps({'success': 1, 'devices': devices}))


if __name__ == '__main__':
    main()
