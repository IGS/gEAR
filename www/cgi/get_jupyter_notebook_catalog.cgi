#!/opt/bin/python3

"""
Return the curated Jupyter notebooks users can open for a dataset.

The list comes from jupyterhub/notebooks/catalog.json. Takes no parameters.

Returns JSON with:
  - enabled: false when notebooks are turned off in gear.ini ([jupyterhub]
             enabled = 0); the list is then empty
  - notebooks: list of {id, language, title, summary, description,
               data_types, min_datasets, level, tags, tools}
  - error: Any error message (if applicable)
"""

import json
import os
import sys

lib_path = os.path.abspath(os.path.join('..', '..', 'lib'))
sys.path.append(lib_path)
from gear.notebooks import notebooks_enabled

PUBLIC_FIELDS = ["id", "language", "title", "summary", "description", "data_types", "min_datasets", "level", "tags", "tools"]


def print_json(obj, status=None):
    if status:
        print(f"Status: {status}")
    print("Content-Type: application/json; charset=utf-8\n")
    print(json.dumps(obj))


def main():
    if not notebooks_enabled():
        print_json({"enabled": False, "notebooks": []})
        return

    catalog_path = os.path.abspath(os.path.join('..', '..', 'jupyterhub', 'notebooks', 'catalog.json'))
    try:
        with open(catalog_path) as f:
            notebooks = json.load(f).get("notebooks", [])
    except Exception as e:
        print_json({"error": f"Could not load notebook catalog: {str(e)}"}, status="500 Internal Server Error")
        return

    print_json({"enabled": True, "notebooks": [{**{k: nb.get(k) for k in PUBLIC_FIELDS}, "min_datasets": int(nb.get("min_datasets", 1))} for nb in notebooks]})


if __name__ == '__main__':
    main()
