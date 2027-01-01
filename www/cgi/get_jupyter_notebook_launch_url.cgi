#!/opt/bin/python3

"""
Generate a JupyterHub launch URL for a dataset (plus any others the user
added) and a curated notebook.

Accepts:
  - session_id: The user's session ID for authentication
  - share_id: The dataset share ID
  - language: The notebook language ('python' or 'r')
  - notebook_id: Optional id of a curated notebook from
    jupyterhub/notebooks/catalog.json (default: getting_started)
  - extra_share_ids: Optional comma-separated share IDs of other datasets to
    include (at most 9, for 10 datasets in all)

Returns JSON with:
  - url: The full JupyterHub launch URL
  - error: Any error message (if applicable)

Refuses every request when notebooks are turned off in gear.ini
([jupyterhub] enabled = 0).
"""

import cgi
import hashlib
import json
import os
import sys
from pathlib import Path
from urllib.parse import urlencode
from dotenv import dotenv_values
from itsdangerous import URLSafeTimedSerializer

# Add lib path
lib_path = os.path.abspath(os.path.join('..', '..', 'lib'))
sys.path.append(lib_path)
import geardb
from gear.notebooks import notebooks_enabled

# Most datasets one notebook may include (the hub enforces the same limit)
MAX_DATASETS = 10


def print_json(obj, status=None):
    """Output JSON response."""
    if status:
        print(f"Status: {status}")
    print("Content-Type: application/json; charset=utf-8\n")
    print(json.dumps(obj))


def load_env_file(env_path):
    """Load environment variables from .env file."""
    if not os.path.exists(env_path):
        return None
    return dotenv_values(env_path)


def load_notebook_catalog():
    """Load the curated notebook list from jupyterhub/notebooks/catalog.json."""
    catalog_path = os.path.abspath(os.path.join('..', '..', 'jupyterhub', 'notebooks', 'catalog.json'))
    with open(catalog_path) as f:
        return json.load(f).get("notebooks", [])


def get_hub_env():
    """Load the JupyterHub .env file (empty dict if missing)."""
    jupyter_root = os.path.abspath(os.path.join('..', '..', 'jupyterhub'))
    env_file = os.path.join(jupyter_root, '.env')
    return load_env_file(env_file) or {}


def get_hub_base_url(env_vars):
    """Get the JupyterHub base URL from .env or default."""
    if env_vars.get('HUB_PUBLIC_BASE_URL'):
        return env_vars['HUB_PUBLIC_BASE_URL'].strip('"')

    # Default fallback
    return "http://localhost:8000"


def get_launch_secret(env_vars):
    """Get the GEAR_LAUNCH_SECRET from .env file."""
    if env_vars.get('GEAR_LAUNCH_SECRET'):
        return env_vars['GEAR_LAUNCH_SECRET'].strip('"')

    return None


def get_datasets_root(env_vars):
    """Get HOST_DATASETS_ROOT, matching what the hub mounts.

    The .env file is the source of truth (docker compose reads the same file),
    then the process environment, then the historical default.
    """
    if env_vars.get('HOST_DATASETS_ROOT'):
        return env_vars['HOST_DATASETS_ROOT'].strip('"')

    return os.environ.get("HOST_DATASETS_ROOT", "/var/www/datasets")


def main():
    if not notebooks_enabled():
        print_json({"error": "Jupyter notebooks are turned off on this portal"}, status="403 Forbidden")
        return

    # Parse form data
    form = cgi.FieldStorage()
    share_id = form.getfirst("share_id", "").strip()
    language = form.getfirst("language", "python").strip().lower()
    session_id = form.getfirst("session_id", "").strip()
    notebook_id = form.getfirst("notebook_id", "getting_started").strip()
    extra_share_ids = [s.strip() for s in form.getfirst("extra_share_ids", "").split(",") if s.strip()]

    # Validate inputs
    if not share_id:
        print_json({"error": "No share_id provided"}, status="400 Bad Request")
        return

    if language not in ["python", "r"]:
        print_json({"error": "Language must be 'python' or 'r'"}, status="400 Bad Request")
        return

    if not session_id:
        print_json({"error": "No user session_id provided"}, status="400 Bad Request")
        return

    # The opened dataset first, then any others the user added, without repeats
    share_ids = list(dict.fromkeys([share_id] + extra_share_ids))
    if len(share_ids) > MAX_DATASETS:
        print_json({"error": f"A notebook can include at most {MAX_DATASETS} datasets"}, status="400 Bad Request")
        return

    try:
        catalog = load_notebook_catalog()
    except Exception as e:
        print_json({"error": f"Could not load notebook catalog: {str(e)}"}, status="500 Internal Server Error")
        return

    notebook = next((nb for nb in catalog if nb.get("id") == notebook_id and nb.get("language") == language), None)
    if notebook is None:
        print_json({"error": f"Unknown {language} notebook '{notebook_id}'"}, status="400 Bad Request")
        return

    min_datasets = int(notebook.get("min_datasets", 1))
    if len(share_ids) < min_datasets:
        print_json({"error": f"'{notebook.get('title')}' needs at least {min_datasets} datasets"}, status="400 Bad Request")
        return

    # Check the user's gEAR session
    user = geardb.get_user_from_session_id(session_id)
    if not user:
        print_json({"error": "Invalid user session_id"}, status="401 Unauthorized")
        return

    env_vars = get_hub_env()

    # Get the secret
    secret = get_launch_secret(env_vars)
    if not secret:
        print_json({"error": "Could not load JupyterHub secret from .env"}, status="500 Internal Server Error")
        return

    # Look up each dataset. As elsewhere in gEAR, a dataset's share ID is what
    # lets a user view it. Each needs an .h5ad file to be mounted.
    host_datasets_root = get_datasets_root(env_vars)
    datasets = []
    try:
        for sid in share_ids:
            dataset = geardb.get_dataset_by_share_id(sid)
            if not dataset or dataset.marked_for_removal:
                print_json({"error": f"Dataset with share_id '{sid}' not found"}, status="404 Not Found")
                return

            if not os.path.isfile(os.path.join(host_datasets_root, dataset.id + ".h5ad")):
                print_json({"error": f"'{dataset.title}' has no data file that notebooks can open"}, status="400 Bad Request")
                return

            datasets.append({
                "id": dataset.id,
                "title": dataset.title or "",
                "organism": geardb.get_organism_label(dataset.organism_id),
                "dtype": dataset.dtype or "",
            })
    except Exception as e:
        print_json({"error": f"Error looking up dataset: {str(e)}"}, status="500 Internal Server Error")
        return

    try:
        # Each set of datasets gets its own notebook server, since a running
        # container's mounts can't change. A single dataset keeps the plain name.
        if len(datasets) == 1:
            server_name = f"ds-{datasets[0]['id']}-{language}"
        else:
            set_key = ",".join(sorted(d["id"] for d in datasets))
            set_hash = hashlib.sha256(set_key.encode()).hexdigest()[:8]
            server_name = f"ds-{datasets[0]['id']}-{set_hash}-{language}"

        # The hub only starts this server, with exactly these datasets, for
        # someone holding this signed token (see jupyterhub/gear_auth.py)
        payload = {
            "user_id": f'{user.id}',
            "server_name": server_name,
            "language": language,
            "datasets": datasets,
        }
        token = URLSafeTimedSerializer(secret, salt="gear-launch").dumps(payload)

        # Build the URL
        hub_base = get_hub_base_url(env_vars).rstrip('/')
        # The hub copies every catalog notebook to ~/gear_notebooks/<language>/<id>.ipynb
        notebook_path = f"/user/{user.id}/{server_name}/lab/tree/gear_notebooks/{language}/{notebook_id}.ipynb"
        spawn_query = urlencode({"next": notebook_path})
        next_url = f"/hub/spawn/{user.id}/{server_name}?{spawn_query}"
        launch_url = f"{hub_base}/hub/gear-login?{urlencode({'launch_token': token, 'next': next_url})}"

        print_json({"url": launch_url, "success": 1})

    except Exception as e:
        print_json({"error": f"Error generating launch token: {str(e)}"}, status="500 Internal Server Error")
        return


if __name__ == '__main__':
    main()
