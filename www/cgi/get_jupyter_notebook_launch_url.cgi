#!/opt/bin/python3

"""
Generate a JupyterHub launch URL for a given dataset and language.

Accepts:
  - session_id: The user's session ID for authentication
  - share_id: The dataset share ID
  - language: The notebook language ('python' or 'r')

Returns JSON with:
  - url: The full JupyterHub launch URL
  - error: Any error message (if applicable)
"""

import cgi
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
    # Parse form data
    form = cgi.FieldStorage()
    share_id = form.getfirst("share_id", "").strip()
    language = form.getfirst("language", "python").strip().lower()
    session_id = form.getfirst("session_id", "").strip()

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

    env_vars = get_hub_env()

    # Get the secret
    secret = get_launch_secret(env_vars)
    if not secret:
        print_json({"error": "Could not load JupyterHub secret from .env"}, status="500 Internal Server Error")
        return

    # Look up the dataset
    try:
        dataset = geardb.get_dataset_by_share_id(share_id)
        if not dataset:
            print_json({"error": f"Dataset with share_id '{share_id}' not found"}, status="404 Not Found")
            return

        host_datasets_root = get_datasets_root(env_vars)
        file_path = os.path.join(host_datasets_root, dataset.id + ".h5ad")

    except Exception as e:
        print_json({"error": f"Error looking up dataset: {str(e)}"}, status="500 Internal Server Error")
        return

    # Try to get the current user from session_id
    user = geardb.get_user_from_session_id(session_id)
    if not user:
        print_json({"error": "Invalid user session_id"}, status="401 Unauthorized")
        return

    try:
        # Create the serializer
        s = URLSafeTimedSerializer(secret, salt="gear-launch")

        # Create the payload
        server_name = f"ds-{dataset.id}-{language}"
        payload = {
            "user_id": f'{user.id}',
            "datasets": [file_path],
            "selected_dataset": file_path,
            "notebook_env": language,
            "server_name": server_name,
        }

        # Generate the token
        token = s.dumps(payload)

        # Build the URL
        hub_base = get_hub_base_url(env_vars).rstrip('/')
        starter_notebook_path = f"/user/{user.id}/{server_name}/lab/tree/gear_starters/{language}_notebook_template.ipynb"
        spawn_query = urlencode({"next": starter_notebook_path})
        next_url = f"/hub/spawn/{user.id}/{server_name}?{spawn_query}"
        launch_url = f"{hub_base}/hub/gear-login?{urlencode({'launch_token': token, 'next': next_url})}"

        print_json({"url": launch_url, "success": 1})

    except Exception as e:
        print_json({"error": f"Error generating launch token: {str(e)}"}, status="500 Internal Server Error")
        return


if __name__ == '__main__':
    main()
