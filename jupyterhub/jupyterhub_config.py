## if you change this:
#   docker compose down
#   docker compose up -d
## Can check logs with:
#   docker logs -f gear-jupyterhu

import json
import os
import sys
import shutil
import re
sys.path.insert(0, "/srv/jupyterhub")

from dockerspawner import DockerSpawner
from tornado import web

from gear_auth import current_grants, validate_grant

# Per-notebook limits from .env (empty/unset falls back to these defaults)
HOST_SPAWNER_CPU_LIMIT = os.environ.get("HOST_SPAWNER_CPU_LIMIT") or "1"
HOST_SPAWNER_MEM_LIMIT = os.environ.get("HOST_SPAWNER_MEM_LIMIT") or "4G"
HOST_JUPYTERHUB_ROOT = os.environ["HOST_JUPYTERHUB_ROOT"]

# HOST_* paths are for Docker bind-mount sources
HOST_USERHOMES_ROOT = os.path.join(HOST_JUPYTERHUB_ROOT, "userhomes")
HOST_DATASETS_ROOT = os.environ["HOST_DATASETS_ROOT"]

# HUB_* paths are filesystem paths visible inside the Hub container
HUB_USERHOMES_ROOT = "/srv/jupyterhub/userhomes"
HUB_NOTEBOOKS_ROOT = "/srv/jupyterhub/notebooks"

NOTEBOOK_UID = 1000
NOTEBOOK_GID = 100

c = get_config()

# -----------------------------------------------------------------------------
# Core Hub settings
# -----------------------------------------------------------------------------

c.JupyterHub.bind_url = "http://:8000"
c.JupyterHub.hub_ip = "0.0.0.0"

# Persist Hub db inside /data (mounted from ./state/hub-data)
c.JupyterHub.db_url = "sqlite:////data/jupyterhub.sqlite"

# Required for encrypted auth_state storage
c.Authenticator.enable_auth_state = True

# gEAR decides who is allowed and the launch token proves that
c.Authenticator.allow_all = True

# When served publicly over HTTPS (behind Apache), only send cookies over HTTPS.
# This must be set here at config load time; setting it later (e.g. in a spawn
# hook) has no effect.
HUB_PUBLIC_BASE_URL = os.environ.get("HUB_PUBLIC_BASE_URL", "").strip('"')

if HUB_PUBLIC_BASE_URL.startswith("https://"):
    c.JupyterHub.cookie_options = {"secure": True}
    c.JupyterHub.trusted_downstream_ips = ["127.0.0.1"]

# Use the custom launch-token authenticator
c.JupyterHub.authenticator_class = "gear_auth.GearLaunchTokenAuthenticator"
c.JupyterHub.allow_named_servers = True

# -----------------------------------------------------------------------------
# DockerSpawner settings
# -----------------------------------------------------------------------------

c.JupyterHub.spawner_class = DockerSpawner
c.DockerSpawner.cmd = ["start-singleuser.py"]

# Remove containers when they stop
c.DockerSpawner.remove = True

# Use local Docker default bridge network unless you later define another one
c.DockerSpawner.network_name = "jupyterhub_default"
c.DockerSpawner.use_internal_ip = True

# Directory inside spawned notebook containers
c.DockerSpawner.notebook_dir = "/home/jovyan"

# Default image (is currently overridden in pre_spawn_hook based on launch token)
#c.DockerSpawner.image = "gear-notebook:r"

# Persistent home directories on host
# Host path is relative to where the Hub container sees it:
# ./userhomes is mounted into the Hub container at /srv/jupyterhub/userhomes
#c.DockerSpawner.volumes = {}

# Run notebooks as a non-root user where possible
c.DockerSpawner.environment = {
    "CHOWN_HOME": "yes",
    "CHOWN_HOME_OPTS": "-R",
}

# Default resource limits
c.Spawner.cpu_limit = float(HOST_SPAWNER_CPU_LIMIT)
c.Spawner.mem_limit = HOST_SPAWNER_MEM_LIMIT

# -----------------------------------------------------------------------------
# Spawn hook: mount only authorized datasets
# -----------------------------------------------------------------------------

CATALOG_PATH = os.path.join(HUB_NOTEBOOKS_ROOT, "catalog.json")
CATALOG_ID_PATTERN = re.compile(r"[a-z0-9_]+")


def copy_catalog_notebooks(user_home_hub: str, log):
    """Copy every curated notebook in catalog.json into ~/gear_notebooks/<language>/<id>.ipynb.

    Files the user already has are left alone, so their edits are kept. To get
    the latest version of a curated notebook, a user can delete or rename their
    copy and relaunch.
    """
    with open(CATALOG_PATH) as f:
        catalog = json.load(f).get("notebooks", [])

    notebooks_root = os.path.join(user_home_hub, "gear_notebooks")
    notebooks_real = os.path.realpath(HUB_NOTEBOOKS_ROOT)

    for entry in catalog:
        language = entry.get("language")
        notebook_id = entry.get("id", "")
        source = os.path.realpath(os.path.join(HUB_NOTEBOOKS_ROOT, entry.get("file", "")))

        if language not in ("python", "r") or not CATALOG_ID_PATTERN.fullmatch(notebook_id):
            log.warning("Skipping invalid catalog entry: %r", entry)
            continue
        if not source.startswith(notebooks_real + os.sep) or not os.path.isfile(source):
            log.warning("Catalog notebook file not found: %s", source)
            continue

        language_dir = os.path.join(notebooks_root, language)
        destination = os.path.join(language_dir, f"{notebook_id}.ipynb")

        # This runs as root in a directory the user controls; never follow
        # symlinks they may have placed there.
        if any(os.path.islink(p) for p in (notebooks_root, language_dir, destination)):
            log.warning("Not copying catalog notebook through a symlink: %s", destination)
            continue

        for directory in (notebooks_root, language_dir):
            if not os.path.isdir(directory):
                os.makedirs(directory)
                os.chown(directory, NOTEBOOK_UID, NOTEBOOK_GID)

        if not os.path.lexists(destination):
            shutil.copy2(source, destination)
            os.chown(destination, NOTEBOOK_UID, NOTEBOOK_GID)


class GearSpawnError(web.HTTPError):
    """A spawn failure whose message JupyterHub shows to the user as-is.

    JupyterHub replaces other exceptions with a generic "Unhandled error".
    """

    def __init__(self, message, status_code=403):
        super().__init__(status_code, message)
        self.jupyterhub_message = message


async def gear_pre_spawn_hook(spawner: DockerSpawner):
    # Only start servers that a signed gEAR launch token authorized, with
    # exactly the datasets it listed (see gear_auth.py)
    auth_state = await spawner.user.get_auth_state() or {}
    server_name = spawner.name or ""
    grant = current_grants(auth_state.get("gear_servers")).get(server_name)

    if grant is None:
        raise GearSpawnError("This notebook wasn't opened from gEAR, or its link has expired. "
                           "Open it again from the dataset's menu in gEAR.")
    problem = validate_grant(server_name, grant)
    if problem:
        raise GearSpawnError(f"Invalid notebook authorization ({problem}). Open the notebook again from gEAR.")

    spawner.image = "gear-notebook:r" if grant["language"] == "r" else "gear-notebook:py"

    username = spawner.user.name

    # Host path: used by Docker bind mounts
    user_home_host = os.path.join(HOST_USERHOMES_ROOT, username)

    # Hub-container path: used by os.makedirs / copy / chown
    user_home_hub = os.path.join(HUB_USERHOMES_ROOT, username)

    os.makedirs(user_home_hub, exist_ok=True)
    os.chown(user_home_hub, NOTEBOOK_UID, NOTEBOOK_GID)

    volumes = {
        user_home_host: {
            "bind": "/home/jovyan",
            "mode": "rw",
        }
    }

    copy_catalog_notebooks(user_home_hub, spawner.log)

    # Mount each dataset read-only at /data/<id>.h5ad. The first one is the
    # dataset the notebook was opened from.
    manifest = []
    for position, entry in enumerate(grant["datasets"]):
        filename = f"{entry['id']}.h5ad"
        host_path = os.path.join(HOST_DATASETS_ROOT, filename)
        if not os.path.isfile(host_path):
            raise GearSpawnError(f"Dataset file not found: {host_path}", status_code=404)

        volumes[host_path] = {"bind": f"/data/{filename}", "mode": "ro"}
        manifest.append({
            "id": entry["id"],
            "file": filename,
            "title": entry.get("title", ""),
            "organism": entry.get("organism", ""),
            "dtype": entry.get("dtype", ""),
            "primary": position == 0,
        })

    spawner.volumes = volumes

    # Describe the datasets to the notebooks (read by gear_data in the images)
    env = dict(spawner.environment or {})
    env["GEAR_SELECTED_DATASET"] = manifest[0]["file"]
    env["GEAR_DATASET_FILES"] = ":".join(entry["file"] for entry in manifest)
    env["GEAR_DATASETS"] = json.dumps(manifest)
    # Results folder name: the dataset ID, plus the set's hash for multi-dataset servers
    env["GEAR_RESULTS_NAME"] = server_name[len("ds-"):-len("-" + grant["language"])]
    env["GEAR_USERNAME"] = spawner.user.name
    spawner.environment = env

c.Spawner.pre_spawn_hook = gear_pre_spawn_hook

# -----------------------------------------------------------------------------
# Idle culler
# -----------------------------------------------------------------------------

c.JupyterHub.services = [
    {
        "name": "cull-idle",
        "admin": True,
        "command": [
            "python",
            "-m",
            "jupyterhub_idle_culler",
            "--timeout=3600",
            "--cull-every=300",
        ],
    }
]
