"""Log users in to the hub with signed launch tokens issued by gEAR.

gEAR's launch page (www/cgi/get_jupyter_notebook_launch_url.cgi) checks the
user's gEAR session and the datasets they chose, then signs a short-lived
token naming the user, one notebook server and the datasets that server may
mount. Logging in with that token records a "grant" for the server in the
user's (encrypted) auth state. The spawn hook in jupyterhub_config.py only
starts servers that have a grant, and mounts only the datasets in it, so a
user can't get other datasets by asking the hub for a different server name.
"""

import os
import re
import time
from typing import Any, Dict, Optional

from itsdangerous import URLSafeTimedSerializer, BadSignature, SignatureExpired
from jupyterhub.auth import Authenticator
from jupyterhub.handlers import BaseHandler
from tornado import web

# Most datasets one notebook server may mount (gEAR enforces the same limit)
MAX_DATASETS = 10

# How long a grant lets a user restart a stopped server without going through
# gEAR again (e.g. from the hub's home page), and how many grants to keep
GRANT_MAX_AGE_SECONDS = 7 * 24 * 3600
MAX_GRANTS = 100

LANGUAGES = ("python", "r")
DATASET_ID_PATTERN = re.compile(r"[a-zA-Z0-9-]{1,64}")
SERVER_NAME_PATTERN = re.compile(r"ds-[a-zA-Z0-9-]{1,100}-(python|r)")
METADATA_FIELDS = ("title", "organism", "dtype")


def validate_grant(server_name: Any, grant: Any) -> Optional[str]:
    """Return why a server grant is invalid, or None if it's fine."""
    if not isinstance(server_name, str) or not SERVER_NAME_PATTERN.fullmatch(server_name):
        return f"invalid server name {server_name!r}"
    if not isinstance(grant, dict):
        return "grant is not an object"
    language = grant.get("language")
    if language not in LANGUAGES or not server_name.endswith(f"-{language}"):
        return f"invalid language {language!r}"
    datasets = grant.get("datasets")
    if not isinstance(datasets, list) or not 1 <= len(datasets) <= MAX_DATASETS:
        return "datasets must be a list of 1 to %d entries" % MAX_DATASETS
    ids = []
    for entry in datasets:
        if not isinstance(entry, dict):
            return "dataset entry is not an object"
        dataset_id = entry.get("id")
        if not isinstance(dataset_id, str) or not DATASET_ID_PATTERN.fullmatch(dataset_id):
            return f"invalid dataset id {dataset_id!r}"
        if any(not isinstance(entry.get(field, ""), str) for field in METADATA_FIELDS):
            return f"invalid metadata for dataset {dataset_id}"
        ids.append(dataset_id)
    if len(set(ids)) != len(ids):
        return "duplicate dataset ids"
    if not server_name.startswith(f"ds-{ids[0]}-"):
        return "server name doesn't match the first dataset"
    return None


def current_grants(grants: Any) -> Dict[str, Any]:
    """Drop expired grants and keep only the most recent MAX_GRANTS."""
    if not isinstance(grants, dict):
        return {}
    cutoff = time.time() - GRANT_MAX_AGE_SECONDS
    fresh = {name: grant for name, grant in grants.items()
             if isinstance(grant, dict) and grant.get("granted_at", 0) >= cutoff}
    newest = sorted(fresh, key=lambda name: fresh[name]["granted_at"], reverse=True)[:MAX_GRANTS]
    return {name: fresh[name] for name in newest}


class GearLoginHandler(BaseHandler):
    async def get(self):
        user = await self.login_user()
        if user is None:
            raise web.HTTPError(403, "This notebook link is invalid or has expired. Open the notebook again from gEAR.")

        next_url = self.get_next_url(user)
        self.redirect(next_url)


class GearLaunchTokenAuthenticator(Authenticator):
    token_param_name = "launch_token"
    max_age_seconds = 3600
    auto_login = True

    def _serializer(self) -> URLSafeTimedSerializer:
        secret = os.environ.get("GEAR_LAUNCH_SECRET")
        if not secret:
            raise RuntimeError("GEAR_LAUNCH_SECRET is not set")
        return URLSafeTimedSerializer(secret, salt="gear-launch")

    def login_url(self, base_url):
        return base_url + "gear-login"

    def get_handlers(self, app):
        return [
            (r"/gear-login", GearLoginHandler),
        ]

    async def check_allowed(self, username, authentication=None):
        # gEAR decides who may launch; a valid signed token is the proof
        return True

    async def authenticate(self, handler, data=None) -> Optional[Dict[str, Any]]:
        token = handler.get_argument(self.token_param_name, default=None)
        if not token:
            self.log.warning("Login attempt without a launch token")
            return None

        try:
            payload = self._serializer().loads(token, max_age=self.max_age_seconds)
        except SignatureExpired:
            self.log.warning("Expired launch token")
            return None
        except BadSignature:
            self.log.warning("Launch token with a bad signature")
            return None

        if not isinstance(payload, dict):
            self.log.warning("Launch token payload is not an object")
            return None

        user_id = payload.get("user_id")
        server_name = payload.get("server_name")
        grant = {
            "language": payload.get("language"),
            "datasets": payload.get("datasets"),
            "granted_at": time.time(),
        }

        if not isinstance(user_id, str) or not user_id.isdigit():
            self.log.warning("Launch token with invalid user_id: %r", user_id)
            return None

        problem = validate_grant(server_name, grant)
        if problem:
            self.log.warning("Launch token for user %s rejected: %s", user_id, problem)
            return None

        # Keep the user's earlier grants (so they can restart those servers
        # too) and add this one. auth_state is replaced on every login, so
        # merge with what is stored now.
        grants = {}
        existing_user = handler.find_user(user_id)
        if existing_user is not None:
            previous_state = await existing_user.get_auth_state() or {}
            grants = current_grants(previous_state.get("gear_servers"))
        grants[server_name] = grant
        grants = current_grants(grants)

        self.log.info("User %s authorized for server %s (%d dataset(s))",
                      user_id, server_name, len(grant["datasets"]))
        return {
            "name": user_id,
            "auth_state": {"gear_servers": grants},
        }
