#!/bin/bash
#
# Creates jupyterhub/.env from .env.example, filling in newly generated
# JUPYTERHUB_CRYPT_KEY and GEAR_LAUNCH_SECRET values.
#
# Usage: ./create_secrets.sh        (refuses to overwrite an existing .env)
#        ./create_secrets.sh -f     (overwrites .env; existing secrets are lost)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EXAMPLE_FILE="${SCRIPT_DIR}/.env.example"
ENV_FILE="${SCRIPT_DIR}/.env"

if [[ ! -f "${EXAMPLE_FILE}" ]]; then
    echo "ERROR: ${EXAMPLE_FILE} not found" >&2
    exit 1
fi

if [[ -f "${ENV_FILE}" && "${1:-}" != "-f" ]]; then
    echo "ERROR: ${ENV_FILE} already exists. Re-run with -f to overwrite it (this replaces its secrets)." >&2
    exit 1
fi

CRYPT_KEY="$(openssl rand -hex 32)"
LAUNCH_SECRET="$(openssl rand -hex 32)"

sed -e "s|^JUPYTERHUB_CRYPT_KEY=.*|JUPYTERHUB_CRYPT_KEY=${CRYPT_KEY}|" \
    -e "s|^GEAR_LAUNCH_SECRET=.*|GEAR_LAUNCH_SECRET=${LAUNCH_SECRET}|" \
    "${EXAMPLE_FILE}" > "${ENV_FILE}"

# Note: the web server user (e.g. www-data) must be able to read .env, since
# www/cgi/get_jupyter_notebook_launch_url.cgi loads GEAR_LAUNCH_SECRET from it.

echo "Wrote ${ENV_FILE} with new secrets."
echo "Now edit HOST_JUPYTERHUB_ROOT, HOST_DATASETS_ROOT and HUB_PUBLIC_BASE_URL in it for this host."
