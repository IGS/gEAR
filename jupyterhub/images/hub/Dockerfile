# JupyterHub image for gEAR.
#
# Extra packages are installed at build time at fixed versions, so the hub
# starts without network access and can't silently pick up incompatible
# releases. When upgrading, change the versions here and rebuild with:
#   docker compose build && docker compose up -d
FROM jupyterhub/jupyterhub:5.4.4

RUN python3 -m pip install --no-cache-dir \
    dockerspawner==14.0.0 \
    jupyterhub-idle-culler==2.0.0 \
    itsdangerous==2.2.0
