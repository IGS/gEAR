# Jupyter Notebook support

## Overview

Users can open any dataset in a Jupyter notebook (Python or R) from the dataset's menu in the gEAR interface. This is provided by a JupyterHub instance running in Docker next to gEAR:

- `www/cgi/get_jupyter_notebook_launch_url.cgi` checks the user's gEAR session and returns a signed, time-limited launch link for the hub.
- The hub (`jupyterhub/`, run with Docker Compose) checks the link and starts a notebook container for that user, dataset and language. It mounts only the selected `.h5ad` file, read-only, at `/data/`.
- Each user gets a persistent home directory under `jupyterhub/userhomes/`, with starter notebooks in `gear_starters/`.

Everything in this guide is run from the `jupyterhub/` directory in the gEAR checkout unless noted otherwise. The directories it needs (`state/`, `userhomes/`, `notebooks/`, `images/`) are already part of the repository, for new installs and existing servers alike.

## 1. Install Docker

Install Docker Engine and the Compose plugin by following the official instructions for Ubuntu: https://docs.docker.com/engine/install/ubuntu/

Then let your user run Docker without `sudo`:

```bash
sudo usermod -aG docker $USER
```

The new group applies to new logins only, so log out and back in (or run `newgrp docker` in the current terminal). Check that it works:

```bash
docker ps
```

## 2. Create the .env file and generate secrets

The hub's settings and secrets live in `jupyterhub/.env`. This file is specific to each host, is ignored by git, and must never be committed. A template with placeholder values is in `jupyterhub/.env.example`.

Create your `.env` with freshly generated secrets:

```bash
./create_secrets.sh
```

This copies `.env.example` to `.env` and fills in new random values for `JUPYTERHUB_CRYPT_KEY` and `GEAR_LAUNCH_SECRET` (equivalent to running `openssl rand -hex 32` for each). It won't overwrite an existing `.env` unless you pass `-f`, which also replaces the secrets.

Then edit `.env` and set the host-specific values:

- `HOST_JUPYTERHUB_ROOT` - absolute path to this `jupyterhub/` directory
- `HOST_DATASETS_ROOT` - absolute path to the directory holding the dataset `.h5ad` files (gEAR's `www/datasets`). A path through a symlink, such as `/var/www/html/datasets`, works.
- `HUB_PUBLIC_BASE_URL` - URL the browser uses to reach the hub: `http://localhost:8000` for local development, or e.g. `https://hub.umgear.org` on a public server
- `HOST_SPAWNER_CPU_LIMIT` and `HOST_SPAWNER_MEM_LIMIT` - CPU cores and memory each notebook container may use (e.g. `2` and `16G`). Each running notebook gets its own allowance, so size these against how many notebooks you expect to run at once. If left empty, they default to `1` and `4G`.

The web server user (e.g. `www-data`) must be able to read `.env`, because `www/cgi/get_jupyter_notebook_launch_url.cgi` loads `GEAR_LAUNCH_SECRET`, `HUB_PUBLIC_BASE_URL` and `HOST_DATASETS_ROOT` from it. The hub and the gEAR launch page therefore share one `HOST_DATASETS_ROOT` setting, so there's no need to set it in the Apache config.

If you change the secrets later, restart the hub (`docker compose down && docker compose up -d`). Changing `JUPYTERHUB_CRYPT_KEY` makes any stored auth state unreadable, so users will just need to relaunch their notebooks.

## 3. Build the images

Build the two notebook images:

```bash
docker build -t gear-notebook:py -f images/python/Dockerfile .
docker build -t gear-notebook:r -f images/r/Dockerfile .
```

The R image compiles Seurat and several Bioconductor packages, so its first build can take most of an hour.

The base images are pinned to a specific [Jupyter Docker Stacks](https://quay.io/organization/jupyter) release, and the Python analysis packages and the hub's extra packages are pinned to fixed versions, so rebuilds are reproducible. To upgrade, change the tag or versions in the Dockerfiles (`images/python`, `images/r`, `images/hub`), rebuild, and test a notebook launch of each language before deploying.

## 4. Start the hub

```bash
docker compose up -d --build
docker logs -f gear-jupyterhub
```

`--build` builds the hub image (`images/hub/Dockerfile`) the first time, and again after it changes.

Always run `docker compose` from the `jupyterhub/` directory. Compose names the Docker network after that directory (`jupyterhub_default`), and `jupyterhub_config.py` expects that name when it connects notebook containers to the hub.

The hub only listens on `127.0.0.1:8000`, so it can't be reached directly from other machines. On a public server, Apache proxies to it (see below).

After changing `jupyterhub_config.py`, `gear_auth.py` or `.env`, restart the hub:

```bash
docker compose down
docker compose up -d
```

## 5. Test it

Log in to gEAR in a browser and choose the notebook option from a dataset's menu. The dataset needs a `.h5ad` file in `HOST_DATASETS_ROOT`; if it doesn't have one, the hub log shows "Dataset file not found".

### Local development

For testing on your own machine, set `HUB_PUBLIC_BASE_URL="http://localhost:8000"` and use a browser on that same machine. No Apache vhost or DNS entry is needed.

## 6. Public server: Apache and DNS

On a public server the hub gets its own hostname, served over HTTPS by Apache.

### DNS

Create a DNS entry for the hub that points to the same IP as the main server. For example:

```
hub.umgear.org  ->  same public IP as umgear.org
```

### Apache

Create `/etc/apache2/sites-available/hub-ssl.conf`, adjusting the hostname and certificate paths:

```apache
<VirtualHost *:443>
  ServerName hub.umgear.org

  SSLEngine on
  SSLCertificateFile /etc/apache2/ssl_umgear/umgear_ca_bundle.crt
  SSLCertificateKeyFile /etc/apache2/ssl_umgear/server.key

  ProxyPreserveHost On
  ProxyRequests Off

  RequestHeader set X-Forwarded-Proto "https"
  RequestHeader set X-Forwarded-Port "443"

  RewriteEngine On
  RewriteCond %{HTTP:Upgrade} =websocket [NC]
  RewriteRule /(.*) ws://127.0.0.1:8000/$1 [P,L]

  ProxyPass / http://127.0.0.1:8000/
  ProxyPassReverse / http://127.0.0.1:8000/

  ErrorLog /var/log/apache2/jupyterhub_error.log
  CustomLog /var/log/apache2/jupyterhub_access.log combined
</VirtualHost>
```

Then enable the needed modules and the site:

```bash
sudo a2enmod ssl proxy proxy_http proxy_wstunnel headers rewrite
sudo a2ensite hub-ssl.conf
sudo systemctl reload apache2
```

Set `HUB_PUBLIC_BASE_URL` in `.env` to the hub's `https://` URL and restart the hub. With an `https://` URL the hub marks its cookies as secure.

## Curated notebooks

When a user chooses **Jupyter Notebook** from a dataset's menu, gEAR shows a browser of curated notebooks they can search and filter by language and topic. Notebooks suited to the dataset's type (single-cell or bulk) are listed first.

The notebooks live in `jupyterhub/notebooks/` and are listed in `jupyterhub/notebooks/catalog.json`, which drives the browser, the launch page (`www/cgi/get_jupyter_notebook_launch_url.cgi`) and the hub. Each entry has:

| Field | Meaning |
|---|---|
| `id` | Unique per language; lowercase letters, digits and `_`. Becomes the file name in the user's home. |
| `language` | `python` or `r` |
| `file` | Source notebook path, relative to `jupyterhub/notebooks/` |
| `title`, `summary`, `description` | Shown in the browser; all three are searchable |
| `data_types` | Any of `single-cell`, `bulk`. gEAR's `single-cell-rnaseq` and `spatial` datasets count as single-cell; everything else as bulk. |
| `level` | e.g. `Beginner`, `Intermediate`, `Advanced` |
| `tags` | Topics; tags used by more than one notebook appear as filter chips |
| `tools` | Packages or methods used; shown and searchable |

When a notebook server starts, the hub copies every catalog notebook into the user's home as `~/gear_notebooks/<language>/<id>.ipynb`. Copies the user already has are never overwritten, so their edits are kept; to get an updated version, a user deletes or renames their copy and relaunches. Notebooks save their output tables to `~/results/<dataset id>/`.

### Adding a notebook

1. Write the notebook. Read the dataset from `/data/$GEAR_SELECTED_DATASET` (see an existing notebook's first cell), and put the settings users may change in one cell near the top.
2. Add any packages it needs to `images/python/Dockerfile` or `images/r/Dockerfile`, with pinned versions, and rebuild that image. In the R Dockerfile, add new packages in a new layer at the end so the slow earlier layers come from cache.
3. Add an entry to `catalog.json`.
4. Run it from start to finish against at least one real dataset of each type it claims to support, for example:

   ```bash
   docker run --rm --entrypoint bash \
     -e GEAR_SELECTED_DATASET=<dataset id>.h5ad \
     -v /path/to/www/datasets/<dataset id>.h5ad:/data/<dataset id>.h5ad:ro \
     -v $PWD/notebooks:/nb:ro -v /tmp:/out gear-notebook:py \
     -c "jupyter nbconvert --to notebook --execute --output-dir /out /nb/python/<file>.ipynb"
   ```

The catalog is read on every request, so catalog and notebook changes need no restart. Users get a new notebook the next time one of their notebook servers starts.

### Notes on gEAR data

- Most gEAR `.h5ad` files are already normalized. Single-cell sets are usually log-transformed; bulk sets often aren't. The curated notebooks check this before analyzing, rather than assuming raw counts.
- Gene IDs are Ensembl IDs, with symbols in `var["gene_symbol"]`.
- Many files use an older AnnData layout that zellkonverter's native R reader (`readH5AD(reader = "R")`) can't read correctly, so R notebooks use the default `readH5AD()`. The Python environment that reader needs is built into the R image (`BASILISK_EXTERNAL_DIR=/opt/basilisk`), so it doesn't have to be created when a notebook runs.
