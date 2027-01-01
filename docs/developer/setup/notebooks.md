# Jupyter Notebook support

## Overview

Users can open any dataset in a Jupyter notebook (Python or R) from the dataset's menu on the expression and projection pages, optionally together with up to 9 other datasets from the same profile, or from the notebook button on each result in the Datasets page, where the other datasets come from the current page of search results. Both use the shared browser in `www/js/helpers/jupyter-notebooks.js`, whose dialogs are in `www/include/jupyter-notebook/notebook-browser.html`. This is provided by a JupyterHub instance running in Docker next to gEAR:

- `www/cgi/get_jupyter_notebook_launch_url.cgi` checks the user's gEAR session and the chosen datasets, and returns a signed, time-limited launch link for the hub. The signed token names the notebook server and exactly which datasets it may mount.
- The hub (`jupyterhub/`, run with Docker Compose) checks the link and starts a notebook container for that user, set of datasets and language. It mounts only those `.h5ad` files, read-only, at `/data/`.
- Each user gets a persistent home directory under `jupyterhub/userhomes/`, with the curated notebooks in `gear_notebooks/` and results in `results/`.

### Turning notebooks off

Notebooks are on by default. A portal that doesn't have the resources to run JupyterHub can turn them off in `gear.ini`:

```ini
[jupyterhub]
enabled = 0
```

The "Jupyter Notebook" item then disappears from dataset menus, and the launch CGI refuses requests. The change takes effect on the next page load, with no restart. Leaving the setting out, or the whole section, keeps notebooks on, so portals whose `gear.ini` predates it are unaffected. With notebooks off, there is no need to build the images or run the hub, and the rest of this guide can be skipped.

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

Get a certificate for the hub's hostname. This uses the port 80 site from [the Apache setup](./apache.md#turn-on-the-site):

```bash
sudo certbot certonly --webroot -w /var/lib/letsencrypt/webroot -d hub.umgear.org --deploy-hook "systemctl reload apache2"
```

Create `/etc/apache2/sites-available/hub-ssl.conf`, adjusting the hostname and certificate paths:

```apache
<VirtualHost *:443>
  ServerName hub.umgear.org

  SSLEngine on
  SSLCertificateFile /etc/letsencrypt/live/hub.umgear.org/fullchain.pem
  SSLCertificateKeyFile /etc/letsencrypt/live/hub.umgear.org/privkey.pem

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

When a user chooses **Jupyter Notebook** from a dataset's menu, gEAR shows a browser of curated notebooks they can search and filter by language and topic. Notebooks suited to the dataset's type (single-cell or bulk) are listed first. Under **Include other datasets from this profile** they can tick up to 9 more datasets from the current profile to use in the same notebook. Notebooks that need several datasets (such as integration or label transfer) are always listed, but can only be opened once enough datasets are chosen.

The notebooks live in `jupyterhub/notebooks/` and are listed in `jupyterhub/notebooks/catalog.json`, which drives the browser, the launch page (`www/cgi/get_jupyter_notebook_launch_url.cgi`) and the hub. Each entry has:

| Field | Meaning |
|---|---|
| `id` | Unique per language; lowercase letters, digits and `_`. Becomes the file name in the user's home. |
| `language` | `python` or `r` |
| `file` | Source notebook path, relative to `jupyterhub/notebooks/` |
| `title`, `summary`, `description` | Shown in the browser; all three are searchable |
| `data_types` | Any of `single-cell`, `bulk`. gEAR's `single-cell-rnaseq` and `spatial` datasets count as single-cell; everything else as bulk. Suitability is judged by the dataset the notebook was opened from. |
| `min_datasets` | Optional; how many datasets must be chosen before the notebook can be opened (default `1`). Multi-dataset notebooks use `2`. |
| `level` | e.g. `Beginner`, `Intermediate`, `Advanced` |
| `tags` | Topics; tags used by more than one notebook appear as filter chips |
| `tools` | Packages or methods used; shown and searchable |

When a notebook server starts, the hub copies every catalog notebook into the user's home as `~/gear_notebooks/<language>/<id>.ipynb`. Copies the user already has are never overwritten, so their edits are kept; to get an updated version, a user deletes or renames their copy and relaunches. Notebooks save their output tables to `~/results/<dataset id>/`, or `~/results/<dataset id>-<set hash>/` when several datasets were chosen.

### Datasets inside a notebook

Each chosen dataset is mounted read-only at `/data/<dataset id>.h5ad`. The container's environment describes them:

| Variable | Contents |
|---|---|
| `GEAR_DATASETS` | JSON list of the datasets: `id`, `file`, `title`, `organism`, `dtype`, and `primary` (true for the dataset the notebook was opened from) |
| `GEAR_SELECTED_DATASET` | File name of the dataset the notebook was opened from |
| `GEAR_DATASET_FILES` | All the file names, separated by `:` |
| `GEAR_RESULTS_NAME` | Name of this session's folder under `~/results/` |

Both images include helpers so notebooks don't have to parse these themselves:

- **Python** (`images/python/gear_data.py`, installed as the `gear_data` module): `gear.datasets()` lists the datasets, `gear.load()` loads one as AnnData with gene symbols as names (the opened dataset by default, or by position or ID), `gear.results_dir()` gives the results folder. It also has the normalization and grouping helpers the curated notebooks share, such as `ensure_log_normalized()`, `group_columns()` and `match_genes()`.
- **R** (`images/r/gear_data.R`, attached in every R session): `gear_datasets()`, `gear_load()` (returns a SingleCellExperiment) and `gear_results_dir()`.

### Notebook servers and authorization

A running container's mounts can't change, so each combination of datasets gets its own notebook server. A single dataset uses the server name `ds-<dataset id>-<language>`; a set of datasets uses `ds-<opened dataset id>-<8-character hash of the set>-<language>`.

Logging in to the hub with a launch token records a grant for that server name and its datasets in the user's encrypted auth state (`jupyterhub/gear_auth.py`). The spawn hook in `jupyterhub_config.py` only starts servers that have a grant, and mounts exactly the datasets in it; asking the hub directly for any other server name fails with a message to open the notebook from gEAR. Grants last 7 days, so a user can restart a stopped server from the hub's own pages in that time; after that they open it from gEAR again.

### Adding a notebook

1. Write the notebook. Load data with the helpers (`gear.load()` in Python, `gear_load()` in R; see an existing notebook's first cells), and put the settings users may change in one cell near the top. A notebook that needs several datasets should check `gear.datasets()` and explain what to do if too few were chosen.
2. Add any packages it needs to `images/python/Dockerfile` or `images/r/Dockerfile`, with pinned versions, and rebuild that image. In the R Dockerfile, add new packages in a new layer at the end so the slow earlier layers come from cache.
3. Add an entry to `catalog.json`, with `min_datasets` if it needs more than one dataset.
4. Run it from start to finish against at least one real dataset of each type it claims to support, for example:

   ```bash
   docker run --rm --entrypoint bash \
     -e GEAR_SELECTED_DATASET=<dataset id>.h5ad \
     -v /path/to/www/datasets/<dataset id>.h5ad:/data/<dataset id>.h5ad:ro \
     -v $PWD/notebooks:/nb:ro -v /tmp:/out gear-notebook:py \
     -c "jupyter nbconvert --to notebook --execute --output-dir /out /nb/python/<file>.ipynb"
   ```

   For a multi-dataset notebook, mount each file and describe them in `GEAR_DATASETS` (the first one is the opened dataset):

   ```bash
   docker run --rm --entrypoint bash \
     -e GEAR_DATASETS='[{"id":"<id 1>","file":"<id 1>.h5ad","title":"First","organism":"Mouse","dtype":"single-cell-rnaseq","primary":true},
                        {"id":"<id 2>","file":"<id 2>.h5ad","title":"Second","organism":"Mouse","dtype":"single-cell-rnaseq","primary":false}]' \
     -v /path/to/www/datasets/<id 1>.h5ad:/data/<id 1>.h5ad:ro \
     -v /path/to/www/datasets/<id 2>.h5ad:/data/<id 2>.h5ad:ro \
     -v $PWD/notebooks:/nb:ro -v /tmp:/out gear-notebook:py \
     -c "jupyter nbconvert --to notebook --execute --output-dir /out /nb/python/<file>.ipynb"
   ```

The catalog is read on every request, so catalog and notebook changes need no restart. Users get a new notebook the next time one of their notebook servers starts.

### Notes on gEAR data

- Most gEAR `.h5ad` files are already normalized. Single-cell sets are usually log-transformed; bulk sets often aren't. The curated notebooks check this before analyzing, rather than assuming raw counts.
- Gene IDs are Ensembl IDs, with symbols in `var["gene_symbol"]`.
- Comparing conditions in single-cell data (`pseudobulk_differential_expression`) needs a column saying which biological sample (animal, donor, replicate) each cell came from, and works best with raw counts in `X`, `layers["counts"]` or `raw`. Without a sample column the notebook stops and explains why. With normalized data only, it falls back to a limma-style moderated t-test, which has less power. Uploads that keep a sample column and raw counts get the most out of it.
- Many files use an older AnnData layout that zellkonverter's native R reader (`readH5AD(reader = "R")`) can't read correctly, so R notebooks use the default `readH5AD()`. The Python environment that reader needs is built into the R image (`BASILISK_EXTERNAL_DIR=/opt/basilisk`), so it doesn't have to be created when a notebook runs.
