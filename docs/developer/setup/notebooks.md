= Notes on setting up Jupyter Notebook support

== For pre-existing servers where this feature is being added:

If install gEAR for the first time you can skip this section, as a new install will have these done already.

=== Directory creation:

```bash
export GEARROOT=/home/jorvis/git/gEAR

mkdir $GEARROOT/jupyterhub
mkdir $GEARROOT/jupyterhub/state
mkdir $GEARROOT/jupyterhub/images
mkdir $GEARROOT/jupyterhub/notebooks
mkdir $GEARROOT/jupyterhub/userhomes


```

== For new gEAR installs:

=== Apache configuration

You'll need to create a config file to support the vhost:

/etc/apache2/sites-available/hub-ssl.conf

```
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

Then enable needed modules and make sure that vhost is enabled:

```bash
sudo a2enmod proxy proxy_http proxy_wstunnel headers rewrite
audo a2ensite hub-ssl.conf
sudo systemctl reload apache2
```

=== DNS configuration

You need to create a DNS entry for the hub which points to same IP as the main server. For example:

hub.umgear.org  ->  same public IP as www.umgear.org

=== Create the .env file and generate secrets

The hub's settings and secrets live in `jupyterhub/.env`. This file is specific to each host, is ignored by git, and must never be committed. A template with placeholder values is in `jupyterhub/.env.example`.

Create your `.env` with freshly generated secrets:

```bash
cd jupyterhub/   # from the gEAR root
./create_secrets.sh
```

This copies `.env.example` to `.env` and fills in new random values for `JUPYTERHUB_CRYPT_KEY` and `GEAR_LAUNCH_SECRET` (equivalent to running `openssl rand -hex 32` for each). It won't overwrite an existing `.env` unless you pass `-f`, which also replaces the secrets.

Then edit `.env` and set the host-specific values:

* `HOST_JUPYTERHUB_ROOT` - absolute path to this `jupyterhub/` directory
* `HOST_DATASETS_ROOT` - absolute path to the directory holding the dataset `.h5ad` files (gEAR's `www/datasets`)
* `HUB_PUBLIC_BASE_URL` - URL the browser uses to reach the hub (e.g. `http://localhost:8000` for local development, or `https://hub.umgear.org`)

The web server user (e.g. `www-data`) must be able to read `.env`, because `www/cgi/get_jupyter_notebook_launch_url.cgi` loads `GEAR_LAUNCH_SECRET`, `HUB_PUBLIC_BASE_URL` and `HOST_DATASETS_ROOT` from it. The hub and the gEAR launch page therefore share one `HOST_DATASETS_ROOT` setting, so there's no need to set it in the Apache config.

If you change the secrets later, restart the hub (`docker compose down && docker compose up -d`). Changing `JUPYTERHUB_CRYPT_KEY` makes any stored auth state unreadable, so users will just need to relaunch their notebooks.

=== Build Docker images

```bash
cd jupyterhub/
docker build -t gear-notebook:py -f images/python/Dockerfile .
docker build -t gear-notebook:r -f images/r/Dockerfile .

docker compose up -d
docker logs -f gear-jupyterhub
```
