# Apache configuration notes for gEAR instances

These steps set up Apache to serve gEAR over HTTPS on Ubuntu 24.04. Do them after [Python](./python.md), because Apache runs the API with that Python. gEAR doesn't use PHP, so don't install it.

Two config files are included in the repository:

| File | Purpose |
| --- | --- |
| [apache/gear-http.conf](../../../apache/gear-http.conf) | Port 80: answers certificate checks and redirects everything else to HTTPS |
| [apache/gear.conf](../../../apache/gear.conf) | Port 443: the site itself. See [What gear.conf does](#what-gearconf-does) |

## Install

```bash
sudo apt install apache2 apache2-dev certbot
```

Point the web folder at your gEAR checkout. Do this after installing Apache, or the install puts its default page in the checkout:

```bash
[ -L /var/www ] || sudo mv /var/www /var/www.orig
sudo ln -sfn ~/git/gEAR/www /var/www
```

Apache must be able to reach the checkout. This should print `ok`. If it doesn't, see [Get the code](./new_server.md#get-the-code):

```bash
sudo -u www-data test -r /var/www/index.html && echo ok
```

## Connect Apache to Python

mod_wsgi is one of gEAR's Python packages. This writes the `LoadModule` and `WSGIPythonHome` lines for the installed version. Run it again after changing the Python version:

```bash
sudo /opt/Python-3.14.4/bin/mod_wsgi-express module-config | sudo tee /etc/apache2/mods-available/wsgi.load
```

Don't also install Ubuntu's `libapache2-mod-wsgi-py3`, which uses the system's Python instead.

## Enable the modules

```bash
sudo a2dismod mpm_event
sudo a2enmod mpm_prefork wsgi rewrite cgi include headers proxy proxy_http proxy_wstunnel ssl alias
```

## Cache folders

numba and matplotlib need folders the web server can write to. `gear.conf` sets them for the CGI scripts, and this sets them for the API:

```bash
sudo install -d -o www-data -g www-data -m 750 /var/cache/gear /var/cache/gear/numba /var/cache/gear/matplotlib

grep -q NUMBA_CACHE_DIR /etc/apache2/envvars || printf '\nexport NUMBA_CACHE_DIR=/var/cache/gear/numba\nexport MPLCONFIGDIR=/var/cache/gear/matplotlib\n' | sudo tee -a /etc/apache2/envvars
```

## Service settings

Ubuntu's defaults give Apache a private `/tmp` that is lost on restart, but gEAR keeps files there while users build analyses. They also don't restart Apache after every kind of failure. Put the changes in an override file, because package updates replace the original service file:

```bash
sudo mkdir -p /etc/systemd/system/apache2.service.d
printf '[Service]\nPrivateTmp=false\nRestart=always\n' | sudo tee /etc/systemd/system/apache2.service.d/override.conf
sudo systemctl daemon-reload
sudo systemctl restart apache2
systemctl show apache2 --property=PrivateTmp --property=Restart
```

## Turn on the site

Before this step, your domain's DNS record must point to this server, and [ports 80 and 443 must be open](./new_server.md#open-the-site-to-the-public). Set your own domain here:

```bash
DOMAIN=portal.example.org
```

1. Turn on the port 80 site:

    ```bash
    cd ~/git/gEAR
    sed "s|<domain>|$DOMAIN|g" apache/gear-http.conf | sudo tee /etc/apache2/sites-available/gear-http.conf > /dev/null
    sudo mkdir -p /var/lib/letsencrypt/webroot
    sudo a2dissite 000-default
    sudo a2ensite gear-http
    sudo apache2ctl configtest && sudo systemctl restart apache2
    ```

2. Get a free certificate from [Let's Encrypt](https://letsencrypt.org/). It asks for an e-mail address and for you to accept the terms:

    ```bash
    sudo certbot certonly --webroot -w /var/lib/letsencrypt/webroot -d $DOMAIN --deploy-hook "systemctl reload apache2"
    ```

    certbot renews the certificate by itself. Test that with `sudo certbot renew --dry-run`.

3. Turn on the HTTPS site:

    ```bash
    sed "s|<domain>|$DOMAIN|g" apache/gear.conf | sudo tee /etc/apache2/sites-available/gear.conf > /dev/null
    sudo a2ensite gear
    sudo apache2ctl configtest && sudo systemctl restart apache2
    ```

4. Check it:

    ```bash
    for u in / /cgi/get_session_info.v2.cgi /api/ /cgi/test.php; do
      printf '%-32s %s\n' $u "$(curl -s -o /dev/null -w '%{http_code}' https://$DOMAIN$u)"
    done
    ```

    Expect `200` for the first two, `404` for `/api/` (nothing lives at that exact address) and `403` for the last one, because PHP file names are refused. If you see `500`, look in `/var/log/apache2/gear_error.log`.

`domain_url` in `www/site_domain_prefs.json` must be the same address, starting with `https://`.

## What gear.conf does

- **Scripts run in only two places:** `/cgi`, and the redirector script `/p`. Nothing in the folders the website writes to (uploads, datasets, analyses and so on) can run, whatever its name. Keep it that way: if a folder can both receive uploads and run scripts, anyone who can upload a file may be able to take over the server. If you add a folder that the website writes to, add it to that `DirectoryMatch` list too.
- **Server-side includes** are on for `.html` pages, which use them for shared parts such as the navigation bar. `IncludesNOEXEC` keeps a page from running commands with them.
- **Hidden files** such as `.git` and `.env` are refused.
- **The API** runs in its own processes under `/api`. See [Tuning](#tuning).
- **The spatial viewer** is passed to the [Panel service](../services/spatial.md) on port 5006 of this machine.
- **Zarr stores** under `datasets/spatial` allow folder listings, because they are read by listing their contents.
- **Uploads** can be up to 5 GB (`LimitRequestBody`), with long timeouts for slow connections.

## Cache-Control for static JS, CSS and JSON

Pages add `?v=<cache_version>` only to their entry script and CSS (see the
[cache busting guide](../misc/cache_busting_guide.md)). The ES modules those scripts import are not
versioned, so after a deploy a returning visitor could otherwise get a new page script together with a
stale cached copy of a shared module. To prevent that, `gear.conf` tells browsers to check with the server
before reusing a cached JS, CSS or JSON file. An unchanged file then costs only a small `304 Not Modified`
reply, because Apache sends `ETag` and `Last-Modified` by default.

The Docker image sets the same header in `docker/umgear.conf`. To check it, request any static file:

```bash
curl -sI https://portal.example.org/js/classes/tilegrid.js | grep -i cache-control
```

It should print `Cache-Control: no-cache`.

## Tuning

### API processes

`WSGIDaemonProcess` in `gear.conf` sets how many API processes there are. More processes serve more users at once but use more memory. It is set to 8, which suits most servers. For a busy site with plenty of cores and memory, use 16.

### /etc/apache2/mods-available/mpm_prefork.conf

`MaxRequestWorkers` limits how many requests Apache handles at once. The default is 150. If projectR runs on Google Cloud Run, preparing its inputs for large profiles can need more, such as 250 (above 256, also raise `ServerLimit`). More workers use more memory. If projectR runs on this server, you don't need to change it.

These settings have worked for a busy site:

```text
<IfModule mpm_prefork_module>
        StartServers             4
        MinSpareServers          25
        MaxSpareServers          75
        MaxRequestWorkers        160
        MaxConnectionsPerChild   0
</IfModule>
```

## Common errors

**`RuntimeError: cannot cache function ... no locator available`:** numba has nowhere to save its compiled code. Check that the folders and settings under [Cache folders](#cache-folders) are in place, then restart Apache. Don't make Python's own folders writable.

**`ModuleNotFoundError: No module named 'encodings'`:** mod_wsgi is probably loading the wrong Python. Run the command under [Connect Apache to Python](#connect-apache-to-python) again, and check that no other file in `/etc/apache2/mods-available/wsgi*` sets a different path.

**`KeyError` or `NoSectionError` naming a `gear.ini` section:** `gear.ini` is missing, or `www-data` can't read it. See [Database user and gear.ini](./mysql.md#database-user-and-gearini).
