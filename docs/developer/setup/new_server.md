# Setting up a new server

These steps set up a gEAR portal on a new Ubuntu 24.04 LTS server. The first part creates the server on Google Cloud. If yours runs somewhere else, start at [Set up the data disk](#set-up-the-data-disk) or, for a server with a single disk, at [Base packages](#base-packages).

Do the sections in order, because later ones depend on earlier ones.

**Moving from an existing server?** Copy only the database and the data folders listed in [Data transfer](#data-transfer). Create new passwords, tokens and SSH keys instead of copying the old ones.

## Create the server on Google Cloud

Run these on your own computer, with `gcloud` signed in to an account that can manage the project. Keep one terminal open for all of them, because they use the variables set here. Replace each value with your own:

```bash
export PROJECT=my-project-id
export REGION=us-east1
export ZONE=us-east1-b
export VM=my-gear-vm
export SA=$VM@$PROJECT.iam.gserviceaccount.com
```

The service account is named after the VM, so `VM` must be 6 to 30 characters: lowercase letters, numbers and hyphens.

### Service account with limited access

By default, a VM uses the project's shared Compute Engine account, which often has far more access than gEAR needs. Anyone who broke into the server would get that access too. Create an account that can only write logs and metrics:

```bash
gcloud iam service-accounts create $VM --project=$PROJECT --display-name="gEAR VM"

gcloud projects add-iam-policy-binding $PROJECT --member="serviceAccount:$SA" \
  --role="roles/logging.logWriter" --condition=None

gcloud projects add-iam-policy-binding $PROJECT --member="serviceAccount:$SA" \
  --role="roles/monitoring.metricWriter" --condition=None
```

If one of these reports a quota error, wait a minute and run it again.

### Firewall rules

These affect only VMs with the `gear-server` tag. They block other VMs in the network, allow SSH only through Google's Identity-Aware Proxy (IAP) tunnel, and block all other SSH. `10.128.0.0/9` is the range used by Google's `default` network, so change it if yours is different.

```bash
gcloud services enable iap.googleapis.com --project=$PROJECT

gcloud compute firewall-rules create gear-server-deny-internal --project=$PROJECT --network=default \
  --direction=INGRESS --action=DENY --rules=all --source-ranges=10.128.0.0/9 \
  --target-tags=gear-server --priority=900

gcloud compute firewall-rules create gear-server-allow-iap-ssh --project=$PROJECT --network=default \
  --direction=INGRESS --action=ALLOW --rules=tcp:22 --source-ranges=35.235.240.0/20 \
  --target-tags=gear-server --priority=800

gcloud compute firewall-rules create gear-server-deny-public-ssh --project=$PROJECT --network=default \
  --direction=INGRESS --action=DENY --rules=tcp:22 --source-ranges=0.0.0.0/0 \
  --target-tags=gear-server --priority=900
```

This rule opens the web ports, but only for VMs with the `gear-web` tag. The new server gets that tag [later](#open-the-site-to-the-public), once it is ready:

```bash
gcloud compute firewall-rules create gear-web-allow --project=$PROJECT --network=default \
  --direction=INGRESS --action=ALLOW --rules=tcp:80,tcp:443 --source-ranges=0.0.0.0/0 \
  --target-tags=gear-web
```

Rules in the project that have no target tag also apply to this VM. List the existing rules and check for any that open ports you don't need:

```bash
gcloud compute firewall-rules list --project=$PROJECT
```

### The VM and its disks

Two disks are used: one for the operating system and one for data (datasets, uploads and MySQL).

| | Small or test server | Busy public server |
| --- | --- | --- |
| Machine type | `n4-standard-8` (8 vCPUs, 32 GB) | `n4-standard-32` (32 vCPUs, 128 GB) |
| Boot disk | 100 GB | 100 GB |
| Data disk | 300 GB | Your data plus room to grow |
| Data disk performance | 3000 IOPS, 300 MiB/s | 6000 IOPS, 600 MiB/s |

A disk can be made larger later, but not smaller.

```bash
gcloud compute addresses create $VM-ip --project=$PROJECT --region=$REGION

gcloud compute instances create $VM \
  --project=$PROJECT \
  --zone=$ZONE \
  --machine-type=n4-standard-8 \
  --network=default \
  --address=$VM-ip \
  --tags=gear-server \
  --service-account=$SA \
  --scopes=cloud-platform \
  --metadata=enable-oslogin=TRUE \
  --shielded-secure-boot --shielded-vtpm --shielded-integrity-monitoring \
  --deletion-protection \
  --create-disk=boot=yes,auto-delete=no,name=$VM-boot,device-name=boot,image-project=ubuntu-os-cloud,image-family=ubuntu-2404-lts-amd64,type=hyperdisk-balanced,size=100GB,provisioned-iops=3000,provisioned-throughput=140 \
  --create-disk=auto-delete=no,name=$VM-data,device-name=gear-data,type=hyperdisk-balanced,size=300GB,provisioned-iops=3000,provisioned-throughput=300
```

`enable-oslogin=TRUE` ties each login to a Google account. It doesn't work for accounts outside the organization that owns the project, unless an organization admin allows them. If SSH fails with an "external organization" error, turn it off for this VM and block the project's shared SSH keys:

```bash
gcloud compute instances add-metadata $VM --project=$PROJECT --zone=$ZONE \
  --metadata=enable-oslogin=FALSE,block-project-ssh-keys=TRUE
```

### Daily snapshots

Do this for any server whose data you can't afford to lose. You can skip it for a test server. This keeps a daily snapshot of each disk for 14 days:

```bash
gcloud compute resource-policies create snapshot-schedule gear-daily-14 --project=$PROJECT --region=$REGION \
  --daily-schedule --start-time=04:00 --max-retention-days=14

gcloud compute disks add-resource-policies $VM-boot --project=$PROJECT --zone=$ZONE --resource-policies=gear-daily-14
gcloud compute disks add-resource-policies $VM-data --project=$PROJECT --zone=$ZONE --resource-policies=gear-daily-14
```

### Connect

Use the **SSH** button in the Google Cloud console, or:

```bash
gcloud compute ssh $VM --project=$PROJECT --zone=$ZONE --tunnel-through-iap
```

If you get a permission error, your account needs the "IAP-secured Tunnel User" role (`roles/iap.tunnelResourceAccessor`).

**Run everything from here on on the new server.**

## Set up the data disk

Formatting erases the disk, so first check that you are on the right server and the disk is blank:

```bash
hostname; lsblk -f; sudo blkid -p /dev/disk/by-id/google-gear-data || echo "no filesystem found"
```

If it says `no filesystem found`, format the disk, mount it now and on every boot, and check its size. Run this only once, because it adds a line to `/etc/fstab` each time:

```bash
sudo mkfs.ext4 -m 0 -L gear-data /dev/disk/by-id/google-gear-data

sudo mkdir -p /mnt/disks/datastore
echo 'LABEL=gear-data /mnt/disks/datastore ext4 defaults,nofail,nosuid,nodev 0 2' | sudo tee -a /etc/fstab

sudo systemctl daemon-reload
sudo mount /mnt/disks/datastore
df -h /mnt/disks/datastore
```

## Base packages

The Python and R guides install more packages of their own.

```bash
sudo apt update
sudo apt upgrade
sudo apt install build-essential \
    curl \
    git \
    rsync \
    tabix \
    vim \
    unzip \
    wget \
    ca-certificates \
    fonts-roboto \
    fontconfig
sudo fc-cache -f    # cache the fonts
sudo reboot
```

`tabix` is used by the track hub upload to index BED and VCF tracks for Gosling (gEAR compresses them itself). Install it on any host that runs the RabbitMQ upload consumers.

After the reboot, `findmnt /mnt/disks/datastore` should show the data disk and `systemctl --failed` should list nothing.

## Get the code

```bash
mkdir -p ~/git && cd ~/git
git clone https://github.com/IGS/gEAR.git
```

HTTPS needs no login for a clone or pull, so the server doesn't have to hold a GitHub key. For a test server, add `-b devel` to the clone command.

Ubuntu keeps home folders private, so Apache can't reach the checkout yet. This lets other accounts pass through your home folder without listing what is in it:

```bash
chmod o+x ~
```

## MySQL

Follow [the MySQL setup](./mysql.md). If you have a data disk, do its steps **before** installing MySQL. It also covers creating the database and `gear.ini`.

## Python

Follow [the Python setup](./python.md).

## R

Not necessary if projectR runs on Google Cloud Run (`cloud_run_enabled = 1` in the `[projectR_service]` section of `gear.ini`) and you don't need to convert uploaded Seurat/RDS files.

Follow [the R setup](./r_rpy2.md), which also installs `rpy2`.

## Data folders

The website writes to a few folders under `www/`. If you have a separate data disk, move the large ones onto it first. This uses bind mounts because git can overwrite symlinks at these paths. Run it once:

```bash
cd ~/git/gEAR/www
for d in datasets analyses uploads; do
  sudo mkdir -p /mnt/disks/datastore/$d
  sudo rsync -a "$d/" "/mnt/disks/datastore/$d/"
  echo "/mnt/disks/datastore/$d $PWD/$d none bind,nofail,x-systemd.requires-mounts-for=/mnt/disks/datastore 0 0" | sudo tee -a /etc/fstab
  sudo systemctl daemon-reload
  sudo mount "$PWD/$d"
  findmnt "$PWD/$d"
done
```

`findmnt` should print each folder. Then let the Apache user (`www-data`) write to the data folders, and only those. The leading `2` in the mode makes new files keep the `www-data` group:

```bash
cd ~/git/gEAR/www
for d in analyses cache carts contact_screenshots datasets datasets_epigenetic datasets_uploaded img/dataset_previews projections uploads; do
  mkdir -p "$d"
  sudo find "$d" -type d -exec chgrp www-data {} + -exec chmod 2775 {} +
done
```

Some Python libraries also need a place to save compiled code and settings. The services and Apache are set up to use this one:

```bash
sudo install -d -o www-data -g www-data -m 750 /var/cache/gear /var/cache/gear/numba /var/cache/gear/matplotlib
```

Don't use `chmod 777` on any of these folders, or on Python's own folders.

## Site settings

```bash
cd ~/git/gEAR/www
cp site_domain_prefs.json.template site_domain_prefs.json
```

Edit `site_domain_prefs.json`. At least set `domain_label`, `domain_short_display_label` and `domain_url` (the public address, starting with `https://` and with no slash at the end). Empty `google_analytics_4_measurement_id` if you don't use Google Analytics. All of the keys, and those in `gear.ini`, are described in [Configuration](../configuration.md).

## RabbitMQ and the background workers

These run uploads and projectR jobs outside of Apache. They are optional but recommended: without them, several large jobs at once can use up the server's memory.

1. Follow [the RabbitMQ setup](./rabbitmq.md).
2. Install the workers as described in [RabbitMQ Consumers](../services/rabbitmq_consumers.md#installing-services).

## Apache

Follow [the Apache setup](./apache.md). It needs the site's DNS name to point to this server, because it gets the HTTPS certificate. To do that it also needs the web ports open, so do the next section when it tells you to.

### Open the site to the public

Look up the server's address, and create a DNS record for your domain that points to it. On your own computer, in the terminal with the variables from the start:

```bash
gcloud compute addresses describe $VM-ip --project=$PROJECT --region=$REGION --format="value(address)"
```

If you restored a database from another server, first follow [Restoring a copy from another server](./mysql.md#restoring-a-copy-from-another-server), so that old logins and reset links don't work on the new one. Then open ports 80 and 443:

```bash
gcloud compute instances add-tags $VM --project=$PROJECT --zone=$ZONE --tags=gear-web
```

## Spatial viewer

Needed to display spatial datasets. Follow [Spatial Panel](../services/spatial.md#systemd-servers).

## Plotly image export

Install Chrome for kaleido so "Download image" and display thumbnails work. Follow [Plotly image export](./plotly_image_export.md).

## E-mail

The portal sends e-mail when users create an account or use the "forgot password" link, and to curators when an upload needs follow-up. It sends through an outside mail server (Gmail by default), so no mail software is needed on this one.

To use a Gmail account:

- Go to your Google Account settings and make sure 2-Step Verification is on
- Go to the [App Passwords page](https://myaccount.google.com/apppasswords)
- Give the password a name that identifies this server and click Create
- Put the account's address and the 16-character password in the `[email_sender]` section of `gear.ini`

Use a separate app password for each server, so you can revoke one without affecting the others. Changing the Google account's own password revokes all of them.

## Contact form

The contact form opens GitHub issues. Create a [fine-grained GitHub token](https://github.com/settings/personal-access-tokens/new) that has access only to the repositories that receive the issues, with the **Issues: Read and write** permission. Put it in `access_token` in the `[github]` section of `gear.ini`. The repositories are set in `www/cgi/create_github_issue.cgi`.

## Scheduled jobs

`bin/generate_intro_stats.py` pre-computes the statistics, "What's new" lists and study list shown on the intro page (`intro.html`), the featured studies on the home page (`index.html`) and the Studies page (`studies.html`). It reads the database using the credentials in `gear.ini` and writes `www/stats_archive/intro_stats.json`. Until it has run, those sections stay empty or hidden.

This schedules it daily at 3:15 AM as the Apache user. The `GIT_CONFIG` lines let that account read the history of a git checkout it doesn't own:

```bash
cd ~/git/gEAR
sudo install -d -o www-data -g www-data www/stats_archive
sudo tee /etc/cron.d/gear-intro-stats <<EOF
SHELL=/bin/sh
GIT_CONFIG_COUNT=1
GIT_CONFIG_KEY_0=safe.directory
GIT_CONFIG_VALUE_0=$PWD
15 3 * * * www-data cd $PWD/bin && /opt/bin/python3 generate_intro_stats.py 2>&1 | logger -t gear-intro-stats
EOF
```

Run it once now, and check that it wrote the file:

```bash
cd ~/git/gEAR/bin
sudo -u www-data env GIT_CONFIG_COUNT=1 GIT_CONFIG_KEY_0=safe.directory GIT_CONFIG_VALUE_0=$HOME/git/gEAR /opt/bin/python3 generate_intro_stats.py
ls -l ../www/stats_archive/intro_stats.json
```

`journalctl -t gear-intro-stats` shows the output of the daily runs, including warnings such as a `www/landing/<name>/study.json` it skipped because it was invalid. Rerun the script by hand after adding or editing a study's `study.json`, rather than waiting for the nightly run.

## Sass

Only needed to change theme colors between portal flavors (e.g. `www/css/gear-theme-purple.scss`).

Install Dart Sass 1.79.0 or newer, either via npm or a standalone release from <https://github.com/sass/dart-sass/releases>. Don't use Ubuntu's `ruby-sass` package, which is end-of-life.

```bash
# Change VER as needed
VER=1.83.4
cd /tmp
wget https://github.com/sass/dart-sass/releases/download/$VER/dart-sass-$VER-linux-x64.tar.gz
sudo tar -xzf dart-sass-$VER-linux-x64.tar.gz -C /opt
sudo ln -sf /opt/dart-sass/sass /usr/local/bin/sass
hash -r

cd ~/git/gEAR
sass www/css/gear-theme-purple.scss www/css/gear-theme-purple.css
```

Select the desired portal's brand colors in the SCSS before compiling; if multiple
sets are uncommented, the last set takes precedence. The compiled theme also exports
the primary color and a contrast-safe text color used for selected results.

## Data transfer

When moving from another server, copy the [database](./mysql.md#restoring-a-copy-from-another-server) and the contents of these folders under `www/`:

- `datasets`
- `datasets_epigenetic`
- `analyses`
- `carts`
- `projections`
- `img/dataset_previews`
- `uploads`, if there are unfinished uploads to keep

Then repeat the permissions loop in [Data folders](#data-folders).

If the old server may have been compromised, copy from a backup made before that, and copy only these folders. Don't bring over home folders, `gear.ini`, SSH keys, scheduled jobs, or Apache and systemd files.

## Final checks

Reboot, then confirm that everything came back by itself. All of the services you installed should be `active`, and `systemctl --failed` should list nothing:

```bash
systemctl is-active mysql apache2 rabbitmq-server gear-consumers.target spatial-panel
systemctl --failed
sudo rabbitmqctl list_queues name consumers
```

This lists the ports open to other machines. Expect only 80 and 443 (Apache), 22 (SSH), and 4369 and 25672 (RabbitMQ), and the firewall should block all but the first two:

```bash
sudo ss -ltnp | grep -vE '127\.0\.0\.|\[::1\]'
```

From your own computer, check that private files can't be downloaded. Both should print `403` or `404`:

```bash
curl -s -o /dev/null -w '%{http_code}\n' https://portal.example.org/gear.ini
curl -s -o /dev/null -w '%{http_code}\n' https://portal.example.org/.git/config
```

Then try the site in a browser: sign in, use "forgot password", open a dataset, run a projection, open a spatial dataset, use "Download image" on a plot, and send a contact message with a screenshot.
