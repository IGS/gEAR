# MySQL configuration notes for gEAR instances

This document is intended to capture all the customizations to the mysql config files needed for a gEAR instance to operate properly.

## Installation

Two options are given below. Use the first if the server has a separate data disk, and the second if everything lives on one disk.

### With a separate data disk

These steps keep MySQL's files on the data disk while MySQL still sees them at the default path, `/var/lib/mysql`. Because the path doesn't change, neither the MySQL configuration nor its AppArmor profile needs editing.

They assume the data disk is already formatted and mounted at `/mnt/disks/datastore`, as described in [the new server setup](./new_server.md). Do them **before** installing MySQL. If MySQL is already installed, don't follow these steps as written: mounting over `/var/lib/mysql` hides the existing databases.

1. Create the MySQL account and its folder on the data disk. Making the account first lets the folder have the right owner before the install.

    ```bash
    sudo addgroup --system mysql
    sudo adduser --system --disabled-login --ingroup mysql --no-create-home \
        --home /nonexistent --gecos "MySQL Server" --shell /bin/false mysql

    sudo mkdir -p /mnt/disks/datastore/mysql /var/lib/mysql
    sudo chown mysql:mysql /mnt/disks/datastore/mysql
    sudo chmod 750 /mnt/disks/datastore/mysql
    ```

2. Bind-mount that folder at `/var/lib/mysql` on every boot. Run the first command only once, since it adds a line to `/etc/fstab` each time.

    ```bash
    echo '/mnt/disks/datastore/mysql /var/lib/mysql none bind,nofail,x-systemd.requires-mounts-for=/mnt/disks/datastore 0 0' | sudo tee -a /etc/fstab
    sudo systemctl daemon-reload
    sudo mount /var/lib/mysql
    findmnt /var/lib/mysql
    ```

    `findmnt` should print a line for `/var/lib/mysql`. If it doesn't, stop and fix that before continuing.

3. Keep MySQL from starting if the data disk is missing. Otherwise it could start without your data.

    ```bash
    sudo mkdir -p /etc/systemd/system/mysql.service.d
    printf '[Unit]\nRequiresMountsFor=/var/lib/mysql\nAssertPathIsMountPoint=/var/lib/mysql\n' | sudo tee /etc/systemd/system/mysql.service.d/datastore.conf
    sudo systemctl daemon-reload
    ```

4. Install MySQL.

    ```bash
    sudo apt install mysql-server
    ```

5. Check it, then reboot and check it again to confirm everything comes back on its own.

    ```bash
    systemctl is-active mysql
    sudo mysql -e "SELECT VERSION(), @@datadir, @@bind_address;"
    sudo du -sh /mnt/disks/datastore/mysql
    ```

    Expect `active`, a data directory of `/var/lib/mysql/`, a bind address of `127.0.0.1` (only programs on this server can connect), and a folder that isn't empty.

### With a single disk

    sudo apt install mysql-server

### Root access

Ubuntu sets up MySQL so that its `root` user has no password and only works for someone with `sudo` on the server (`sudo mysql`). Leave it that way: there is no password to steal, and gEAR uses its own, less powerful account.

## Set up the initial database

You can name the database something other than `gear_portal`, as long as `name` in the `[database]` section of `gear.ini` matches.

### New portals

The schema is in [create_schema.sql](../../../create_schema.sql):

```bash
sudo mysql -e "CREATE DATABASE gear_portal"
cd ~/git/gEAR
sudo mysql gear_portal < create_schema.sql
```

The schema adds one admin account, `admin@localhost`. It has no usable password, so nobody can sign in to it.

Once the site is running, create your own account on it and make it an admin:

```bash
sudo mysql gear_portal -e "UPDATE guser SET is_admin=1 WHERE email='you@example.org'"
```

### Restoring a copy from another server

On the old server, make a dump of only gEAR's database. Don't use `--all-databases`, which would bring the old MySQL accounts along:

```bash
(umask 077; sudo mysqldump --single-transaction --quick --no-tablespaces gear_portal | gzip > ~/gear_portal.sql.gz)
```

Copy it to the new server, for example with `gcloud compute scp`. Load it there:

```bash
sudo mysql -e "CREATE DATABASE gear_portal"
zcat ~/gear_portal.sql.gz | sudo mysql gear_portal
```

The dump holds users' e-mail addresses and password hashes, so delete every copy of it afterwards.

If the old database predates some schema changes, apply the ones it lacks from `bin/migrations/`. Each file can be run only once, so check first. This lists `pi_name` if `390_dataset_metadata_v2.sql` was applied, and `join_code` if `lab_groups.sql` was:

```bash
sudo mysql -e "SELECT table_name, column_name FROM information_schema.columns WHERE table_schema='gear_portal' AND ((table_name='dataset' AND column_name='pi_name') OR (table_name='ggroup' AND column_name='join_code'))"
```

```bash
cd ~/git/gEAR
sudo mysql gear_portal < bin/migrations/390_dataset_metadata_v2.sql
sudo mysql gear_portal < bin/migrations/lab_groups.sql
```

Then widen the password column. This one is safe to run again:

```bash
sudo mysql gear_portal < ~/git/gEAR/bin/migrations/guser_pass_length.sql
```

Sign-ins and password reset links are stored in the database, so ones from the old server also work on the new one. Clear them before opening the site. This signs everyone out and makes reset links from older e-mails stop working:

```bash
sudo mysql gear_portal -e "DELETE FROM user_session; UPDATE guser SET help_id = HEX(RANDOM_BYTES(16))"
```

Don't use MySQL's `UUID()` for `help_id`. It is based on the time, so someone who gets their own reset link could work out other users' links.

If the old server may have been compromised, look for admin and curator accounts you don't recognize, then expire all passwords as described next:

```bash
sudo mysql gear_portal -e "SELECT id, user_name, email, is_admin, is_curator, date_created FROM guser WHERE is_admin=1 OR is_curator=1"
```

### Expiring all passwords

Do this if someone may have copied the database. It makes every user set a new password, removes the old password hashes, signs everyone out and cancels all reset links. All three changes are needed, because copied sessions and reset links would still let someone in. The old hashes can't be recovered afterwards.

First check that the reset e-mails work: `domain_url` in `site_domain_prefs.json` must be the site's public address, because the reset links use it, and [sending e-mail](./new_server.md) must be set up. Then run:

```bash
sudo mysql gear_portal -e "START TRANSACTION; UPDATE guser SET pass = '-1', help_id = HEX(RANDOM_BYTES(16)); DELETE FROM user_session; COMMIT"
```

Users who then try to sign in are told that their password has expired and are sent to the reset form.

## Database user and gear.ini

This creates gEAR's MySQL account with a random password and saves the password in a new `gear.ini`, without showing it. It stops if `gear.ini` already exists. Paste it as one block:

```bash
(
set -e
cd ~/git/gEAR
test ! -e gear.ini || { echo "gear.ini already exists, stopping"; exit 1; }
PW=$(openssl rand -hex 24)
printf "CREATE USER 'gear'@'localhost' IDENTIFIED BY '%s'; GRANT SELECT, INSERT, UPDATE, DELETE ON gear_portal.* TO 'gear'@'localhost';\n" "$PW" | sudo mysql
install -m 600 gear.ini.template gear.ini
sed -i "/^\[database\]/,/^\[/ s|^password *=.*|password = $PW|" gear.ini
sudo chgrp www-data gear.ini
chmod 640 gear.ini
echo "database user and gear.ini created"
)
```

The Apache user (`www-data`) must be able to read `gear.ini`, and other accounts must not. If it is missing or unreadable, gEAR doesn't say so: you get errors such as `KeyError: 'dataset_uploader'` later. This prints the section names, but no passwords:

```bash
sudo -u www-data python3 -c "import configparser,sys; c=configparser.ConfigParser(); c.read_file(open(sys.argv[1])); print(c.sections())" ~/git/gEAR/gear.ini
```

The other settings are described in [Configuration](../configuration.md).
