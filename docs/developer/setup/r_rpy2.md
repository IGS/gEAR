# Setting up R, projectR, and the rpy2 module

Rather than using the OS' package manager to install R, we'll use the steps/script below to do it so we can more carefully control versioning.

## Prerequesites to install via apt

```bash
sudo apt -qq update
sudo DEBIAN_FRONTEND="noninteractive" apt -qq install -y --no-install-recommends \
  gfortran \
  libreadline-dev \
  xorg-dev \
  libbz2-dev \
  libcurl4-openssl-dev \
  libssl-dev \
  libxml2-dev \
  libfontconfig1-dev \
  libharfbuzz-dev \
  libfribidi-dev \
  libfreetype6-dev \
  libglpk-dev \
  libpng-dev \
  libtiff5-dev \
  libjpeg-dev \
  libwebp-dev \
  libgit2-dev \
  libuv1-dev \
  pandoc \
  tzdata \
  tmux
sudo apt -qq clean autoclean
sudo apt -qq autoremove -y
sudo rm -rf /var/lib/apt/lists/*
```

## Installing R

Run this to install R, Bioconductor, and projectR:

This compiles R and many packages, which takes a while. Run it in `tmux` so that it keeps going if you get disconnected (`tmux attach -t rbuild` brings it back):

```bash
tmux new -s rbuild
```

Then, from the gEAR root:

```bash
cd ./docker/
set -o pipefail
sudo bash ./install_R.sh 2>&1 | tee ~/install_R.log && echo "R INSTALL FINISHED"
```

### If install fails

I have observed "pak" installation failure as it relies on an "apt update" internally and will fail if that has errors.

Some possible fixes (based on errors encountered)

```bash
# Import the missing Google Cloud GPG key so APT can verify the Google repository
curl https://packages.cloud.google.com/apt/doc/apt-key.gpg | sudo gpg --dearmor -o /usr/share/keyrings/google-cloud-keyring.gpg
echo "deb [signed-by=/usr/share/keyrings/google-cloud-keyring.gpg] https://packages.cloud.google.com/apt google-cloud-ops-agent-$(. /etc/os-release && echo $VERSION_CODENAME)-all main" | sudo tee /etc/apt/sources.list.d/google-cloud-ops-agent.list

# Remove or Disable Broken RabbitMQ Repositories
sudo rm -f /etc/apt/sources.list.d/*rabbitmq*.list
```

Another fix is to ensure `options(pkg.sysreqs = FALSE)` in install_packages.R.  It is true for Docker installs but should be false for server installs.

`install_packages.R` pins the `BH` package (Boost headers) because BiocParallel doesn't compile with newer versions. If BiocParallel fails to compile, check that the pin is still there.

If R itself was built and only the packages failed, you don't need to build R again. From the `docker` directory, run `sudo Rscript --vanilla install_packages.R`.

### Let other programs find R's libraries

```bash
echo '/usr/local/lib/R/lib' | sudo tee /etc/ld.so.conf.d/libR.conf
sudo ldconfig
ldconfig -p | grep libR.so
```

The last command should print a line with `/usr/local/lib/R/lib/libR.so`.

### Check the R packages

```bash
Rscript --vanilla -e 'for (p in c("projectR","SJD","Seurat","Signac","rhdf5","anndataR")) { suppressPackageStartupMessages(library(p, character.only=TRUE)); cat(p, "ok\n") }'
```

## Installing rpy2

This needs the Python from [the Python setup](./python.md). From the gEAR root:

```bash
export PIP_USER=0 R_HOME=/usr/local/lib/R
/opt/bin/python3 -m pip install -r services/projectr/requirements.txt
```

Test it as the Apache user, which is what runs it:

```bash
cd /tmp
sudo -u www-data /opt/bin/python3 -c "from rpy2.robjects.packages import importr; importr('projectR'); importr('SJD'); print('rpy2 + projectR ok')"
```

## Running projectR on this server

In the `[projectR_service]` section of `gear.ini`:

```ini
cloud_run_enabled = 0
auth_enabled = 0
;; set this to 1 once RabbitMQ and the consumers are running
queue_enabled = 0
queue_host = localhost
```

Without the queue, projectR runs inside Apache, and several jobs at once can use up the server's memory. See [RabbitMQ](./rabbitmq.md).
