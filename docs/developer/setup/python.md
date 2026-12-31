# Python setup instructions

## Overview

These are instructions for setting up the Python environment, tested on Ubuntu 24.04.  Why not virtualenv or any
other isolated python environment?  You could, but for a committed
webserver that's an unnecessary layer.  Also, maybe I'm old-school, but
fixed paths have worked fine for decades.

```bash
    sudo apt -qq update
    sudo DEBIAN_FRONTEND="noninteractive" apt -qq install -y --no-install-recommends \
        apache2-dev \
        libffi-dev \
        libsqlite3-dev \
        libreadline-dev \
        libncursesw5-dev \
        libssl-dev \
        tk-dev \
        libgdbm-dev \
        libc6-dev \
        liblzma-dev \
        libbz2-dev \
        zlib1g-dev \
        libzstd-dev \
        uuid-dev \
        libpng-dev \
        libtiff5-dev \
        libjpeg-dev \
        libblosc-dev \
        libhdf5-dev \
        hdf5-helpers \
        hdf5-tools \
        libblas-dev \
        liblapack-dev \
        libcairo2-dev \
        libxml2-dev \
        libwebp-dev \
        libpcre2-dev \
        libicu-dev \
        libdeflate-dev \
        libssl3 \
        libgfortran5 \
        libuv1 \
        libhdf5-dev \
        pkg-config \
        llvm \
        cmake \
        apache2
    sudo apt -qq clean autoclean
    sudo apt -qq autoremove -y
    sudo rm -rf /var/lib/apt/lists/*

    export PYTHONV=3.14.4
    export PYTHON_MINORV=3.14

    sudo mkdir -p /opt/Python-${PYTHONV}
    sudo chown $USER /opt/Python-${PYTHONV}
    cd /tmp
    wget https://www.python.org/ftp/python/${PYTHONV}/Python-${PYTHONV}.tar.xz
    tar -xf Python-${PYTHONV}.tar.xz
    cd Python-${PYTHONV}/
    # LDFLAGS, CPPFLAGS, and PKG_CONFIG_PATH are needed to ensure the build process can find the lzma library and headers,
    # which are required for Python's lzma module.  Without these flags, the build process may fail to find lzma downstream.
    ./configure --prefix=/opt/Python-${PYTHONV} --enable-optimizations --enable-shared \
        LDFLAGS="-L/usr/lib/x86_64-linux-gnu" \
        CPPFLAGS="-I/usr/include" \
        PKG_CONFIG_PATH="/usr/lib/x86_64-linux-gnu/pkgconfig"
    make -j$(nproc)
    make install
    cd /tmp
    rm -rf Python-${PYTHONV}*

    # Let other programs, such as Apache, find Python's shared library
    sudo ln -sf /opt/Python-${PYTHONV}/lib/libpython${PYTHON_MINORV}.so.1.0 /usr/lib/
    sudo ldconfig

    sudo mkdir -p /opt/bin
    sudo ln -sfn /opt/Python-${PYTHONV}/bin/python3 /opt/bin/python3

    # Should print the version and "modules ok"
    /opt/bin/python3 -c "import sys, ssl, sqlite3, lzma, bz2, ctypes, readline, zlib; print(sys.version); print('modules ok')"

    cd /opt/Python-${PYTHONV}/bin

    # Disable user-installs to guarantee packages go into /opt/Python...
    export PIP_USER=0
```

## pip install option A (reqs file)

The requirements files hold the versions that have been tested. They are split up by service, and a server that runs everything needs all of them. From `/opt/Python-${PYTHONV}/bin`, with `<gear_root>` as the path to your gEAR checkout:

```bash
    ./python3 -m pip install --upgrade pip
    ./python3 -m pip install -r <gear_root>/docker/requirements.txt -r <gear_root>/services/spatial/requirements.txt -r <gear_root>/listeners/requirements.txt
```

If projectR or Seurat conversion will run on this server, [set up R](./r_rpy2.md) next. That guide then installs `services/projectr/requirements.txt`, which includes `rpy2` and needs R to be there first.

Check that the main packages load:

```bash
    /opt/bin/python3 -c "import numpy, pandas, scanpy, anndata, spatialdata, mysql.connector, flask, mod_wsgi; print('packages ok')"
```

Packages used only by the `bin/` utility scripts are kept apart in `docker/requirements-bin.txt`. They are optional; see [Optional packages for bin/ scripts](#optional-packages-for-bin-scripts).

## pip install option B (manual)

This list includes `rpy2`, so [set up R](./r_rpy2.md) first, or leave `rpy2` out.

NOTE: Some of the packages will indirectly install dask-expr, which is currently broken for spatialdata, with no intention of fixing. So it is necessary to uninstall dask-expr to avoid issues with spatialdata (<https://github.com/scverse/spatialdata/pull/570>)

NOTE 2: Really try to keep the requirements.txt in sync with the files below.  While you can use the file to do the installation, @jorvis prefers to have them explicitly listed here.

I cannot add comments to the bash code without breaking the command.  So consult the requirements.txt file in the "docker" directory for any comments pertaining to why a version was installed.

```bash
    ./pip3 install --upgrade pip
    ./pip3 install \
    aiohttp==3.14.4 \
    aiohttp_retry==2.9.1 \
    anndata==0.12.11 \
    biopython==1.87 \
    biothings-client==0.5.0 \
    cairosvg==2.9.1 \
    colorcet==3.1.0 \
    datashader==0.19.0 \
    Flask==3.1.3 \
    Flask-RESTful==0.3.9 \
    google-analytics-data==0.21.0 \
    google-auth==2.57.0 \
    gosling==0.3.0 \
    h11==0.16.0 \
    hic2cool==0.8.3 \
    httpcore==1.0.9 \
    httpx==0.28.1 \
    hub2gos==0.7.0 \
    itsdangerous==2.2.0 \
    hvplot==0.12.2 \
    jupyterlab==4.0.5 \
    jupyter==1.0.0 \
    kaleido==1.4.0 \
    leidenalg==0.10.2 \
    legacy-cgi==2.6.4 \
    llvmlite==0.47.0 \
    matplotlib==3.10.7 \
    mod-wsgi==6.0.6 \
    more_itertools==11.0.2 \
    mygene==3.2.2 \
    mysql-connector-python==9.7.0 \
    numba==0.65.0 \
    numpy==2.4.0 \
    openpyxl==3.1.5 \
    pandas==2.3.3 \
    panel==1.9.3 \
    Pillow==13.0.0 \
    pika==1.3.2 \
    pims==0.7.0 \
    plotly==6.6.0 \
    pybigwig==0.3.25 \
    requests==2.33.1 \
    rpy2==3.6.7 \
    scanpy==1.12.1 \
    scipy==1.17.1 \
    seaborn==0.13.2 \
    spatialdata==0.7.3 \
    spatialdata_io==0.7.1 \
    spatialpandas==0.5.0 \
    shadows==0.1a2 \
    tables==3.11.1 \
    watchfiles==1.1.1 \
    zarrs==0.2.3
    ./pip3 install git+https://github.com/adkinsrs/diffxpy.git@ffd828c280882ca98adc6e42c934625fab0011f6
```

### Optional packages for bin/ scripts

The packages below are used only by the one-off utility scripts in `bin/` (for example the annotation loaders) and by the offline data-generation scripts in `www/plugins/`. The website, API, CGI scripts and RabbitMQ consumers do not import them, so install them only on servers where you run those scripts. Keep this list in sync with `docker/requirements-bin.txt`, which notes the script that uses each package.

Several of these packages are used by only one older script that may be obsolete. Their versions were pinned to the latest release, which installs on Python 3.14 but has not been tested with that script. If one of those scripts fails, the pinned version may be the cause.

```bash
    ./pip3 install \
    apybiomart==0.5.3 \
    beautifulsoup4==4.15.0 \
    biocode==0.13.0 \
    colour==0.1.5 \
    gget==0.30.8 \
    htmlmin2==0.1.13 \
    XlsxWriter==3.3.5
```

* `htmlmin2` is a fork of `htmlmin` that provides the same `htmlmin` module. The original `htmlmin` does not build on Python 3.13 and newer, because it imports the removed `cgi` module.
* `filprofiler`, used by `bin/profile_single_projectr_tsne_run.py`, is left out: it has no Python 3.14 release and is no longer updated.

Do not forget to change out the old Python version in various files (i.e. systemd files, apache, etc.)

### After changing the Python version

Several places name the Python version. After installing a new one:

* Point `/opt/bin/python3` at it. The systemd units use that path.
* Regenerate Apache's `wsgi.load` with the new version's `mod_wsgi-express`, then restart Apache. See [Connect Apache to Python](./apache.md#connect-apache-to-python).
* Restart the consumers and `spatial-panel.service`.

## Gotchas

numba (used by scanpy) saves compiled code, by default in the folder it is installed in. The web server can't write there, and fails with `cannot cache function ... no locator available`. Don't make Python's folders writable to fix this, because anyone who broke into the website could then change the code that Python runs. Give numba and matplotlib a folder of their own instead:

```bash
    sudo install -d -o www-data -g www-data -m 750 /var/cache/gear /var/cache/gear/numba /var/cache/gear/matplotlib
```

`NUMBA_CACHE_DIR` and `MPLCONFIGDIR` point to it. They are set in three places: [Apache](./apache.md#cache-folders), the [RabbitMQ consumers](../services/rabbitmq_consumers.md#installing-services) and `systemd/spatial-panel.service`.

kaleido (Plotly image export) also needs a Chromium that the Apache user can run. Installing the package is not enough; see [Plotly image export](./plotly_image_export.md).

## Note about Flask

The Flask server is set to run with debug mode as False by default, but by setting the DEBUG environment variable to "True" you can change this (since the value is read from os.environ)
