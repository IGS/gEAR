"""
notebooks.py - Whether this portal offers Jupyter notebooks.

Portals without the resources to run JupyterHub turn notebooks off in gear.ini:

    [jupyterhub]
    enabled = 0

Notebooks are on when the setting (or the whole section) is missing, so portals
whose gear.ini predates it keep the feature.
"""

import sys
from configparser import ConfigParser

from gear.serverconfig import ServerConfig


def notebooks_enabled(config: ConfigParser | None = None) -> bool:
    """True unless gear.ini sets [jupyterhub] enabled to a false value (0, no, false, off)."""
    if config is None:
        config = ServerConfig().parse()
    try:
        return config.getboolean("jupyterhub", "enabled", fallback=True)
    except ValueError:
        value = config.get("jupyterhub", "enabled")
        print(f"gear.ini [jupyterhub] enabled = {value!r} is not 0 or 1; leaving notebooks on", file=sys.stderr)
        return True
