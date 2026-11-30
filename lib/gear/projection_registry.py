"""
projection_registry.py - Where saved projections live, and each dataset's list of them (#1143).

A projection is a pattern gene list projected onto a dataset. Each run's output is

    <web root>/cache/projections/by_dataset/<dataset_id>/<projection_id>.csv
    (plus <projection_id>_pval.csv for full NMF output)

and each dataset's runs are listed in that folder's projections.json, the registry:

    {"<gene list share ID>": [{"uuid": ..., "algorithm": ..., "zscore": ..., "num_common_genes": ...}]}

with one entry per gene list, algorithm and z-score choice. Older registries can also have
"cart.<share ID>" keys, entries with "is_pca" instead of "algorithm" or no "zscore", and
duplicate entries; the readers below handle all of these.

The registry is changed only under locked_registry(), and written with write_registry(), so
runs finishing at the same time can't lose each other's entries.
"""

import fcntl
import hashlib
import json
import os
import stat
import tempfile
import uuid
from contextlib import contextmanager
from pathlib import Path

# The projections folder, relative to the web root (www/). CGIs join it to their own web root.
PROJECTIONS_SUBDIR = Path("cache", "projections")
PROJECTIONS_ROOT = Path(__file__).resolve().parents[2] / "www" / PROJECTIONS_SUBDIR

REGISTRY_NAME = "projections.json"
LEGACY_KEY_PREFIX = "cart."


def projection_id(dataset_id: str, genecart_id: str, algorithm: str, zscore: bool) -> str:
    """
    The ID the Projection Tool gives a run of these options, the same as create_new_uuid in
    www/api/resources/projectr.py: an MD5 of "<dataset>-<gene list>-<algorithm>-<zscore>".
    """
    text = "-".join(map(str, (dataset_id, genecart_id, algorithm, zscore)))
    return str(uuid.UUID(hashlib.md5(text.encode("utf-8"), usedforsecurity=False).hexdigest()))


def normalize_config(config: dict) -> dict:
    """Fill in an old registry entry: "is_pca" instead of "algorithm", and no "zscore" (meaning false)."""
    if "algorithm" not in config and "is_pca" in config:
        config["algorithm"] = "pca" if config["is_pca"] == 1 else "nmf"
    config.setdefault("zscore", False)
    return config


def matching_configs(registry: dict, genecart_id: str, algorithm: str, zscore: bool) -> list:
    """
    The registry entries for this gene list, algorithm and z-score choice.

    Entries under the legacy "cart.<genecart_id>" key are included, and old-format entries are
    filled in first (normalize_config). There should be at most one entry, but older registries
    can have duplicates.
    """
    configs = registry.get(genecart_id, []) + registry.get(f"{LEGACY_KEY_PREFIX}{genecart_id}", [])
    return [config for config in map(normalize_config, configs)
            if config.get("algorithm") == algorithm and config["zscore"] == zscore]


def read_registry(registry_path: Path) -> dict:
    """
    Read a registry. A missing or empty file is an empty registry.

    Raises ValueError if the file isn't a valid registry: writing over it would lose its entries.
    """
    try:
        text = Path(registry_path).read_text()
    except FileNotFoundError:
        return {}
    try:
        registry = json.loads(text) if text.strip() else {}
    except json.JSONDecodeError as err:
        raise ValueError(f"{registry_path} is not valid JSON: {err}") from err
    if not isinstance(registry, dict):
        raise ValueError(f"{registry_path} is not a JSON object")
    return registry


def write_registry(registry: dict, registry_path: Path) -> None:
    """
    Write a registry.

    The JSON goes to a temporary file in the same folder, which then replaces the old file in one
    step, so a reader never sees a half-written file.
    """
    registry_path = Path(registry_path)
    # mkstemp makes the file readable by its owner only, so keep the old file's mode (or make a
    #  new file readable by all). Replacing the file needs write access to the folder, not the file.
    try:
        mode = stat.S_IMODE(registry_path.stat().st_mode)
    except FileNotFoundError:
        mode = 0o644

    fd, tmp_path = tempfile.mkstemp(dir=registry_path.parent, prefix=".projections.", suffix=".tmp")
    try:
        with os.fdopen(fd, "w") as fh:
            json.dump(registry, fh, ensure_ascii=False, indent=4)
        os.chmod(tmp_path, mode)
        os.replace(tmp_path, registry_path)
    except BaseException:
        Path(tmp_path).unlink(missing_ok=True)
        raise


@contextmanager
def locked_registry(registry_path: Path):
    """
    Hold an exclusive lock on a registry while it is read, changed and written back.

    Without it, two runs finishing at the same time on one dataset each write back what they
    read, and one run's entry is lost. The lock file is never deleted, so every process always
    locks the same file.
    """
    with open(f"{registry_path}.lock", "a") as lock_fh:
        fcntl.flock(lock_fh, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(lock_fh, fcntl.LOCK_UN)


def record_projection(registry_path: Path, genecart_id: str, config: dict) -> None:
    """
    Add a finished run to a dataset's registry, replacing any entry for the same gene list,
    algorithm and z-score choice. Entries under the legacy "cart.<genecart_id>" key move to the
    current key.

    Raises ValueError if the registry can't be read (see read_registry).
    """
    with locked_registry(registry_path):
        registry = read_registry(registry_path)
        configs = registry.pop(genecart_id, []) + registry.pop(f"{LEGACY_KEY_PREFIX}{genecart_id}", [])
        configs = [existing for existing in map(normalize_config, configs)
                   if not (existing.get("algorithm") == config["algorithm"]
                           and existing["zscore"] == config["zscore"])]
        registry[genecart_id] = configs + [config]
        write_registry(registry, registry_path)


def rename_gene_list(registry_path: Path, share_id: str, new_share_id: str) -> bool:
    """
    Move a gene list's entries (including its legacy "cart.<share_id>" key) to its new share ID.
    Only keys are changed: other gene lists, datasets and projection IDs may contain share_id as
    a substring. Returns whether the registry changed.

    Raises ValueError if the registry can't be read (see read_registry).
    """
    with locked_registry(registry_path):
        registry = read_registry(registry_path)
        old_keys = [key for key in (share_id, f"{LEGACY_KEY_PREFIX}{share_id}") if key in registry]
        if not old_keys:
            return False
        for key in old_keys:
            registry.setdefault(new_share_id, []).extend(registry.pop(key))
        write_registry(registry, registry_path)
        return True
