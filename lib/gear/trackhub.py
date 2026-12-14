"""
Track Hub utilities for copying and processing track data.
Shared between API and RabbitMQ consumers.
"""

import gzip
import ipaddress
import json
import os
import shlex
import shutil
import socket
import subprocess
import sys
import traceback
from pathlib import Path
from typing import Optional
from urllib.parse import urljoin, urlparse
from uuid import uuid4

import pyBigWig
import requests
from Bio import bgzf
from hub2gos import HubValidationError
from hub2gos import validate_track_contents as validate_track_files

VALID_TYPES = ["bigWig", "bigInteract", "bigBed", "hic", "vcfTabix"]
VALID_CONTAINER_TYPES = ["multiWig"]
# Track types whose file Gosling reads as uploaded, so its name must have an ending Gosling can read
# (.bw/.bigwig, .vcf.gz). bigBed and hic are converted at upload, so their original ending doesn't matter.
EXTENSION_CHECKED_TYPES = ("bigWig", "vcfTabix")


class TrackHubProcessingError(Exception):
    """
    Raised for track hub problems the user can act on themselves (e.g. a malformed
    hub/track definition, an unreachable or invalid data file). The message is shown
    to the user as-is, so it should be human-readable and actionable.

    Any other exception raised during processing is treated as an internal error and
    reported generically, asking the user to contact the gEAR team.
    """
    pass

# These are the fields that we will use for Gosling, though other fields will be preserved for compatibility with the UCSC Genome Browser.
# These are valid UCSC fields and will not include custom fields for Gosling (marked with "gos_").
HUB_FIELDS = ["hub", "shortLabel", "longLabel", "email", "useOneFile", "genome", "genomesFile"]
TRACK_FIELDS = ["track", "name", "type", "bigDataUrl", "shortLabel", "longLabel", "visibility", "color", "autoScale", "container", "parent"]

def write_status(
    status_file: Path,
    job_id: str,
    status: str,
    progress: int,
    completed_tracks: int,
    total_tracks: int,
    message: str = "",
    track_statuses: Optional[dict] = None,
) -> None:
    """Update status.json file with progress. Overwrites existing file."""
    status_data = {
        "job_id": job_id,
        "status": status,
        "progress": progress,
        "completed_tracks": completed_tracks,
        "total_tracks": total_tracks,
        "message": message,
        "track_statuses": track_statuses or {},
    }
    with open(status_file, 'w') as f:
        json.dump(status_data, f, indent=4)

def process_trackhub_synchronously(
    job_id: str,
    share_uid: str,
    staging_area: Path,
    status_file: Path,
    hub_json: dict,
    assembly: str,
    track_stanzas: list,
    hub_url: str,
    higlass_config: Optional[dict] = None,
    dry_run: bool = False,
) -> dict:
    """
    Process trackhub synchronously (blocking call).
    Used when RabbitMQ is not available.

    Returns:
        dict: Result with 'success' bool and 'message' string
    """
    processor = TrackHubProcessor(
        job_id=job_id,
        share_uid=share_uid,
        staging_area=staging_area,
        status_file=status_file,
        higlass_config=higlass_config or {},
        hub_url=hub_url
    )

    return processor.process(hub_json, assembly, track_stanzas, dry_run)

def fetch_trackdb_path(genomes_txt: str, assembly: str) -> str:
    """
    Extract the trackDb path for a specified genome assembly from UCSC genomes.txt format.

    Args:
        genomes_txt (str): The contents of a UCSC genomes.txt file as a string.
        assembly (str): The genome assembly identifier to search for (e.g., 'hg38', 'mm10').

    Returns:
        str: The trackDb path for the specified assembly.

    Raises:
        ValueError: If the assembly is not found or trackDb entry is missing.

    Notes:
        Each stanza starts with "genome <assembly>" and ends at a blank line; "trackDb" may be
        on any line of the stanza.
    """
    in_stanza = False
    for line in genomes_txt.splitlines():
        fields = line.split(None, 1)
        if not fields:
            in_stanza = False
            continue
        key = fields[0]
        value = fields[1].strip() if len(fields) > 1 else ""
        if key == "genome":
            in_stanza = value == assembly
        elif in_stanza and key == "trackDb" and value:
            return value

    raise ValueError(f"Assembly {assembly} not found in genomes.txt or trackDb entry is missing.")

def _is_safe_public_http_url(url: str) -> bool:
    """Return True if URL is HTTP(S) and resolves only to public IP addresses."""
    try:
        parsed = urlparse(url)
        if parsed.scheme not in ("http", "https") or not parsed.hostname:
            return False

        # Allow all URLs in development environment to facilitate testing with local servers.
        if os.getenv("ENVIRONMENT", "production").lower() == "development":
            return True

        host = parsed.hostname
        addrinfo = socket.getaddrinfo(host, None)

        for info in addrinfo:
            ip_str = info[4][0]
            ip_obj = ipaddress.ip_address(ip_str)
            if (
                ip_obj.is_private
                or ip_obj.is_loopback
                or ip_obj.is_link_local
                or ip_obj.is_multicast
                or ip_obj.is_reserved
                or ip_obj.is_unspecified
            ):
                return False

        return True
    except Exception:
        return False


def _normalize_track_dict(track: dict, resolve_urls: bool = False, trackdb_url: str = "") -> dict:
    """
    Normalize a track dictionary to consistent field names and formats.

    Args:
        track (dict): Raw track dictionary from parsing.
        resolve_urls (bool): Whether to resolve relative URLs (for trackDb parsing).
        trackdb_url (str): Base URL for resolving relative URLs.

    Returns:
        dict: Normalized track dictionary with consistent keys.
    """
    normalized = {}

    # Copy standard fields
    for key in TRACK_FIELDS:
        if key in track:
            normalized[key] = track[key]

    # Copy Gosling fields
    for key in track:
        if key.startswith("gos_"):
            normalized[key] = track[key]

    if "track" not in normalized:
        print(f"WARNING: Track stanza is missing 'track' field. Skipping track: {track}", file=sys.stderr)
        raise TrackHubProcessingError(
            f"One of the track stanzas in your hub is missing the required 'track' field: {track}. "
            "Please add a track name and try again."
        )

    # Normalize color format to rgb()
    if "color" in normalized and not normalized["color"].startswith("rgb("):
        normalized["color"] = f"rgb({normalized['color']})"

    # Container tracks don't have bigDataUrl, so we can return early
    if "container" in normalized and normalized["container"] in VALID_CONTAINER_TYPES:
        return normalized

    # Handle bigDataUrl with optional URL resolution
    if "bigDataUrl" in track:
        url = track["bigDataUrl"]
        if resolve_urls:
            # Resolve relative URLs
            if not url.startswith("http://") and not url.startswith("https://"):
                url = urljoin(trackdb_url, url)
            # Follow redirects only for safe public HTTP(S) URLs
            try:
                if _is_safe_public_http_url(url):
                    response = requests.head(url, allow_redirects=True, timeout=10)
                    if response.status_code == 200 and _is_safe_public_http_url(response.url):
                        url = response.url
                else:
                    print(
                        f"WARNING: Skipping unsafe URL resolution for track '{normalized.get('track')}': {url}",
                        file=sys.stderr,
                    )
            except Exception as e:
                print(f"WARNING: Could not resolve URL for track '{normalized.get('track')}': {e}", file=sys.stderr)
        normalized["bigDataUrl"] = url

    return normalized

def _parse_track_stanzas(lines, resolve_urls: bool = False, trackdb_url: str = "") -> list:
    """
    Internal helper to parse track stanzas from any line-based format.

    Handles the common pattern of parsing "track" blocks with consistent field extraction.
    Used by both trackDb.txt and hub.txt (useOneFile) parsers.

    Args:
        lines (list): Lines to parse (typically from splitlines()).
        resolve_urls (bool): Whether to resolve relative URLs.
        trackdb_url (str): Base URL for URL resolution.

    Returns:
        list: List of normalized track dictionaries.
    """
    track_list = []
    current_track = {}

    for line in lines:
        line = line.strip()

        # Ignore blank lines and comments
        if not line or line.startswith("#"):
            continue

        # Add any Gosling-specific fields to the current track.
        if line.startswith("gos_"):
            if current_track:
                current_track[line.split(" ", 1)[0]] = line.split(" ", 1)[1]
                continue

        # Start of new track stanza
        if line.startswith("track "):
            if current_track:
                track_list.append(_normalize_track_dict(current_track, resolve_urls, trackdb_url))
            current_track = {"track": line.split(" ", 1)[1]}

        # Parse track fields (only if we're inside a track stanza)
        elif current_track:
            for field in TRACK_FIELDS:
                if line.startswith(f"{field} "):
                    current_track[field] = line.split(" ", 1)[1]
                    break

    # Don't forget the last track
    if current_track:
        track_list.append(_normalize_track_dict(current_track, resolve_urls, trackdb_url))

    return track_list

def parse_tracks_from_trackdb(trackdb_txt: str, trackdb_url: str) -> list[dict]:
    """
    Parse track stanzas from a UCSC trackDb.txt file.

    Args:
        trackdb_txt (str): The contents of a UCSC trackDb.txt file.
        trackdb_url (str): The base URL of the trackDb.txt file (used to resolve relative URLs).

    Returns:
        list: A list of dictionaries, each representing a track with keys like 'track', 'type',
              'bigDataUrl', 'shortLabel', 'longLabel', 'color', 'visibility', etc.

    Example track dict:
        {
            "name": "P1HC_ATAC_1",
            "type": "bigWig",
            "bigDataUrl": "https://example.com/P1HC_ATAC_1.bigwig",
            "shortLabel": "ATAC-seq 1st replicate",
            "longLabel": "ATAC-seq 1st replicate",
            "color": "rgb(31,119,180)",
            "visibility": "dense",
        }
    """
    return _parse_track_stanzas(trackdb_txt.splitlines(), resolve_urls=True, trackdb_url=trackdb_url)

def parse_hub_from_file(hub_txt: str) -> tuple[dict, list[dict]]:
    """
    Parse hub.txt file in useOneFile mode into hub metadata and track stanzas.

    Args:
        hub_txt (str): The contents of a hub.txt file in useOneFile mode.

    Returns:
        tuple: (hub_dict, track_stanzas_list)
            - hub_dict: Dictionary with hub metadata (hub, shortLabel, longLabel, email, useOneFile, genome)
            - track_stanzas_list: List of track dictionaries

    Notes:
        In useOneFile mode, the hub.txt file contains both hub metadata and track definitions.
        Track stanzas begin with 'track <name>' and are separated by blank lines.
    """
    hub_json = {}
    track_list = []
    lines = hub_txt.splitlines()

    # Parse hub metadata and tracks
    for line in lines:
        line = line.strip()

        # Skip empty lines
        if not line:
            continue

        # Parse hub metadata
        for field in HUB_FIELDS:
            if line.startswith(f"{field} "):
                hub_json[field] = line.split(" ", 1)[1]
                break

        # If it's a track stanza, stop parsing hub metadata
        if line.startswith("track "):
            break

    # Parse track stanzas (rest of the file after hub metadata)
    track_start_idx = next(
        (i for i, l in enumerate(lines) if l.strip().startswith("track ")),
        len(lines)
    )
    track_list = _parse_track_stanzas(lines[track_start_idx:], resolve_urls=False, trackdb_url="")

    return hub_json, track_list

def download_large_file(url: str, destination: Path) -> None:
    """Download a large file from a URL using streaming to save memory."""
    try:
        # Get expected file size from server
        head_response = requests.head(url, timeout=10)
        head_response.raise_for_status()
        expected_size = int(head_response.headers.get('content-length', 0))

        # Check if file already exists and is complete
        if destination.is_file():
            actual_size = destination.stat().st_size
            if expected_size > 0 and actual_size == expected_size:
                print(
                    f"{destination} already exists and is complete ({actual_size} bytes). "
                    "Skipping download.",
                    file=sys.stderr,
                )
                return
            elif actual_size > 0 and actual_size < expected_size:
                print(
                    f"{destination} is incomplete ({actual_size}/{expected_size} bytes). "
                    "Redownloading...",
                    file=sys.stderr,
                )
                # Delete file to force redownload
                destination.unlink()

        # Download file
        with requests.get(url, stream=True) as response:
            response.raise_for_status()
            with open(destination, 'wb') as file:
                shutil.copyfileobj(response.raw, file)

        # Verify downloaded file size matches expected
        actual_size = destination.stat().st_size
        if expected_size > 0 and actual_size != expected_size:
            destination.unlink()
            raise TrackHubProcessingError(
                f"The file downloaded from {url} was incomplete (expected {expected_size} bytes, "
                f"got {actual_size} bytes). Please verify the URL serves the complete file "
                "reliably and try again."
            )
    except requests.exceptions.RequestException as e:
        raise TrackHubProcessingError(
            f"Could not download the file from {url}: {e}. Please verify this URL is correct, "
            "publicly accessible, and reliable, then try again."
        ) from e


def bigbed_to_bed(bigbed_path: Path, outdir_path: Path) -> str:
    """Convert a BigBed file to a BED file and compress it using BGZF."""
    bed_path = outdir_path / bigbed_path.with_suffix('.bed.gz').name
    if bed_path.is_file():
        print(f"{bed_path} already exists. Skipping conversion.", file=sys.stderr)
        return bed_path.as_posix()

    try:
        bb = pyBigWig.open(bigbed_path.as_posix())
        if not bb.isBigBed():
            bb.close()
            raise TrackHubProcessingError(
                f"{bigbed_path.name} does not appear to be a valid BigBed file, even though it "
                "was uploaded as one. Please verify the file format and try again."
            )

        with open(bed_path, 'w') as bed_out:
            for chrom, start, end, rest in bb.intervals():
                bed_line = f"{chrom}\t{start}\t{end}\t{rest}\n"
                bed_out.write(bed_line)

        bb.close()
        print(f"Converted {bigbed_path} to {bed_path}.", file=sys.stderr)
    except Exception as e:
        print(f"Error converting {bigbed_path} to bed: {e}", file=sys.stderr)
        raise

    try:
        gz_path = bed_path.with_suffix(bed_path.suffix + '.gz')
        with open(bed_path, 'rb') as f_in, bgzf.BgzfWriter(gz_path) as f_out:
            f_out.write(f_in.read())

        _create_tabix_indexed_file(gz_path, file_type="bed")
        bed_path.unlink()  # Clean up uncompressed version
        return gz_path.as_posix()
    except Exception as e:
        print(f"Error compressing and indexing {bed_path}: {e}", file=sys.stderr)
        raise


def index_vcf(vcf_path: Path) -> str:
    """
    Prepare an uploaded VCF for Gosling, which reads it with a tabix index (.tbi) next to it.

    The file is rewritten with BGZF compression, which tabix needs (a plain-gzipped .vcf.gz
    won't do), then indexed with tabix's VCF preset.

    Args:
        vcf_path (Path): The .vcf.gz file in the staging folder. Replaced in place.

    Returns:
        str: The path of the indexed .vcf.gz (the same file).

    Raises:
        OSError: If the file isn't gzip-compressed (gzip.BadGzipFile is an OSError).
        subprocess.CalledProcessError: If tabix fails, e.g. because the VCF isn't sorted.
    """
    # gzip reads both plain gzip and BGZF, so this also works for a file that is already BGZF
    bgzf_path = vcf_path.with_name(vcf_path.name + ".bgzf")
    with gzip.open(vcf_path, "rb") as f_in, bgzf.BgzfWriter(bgzf_path) as f_out:
        shutil.copyfileobj(f_in, f_out)
    bgzf_path.replace(vcf_path)

    _create_tabix_indexed_file(vcf_path, file_type="vcf")
    print(f"Indexed {vcf_path} with tabix.", file=sys.stderr)
    return vcf_path.as_posix()


def hic_to_mcool(hic_path: Path, outdir_path: Path) -> bool:
    """
    Convert a .hic file to a .mcool file using the hic2cool tool.

    Raises:
        TrackHubProcessingError: if the conversion fails, with the underlying reason
            (rather than silently returning False and losing that detail).
    """
    mcool_path = outdir_path / hic_path.with_suffix('.mcool').name
    # TODO: verify this conversion is complete.
    if mcool_path.is_file():
        print(f"{mcool_path} already exists. Skipping conversion.", file=sys.stderr)
        return True

    # NOTE: hic2cool writes to STDOUT, which will show in RabbitMQ message logs if using that.
    # `sudo journalctl -u gosling-upload-consumer.service -f`
    try:
        from hic2cool import hic2cool_convert
        hic2cool_convert(hic_path.as_posix(), mcool_path.as_posix(), 0)
        print(f"Converted {hic_path} to {mcool_path}.", file=sys.stderr)
        return True
    except Exception as e:
        print(f"Error converting {hic_path} to mcool: {e}", file=sys.stderr)
        raise TrackHubProcessingError(
            f"Could not convert {hic_path.name} from HIC to MCool: {e}. Please verify the "
            "uploaded file is a valid, uncorrupted .hic file and try again."
        )

def ingest_mcool_into_higlass(mcool_path: Path, config: dict, assembly: str) -> str:
    """Ingest a .mcool file into HiGlass and return the URL."""
    #TODO: Figure out a way to check this as a previously uploaded ingest
    file_uuid = uuid4()

    url = f"{config['higlass_hostname']}/api/v1/tilesets/"
    auth = (config['higlass_admin_user'], config['higlass_admin_pass'])

    try:
        # Ensure file stays open during the duration of the request.
        with open(mcool_path, 'rb') as f:
            # All parameters must be in 'files' dict for multipart/form-data
            # Non-file fields are sent as tuples (None, value)
            files = {
                'datafile': (mcool_path.as_posix(), f),
                'filetype': (None, 'cooler'),
                'datatype': (None, 'matrix'),
                'coordSystem': (None, assembly),
                'uid': (None, str(file_uuid)),
            }

            response = requests.post(url, auth=auth, files=files, timeout=660)  # timeout is slightly longer than server settings

            # Check for 504 Gateway Timeout specifically
            if response.status_code == 504:
                print(
                    f"HiGlass returned 504 Gateway Timeout. File may still be processing. "
                    f"Checking if file was ingested (UID: {file_uuid})...",
                    file=sys.stderr,
                )
                return check_higlass_url(config, file_uuid)

            response.raise_for_status()

        # Example response keys (JSON):
        # "uuid", "datafile", "filetype", "datatype", "name", "coordSystem", "coordSystem2",
        # "created", "project", "project_name", "description", "private"

        uid = response.json().get('uuid', None)
        if not uid:
            raise ValueError("Failed to retrieve UID from HiGlass response")

        print(f"Ingested {mcool_path} into HiGlass", file=sys.stderr)

        resp_url = f"{config['higlass_hostname']}/api/v1/tileset_info/?d={uid}"
        return resp_url
    except requests.HTTPError as e:
        # Catch other HTTP errors (400, 401, 403, 500, etc.)
        print(f"HTTP error ingesting {mcool_path} into HiGlass: {e}", file=sys.stderr)
        raise
    except requests.RequestException as e:
        print(f"Error ingesting {mcool_path} into HiGlass: {e}", file=sys.stderr)
        raise
    except Exception as e:
        print(f"Unexpected error ingesting {mcool_path} into HiGlass: {e}", file=sys.stderr)
        raise

def check_higlass_url(config, file_uuid) -> str:
    """
    Verify that a file was ingested into HiGlass despite an ingestion timeout.

    Args:
        config (dict): HiGlass config with hostname and admin credentials.
        file_uuid (str): Tileset UID to check.

    Returns:
        str: The tileset_info URL if the tileset exists.

    Raises:
        Exception: If the tileset cannot be verified.
    """
    try:
        auth = (config['higlass_admin_user'], config['higlass_admin_pass'])
        check_url = f"{config['higlass_hostname']}/api/v1/tileset_info/?d={file_uuid}"
        check_response = requests.get(check_url, auth=auth, timeout=10)
        if check_response.status_code == 200:
            print(
                f"File was successfully ingested despite timeout. UID: {file_uuid}",
                file=sys.stderr,
            )
            return check_url
    except Exception as check_error:
        print(f"Failed to verify ingestion: {check_error}", file=sys.stderr)
    raise Exception(f"File ingestion likely failed and timed out. UID: {file_uuid}")

def delete_higlass_tileset(tileset_uid: str, config: dict) -> bool:
    """Attempt to delete a tileset from HiGlass."""
    try:
        url = f"{config['higlass_hostname']}/api/v1/tilesets/{tileset_uid}/"
        auth = (config['higlass_admin_user'], config['higlass_admin_pass'])
        response = requests.delete(url, auth=auth, timeout=30)

        if response.status_code in [204, 200]:
            print(f"Deleted HiGlass tileset {tileset_uid}", file=sys.stderr)
            return True
        else:
            print(
                f"Failed to delete HiGlass tileset {tileset_uid}: {response.status_code}",
                file=sys.stderr,
            )
            return False
    except Exception as e:
        print(f"Error deleting HiGlass tileset {tileset_uid}: {e}", file=sys.stderr)
        return False

def _create_tabix_indexed_file(bgzipped_path: Path, file_type: str = "bed") -> None:
    """
    Tabix-index a BGZF-compressed genomic file, writing <file>.tbi next to it.

    Args:
        bgzipped_path (Path): The file to index.
        file_type (str): "bed" or "vcf". A VCF uses tabix's VCF preset alone: BED's column
            options (-s 1 -b 2 -e 3) would give a wrong index. "-f" replaces an index left over
            from an earlier attempt, which would no longer match the rewritten file.
    """
    if file_type == "vcf":
        tabix_cmd = f"tabix -f -p vcf {shlex.quote(bgzipped_path.as_posix())}"
    else:
        tabix_cmd = f"tabix -s 1 -b 2 -e 3 -p {file_type} {shlex.quote(bgzipped_path.as_posix())}"
    subprocess.run(shlex.split(tabix_cmd), check=True)


def validate_hub_contents(hub_json: dict, track_stanzas: list) -> None:
    """
    Validate hub and track configurations.

    Raises:
        TrackHubProcessingError: with a specific, human-readable reason if validation
            fails. Returns None (no exception) if everything is valid.
    """
    required_hub_fields = ["hub", "shortLabel", "longLabel", "email", "useOneFile", "genome"]
    for field in required_hub_fields:
        if field not in hub_json:
            raise TrackHubProcessingError(
                f"Your hub is missing the required '{field}' field. Please add it and try again."
            )

    for track in track_stanzas:
        required_track_fields = ["track", "type", "shortLabel", "longLabel", "visibility"]
        exclusive_track_fields = ["bigDataUrl", "container"]
        for field in required_track_fields:
            if field not in track:
                raise TrackHubProcessingError(
                    f"One of your tracks is missing the required '{field}' field: {track}. "
                    "Please add it and try again."
                )
        # Must have one of the exclusive fields (bigDataUrl for data tracks, container for container tracks)
        if not any(field in track for field in exclusive_track_fields):
            raise TrackHubProcessingError(
                f"Track '{track['track']}' must have either a 'bigDataUrl' (for a data track) or "
                "a 'container' field (for a grouping track). Please add one and try again."
            )
        if track["type"] not in VALID_TYPES:
            raise TrackHubProcessingError(
                f"Track '{track['track']}' has an unsupported type '{track['type']}'. Supported "
                f"types are: {', '.join(VALID_TYPES)}. Please correct the track type and try again."
            )

        # Currently we only support container type "multiwig", which is for grouping bigWig tracks.
        if "container" in track:
            # Remove container if it's null to avoid confusion
            if track["container"] is None:
                track.pop("container")
            else:
                if track["container"] not in VALID_CONTAINER_TYPES:
                    raise TrackHubProcessingError(
                        f"Track '{track['track']}' has an unsupported container type "
                        f"'{track['container']}'. Supported container types are: "
                        f"{', '.join(VALID_CONTAINER_TYPES)}. Please correct it and try again."
                    )

        # If "parent" is in track, ensure the referenced parent track exists and is a container
        if "parent" in track:
            parent_name = track["parent"]
            # If parent is null or empty, treat it as no parent
            if parent_name is None:
                track.pop("parent")
            else:
                parent_track = next((t for t in track_stanzas if t.get("track") == parent_name), None)
                if not parent_track:
                    raise TrackHubProcessingError(
                        f"Track '{track['track']}' references a parent track '{parent_name}' that "
                        "doesn't exist in this hub. Please check the 'parent' field and try again."
                    )
                if "container" not in parent_track or parent_track["container"] not in VALID_CONTAINER_TYPES:
                    raise TrackHubProcessingError(
                        f"Track '{track['track']}' references parent '{parent_name}', but that "
                        "track isn't a valid container track. Please check the 'parent' field and "
                        "try again."
                    )

        # if human assembly, disallow VCF and HIC types for privacy reasons
        if hub_json.get("genome", "").lower() in ["hg19", "hg38"] and track["type"] in ["vcfTabix", "hic"]:
            raise TrackHubProcessingError(
                f"Track '{track['track']}' has type '{track['type']}', which is not allowed for "
                "human genome assemblies due to privacy/data-sharing restrictions. Please remove "
                "this track or use a non-human assembly."
            )

        # Gosling can't read a bigInteract file directly: it reads a HiGlass "beddb" tileset, given in gos_url.
        # Until gEAR converts bigInteract files at upload, a track without one can't be drawn.
        if track["type"] == "bigInteract" and not track.get("gos_url"):
            raise TrackHubProcessingError(
                f"Track '{track['track']}' (bigInteract) needs a 'gos_url' pointing to a HiGlass beddb "
                "tileset, because gEAR can't display bigInteract files directly yet. Please add a "
                "gos_url or remove this track and try again."
            )

    # Refuse files Gosling can't read by their ending, instead of skipping them every time the dataset
    # is viewed. An uploaded file is checked by its name, since its bigDataUrl is still empty here.
    file_names = {
        track["track"]: track["uploadedFileName"] for track in track_stanzas if track.get("uploadedFileName")
    }
    try:
        validate_track_files(track_stanzas, allowed_types=VALID_TYPES,
                             check_extensions=EXTENSION_CHECKED_TYPES, file_names=file_names)
    except HubValidationError as e:
        raise TrackHubProcessingError(str(e)) from e


class TrackHubProcessor:
    """Process track hub downloads and conversions."""

    def __init__(
        self,
        job_id: str,
        share_uid: str,
        staging_area: Path,
        status_file: Path,
        higlass_config: Optional[dict] = None,
        hub_url: str = ""
    ):
        self.job_id = job_id
        self.share_uid = share_uid
        self.staging_area = staging_area
        self.status_file = status_file
        self.higlass_config = higlass_config or {}
        self.hub_url = hub_url
        if not self.hub_url:
            # Server misconfiguration (hub_url comes from server config, not user input). Some
            # callers already guard against this before constructing this class, but not all do —
            # write the error status here too so the job never gets stuck silently mid-"processing"
            # from the user's point of view.
            message = (
                "Internal error: no hub URL was configured for this upload job. Please contact "
                f"the gEAR team to resolve this issue (share ID: {self.share_uid})."
            )
            write_status(self.status_file, self.job_id, "error", 0, 0, 0, message)
            raise ValueError(message)

        self.staging_area.mkdir(parents=True, exist_ok=True)

    def update_status(
        self,
        status: str,
        progress: int,
        completed_tracks: int,
        total_tracks: int,
        message: str = "",
        track_statuses: Optional[dict] = None,
    ) -> None:
        """
        Write the current job status to this processor's status file.
        """
        write_status(
            self.status_file,
            self.job_id,
            status,
            progress,
            completed_tracks,
            total_tracks,
            message,
            track_statuses,
        )

    def process(
        self,
        hub_json: dict,
        assembly: str,
        track_stanzas: list,
        dry_run: bool = False,
    ) -> dict:
        """
        Process trackhub: download files, convert formats, ingest into HiGlass.
        Returns result dict with success status and message.
        """

        total_tracks = len(track_stanzas)
        track_statuses = {}
        ingested_tilesets = []  # Track successfully ingested tilesets for cleanup

        try:

            # Initialize status
            self.update_status(
                "processing",
                0,
                0,
                total_tracks,
                "Starting track hub processing...",
                track_statuses,
            )

            # Ensure oneFile mode
            if not hub_json.get("useOneFile", "") == "on":
                hub_json["useOneFile"] = "on"
            hub_json["genome"] = assembly
            hub_json.pop("genomesFile", None)

            # Validate (raises TrackHubProcessingError with a specific reason if invalid)
            validate_hub_contents(hub_json, track_stanzas)

            # Write hub.txt as a standard hub file (without trackDb.txt) for processing.
            # Add an extra newline before and after the "genome" tag.
            dest_hub = self.staging_area / "hub.txt"
            if not dry_run:
                with open(dest_hub, 'w', buffering=1) as f:
                    # If "extraKeys" exists, unpack the key/value pairs to write
                    # These are probably extra UCSC TrackHub properties that were not required in Gosling
                    extra = hub_json.get("extraKeys", {})
                    if isinstance(extra, dict):
                        for key, value in extra.items():
                            if (
                                not key
                                or key in HUB_FIELDS  # Don't write extra keys that conflict with standard hub fields
                                or value is None
                                or value == ""
                            ):
                                continue
                            hub_json[key] = value
                    hub_json.pop("extraKeys", None)

                    for key, value in hub_json.items():
                        if key == "genome":
                            f.write("\n")
                        f.write(f"{key} {value}\n")
                        # tracks will fill out the extra newline

            # Process each track
            completed = 0
            for idx, track in enumerate(track_stanzas):
                track_name = track.get("shortLabel", f"Track {idx + 1}")
                track_statuses[track_name] = "downloading"

                self.update_status(
                    "processing",
                    int((idx / total_tracks) * 100),
                    completed,
                    total_tracks,
                    f"Downloading {track_name}...",
                    track_statuses,
                )

                if "container" in track:
                    # Container tracks don't have bigDataUrl and don't require downloading
                    track_statuses[track_name] = "completed"
                    continue

                big_data_url = track.get("bigDataUrl", "").strip()
                uploaded_file_name = track.get("uploadedFileName")
                print(f"Processing track '{track_name}' with bigDataUrl: '{big_data_url}' and uploadedFileName: '{uploaded_file_name}'", file=sys.stderr)
                if big_data_url:
                    # Validate URL is reachable
                    try:
                        response = requests.head(big_data_url, timeout=10)
                        response.raise_for_status()
                    except requests.RequestException as e:
                        raise TrackHubProcessingError(
                            f"Could not reach the URL for track '{track_name}' ({big_data_url}): "
                            f"{e}. Please verify the URL is correct and publicly accessible, "
                            "then try again."
                        )

                    # Download, naming the file from the URL path (a query string is not part of the name)
                    file_name = Path(urlparse(big_data_url).path).name
                    if not file_name:
                        raise TrackHubProcessingError(
                            f"The URL for track '{track_name}' ({big_data_url}) doesn't end with a "
                            "file name. Please point bigDataUrl at the data file and try again."
                        )
                    dest_path = self.staging_area / file_name
                    if not dry_run:
                        download_large_file(big_data_url, dest_path)
                elif uploaded_file_name:
                    # File was already saved to staging area during request handling
                    dest_path = self.staging_area / uploaded_file_name
                    if not dest_path.is_file() and not dry_run:
                        raise TrackHubProcessingError(
                            f"The uploaded file for track '{track_name}' could not be found on the "
                            "server. This is usually a transient upload issue — please try "
                            "re-uploading your hub. If it keeps happening, contact the gEAR team "
                            f"and reference share ID {self.share_uid}."
                        )
                    # File is already in place, no need to save again

                    track.pop("uploadedFileName", None)
                else:
                    raise TrackHubProcessingError(
                        f"Track '{track_name}' has no data file — it's missing both a 'bigDataUrl' "
                        "and an uploaded file. Please provide a data URL or upload a file for this "
                        "track and try again."
                    )


                # Update bigDataUrl to point to a remote reference.
                track["bigDataUrl"] = f"{self.hub_url}/{dest_path.name}"
                track_statuses[track_name] = "downloaded"

                # Convert based on type
                if track["type"] == "bigBed":
                    track_statuses[track_name] = "converting"
                    self.update_status(
                        "processing",
                        int((idx / total_tracks) * 100),
                        completed,
                        total_tracks,
                        f"Converting {track_name} (bigBed → BED)...",
                        track_statuses,
                    )
                    if not dry_run:
                        try:
                            bed_path = bigbed_to_bed(dest_path, self.staging_area)
                            # Serve the BED file from the hub folder, like bigDataUrl. The staging
                            # folder (with the .bed.gz and its .tbi) becomes the hub folder when the
                            # upload is finalized.
                            track["gos_url"] = f"{self.hub_url}/{Path(bed_path).name}"
                        except TrackHubProcessingError:
                            raise
                        except Exception as e:
                            raise TrackHubProcessingError(
                                f"Could not convert track '{track_name}' from BigBed to BED: {e}. "
                                "Please verify the uploaded file is a valid, uncorrupted BigBed "
                                "file and try again."
                            )

                elif track["type"] == "vcfTabix":
                    track_statuses[track_name] = "converting"
                    self.update_status(
                        "processing",
                        int((idx / total_tracks) * 100),
                        completed,
                        total_tracks,
                        f"Indexing {track_name} (VCF → tabix index)...",
                        track_statuses,
                    )
                    if not dry_run:
                        try:
                            vcf_path = index_vcf(dest_path)
                            # Like bigBed: served from the hub folder, with its .tbi next to it
                            track["gos_url"] = f"{self.hub_url}/{Path(vcf_path).name}"
                        except Exception as e:
                            raise TrackHubProcessingError(
                                f"Could not index track '{track_name}' as a VCF: {e}. Please make sure "
                                "the file is a VCF sorted by chromosome and position and compressed with "
                                "bgzip (for example with 'bcftools sort -Oz'), then try again."
                            ) from e

                elif track["type"] == "hic":
                    track_statuses[track_name] = "converting"
                    self.update_status(
                        "processing",
                        int((idx / total_tracks) * 100),
                        completed,
                        total_tracks,
                        f"Converting {track_name} (HIC → MCool)...",
                        track_statuses,
                    )
                    if not dry_run:
                        hic_to_mcool(dest_path, self.staging_area)

                        track_statuses[track_name] = "ingesting"
                        self.update_status(
                            "processing",
                            int((idx / total_tracks) * 100),
                            completed,
                            total_tracks,
                            f"Ingesting {track_name} into HiGlass...",
                            track_statuses,
                        )

                        print(f"Ingesting {track_name} into HiGlass...", file=sys.stderr)
                        mcool_path = self.staging_area / dest_path.with_suffix('.mcool').name
                        try:
                            higlass_url = ingest_mcool_into_higlass(
                                mcool_path, self.higlass_config, assembly
                            )
                            tileset_uid = higlass_url.split("d=")[-1]
                            ingested_tilesets.append(tileset_uid)
                            track['gos_url'] = higlass_url

                        except Exception:
                            traceback.print_exc()
                            print(
                                f"Ingestion failed for {track_name}. Cleaning up...",
                                file=sys.stderr,
                            )
                            raise

                track_statuses[track_name] = "completed"
                completed += 1

            # append track info to hub.txt (useOneFile on)
            if not dry_run:
                with open(dest_hub, 'a', buffering=1) as f:
                    for track in track_stanzas:
                        f.write("\n")

                        # NOTE: Tracks with the "parent" attribute could be indented but it isn't required. We could do this in the future though.

                        # If "extraKeys" exists, unpack the key/value pairs to write
                        # These are probably extra UCSC TrackHub properties that were not required in Gosling
                        extra = track.get("extraKeys", {})
                        if isinstance(extra, dict):
                            for key, value in extra.items():
                                if (
                                    not key
                                    or key in TRACK_FIELDS  # Don't write extraKeys that conflict with standard fields
                                    or value is None
                                    or value == ""
                                ):
                                    continue
                                track[key] = value
                        track.pop("extraKeys", None)

                        for key, value in track.items():
                            f.write(f"{key} {value}\n")

            self.update_status(
                "complete",
                100,
                completed,
                total_tracks,
                "Track hub processed successfully",
                track_statuses,
            )

            return {"success": True, "message": "Track hub processed successfully"}

        except TrackHubProcessingError as e:
            print(f"Error processing track hub ID {self.job_id}: {e}", file=sys.stderr)

            # Clean up ingested tilesets on failure
            if ingested_tilesets and self.higlass_config:
                print(
                    f"Cleaning up {len(ingested_tilesets)} ingested tileset(s)...",
                    file=sys.stderr,
                )
                for tileset_uid in ingested_tilesets:
                    delete_higlass_tileset(tileset_uid, self.higlass_config)

            message = str(e)
            self.update_status("error", 0, 0, total_tracks, message, track_statuses)
            return {"success": False, "message": message}

        except Exception as e:
            traceback.print_exc()
            print(f"Error processing track hub ID {self.job_id}: {e}", file=sys.stderr)

            # Clean up ingested tilesets on failure
            if ingested_tilesets and self.higlass_config:
                print(
                    f"Cleaning up {len(ingested_tilesets)} ingested tileset(s)...",
                    file=sys.stderr,
                )
                for tileset_uid in ingested_tilesets:
                    delete_higlass_tileset(tileset_uid, self.higlass_config)

            message = (
                "An unexpected internal error occurred while processing this track hub. Please "
                f"contact the gEAR team to resolve this issue (share ID: {self.share_uid}). "
                f"(Technical details: {e})"
            )
            self.update_status("error", 0, 0, total_tracks, message, track_statuses)
            return {"success": False, "message": message}