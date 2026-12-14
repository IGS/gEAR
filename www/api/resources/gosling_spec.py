"""
gosling_spec.py - Build Gosling genome browser specs from UCSC track hubs.

Serves /plot/<dataset_id>/gosling in www/api/api.py. The hub's tracks (BigWig, bigBed,
BigInteract, VCF, Hi-C, multiWig) are turned into Gosling tracks by the hub2gos package
(https://pypi.org/project/hub2gos/). This module adds gEAR's layout around them: the gene
annotation track, the genome-wide and chromosome views, and the Panel A/B region view
zoomed to a requested gene.
"""

import ipaddress
import logging
import os
import re
import sys
from pathlib import Path
from urllib.parse import urlparse

import geardb
import gosling as gos
import requests
from flask import request
from flask_restful import Resource
from gear.colorblind import categorical_colors
from gear.trackhub import (
    fetch_trackdb_path,
    parse_hub_from_file,
    parse_tracks_from_trackdb,
)
from hub2gos import RenderOptions, build_tracks

from .common import ANNOTATION_BEDDB_UID, HIGLASS_URL

"""
NOTE: The "gos" documentation kind of sucks, and requires some trial and error to figure out where things go.
Generally you can make a data class type (i.e. BedData) and add that as a property to a gos.Track
There are some shorthand arrangement functions (i.e. gos.overlay) to combine tracks into a gos.View
The spec is validated against the JSON schema and will error if validation fails.  Building in JS only gives warnings.

The "gos" classes and functions also have a lot of UndefinedTypes, which the linter does not like.
Hence all the "type: ignore" statements in this API file.

Documentation at https://gosling-lang.github.io/gos/index.html (the search function is helpful to find examples)
"""

# Goals
# - Convert UCSC hub tracks to Gosling specs
# - Create a Gosling spec using files alone (no UCSC hub)
# - Provide a RESTful API for Gosling specs
# - Establish a structure for Gosling specs

# CONSTANTS
TWO_LEVELS_UP = 2  # Number of parent directories to go up
abs_path_www = Path(__file__).resolve().parents[TWO_LEVELS_UP]  # web-root dir
VIEW_PADDING = 10  # Padding between views
CONDENSED_WIDTH = 1200 - VIEW_PADDING * 2  # Width of the condensed view tracks
EXPANDED_WIDTH = 600 - VIEW_PADDING / 2  # Width of the left view tracks

CONDENSED_HEIGHT = 25  # Height for condensed tracks (25 is lowest height to still show axes)
EXPANDED_HEIGHT = 50  # Height for expanded tracks

# These files will be based on Ensembl's annotation naming structure, but sorted in chromosome order.
# I am adding a 2nd column of 1's to allow us to use the files in a "genomic" track.
ASSEMBLY_TO_CHROMSIZES_FILE = {
    "danRer10": "danRer10.chromInfo.txt",  # zebrafish
    "galGal6": "galGal6.chromInfo.txt",  # chicken
    "hg19": "hg19.chromInfo.txt",
    "hg38": "hg38.chromInfo.txt",
    "mm10": "mm10.chromInfo.txt",
    "mm39": "mm39.chromInfo.txt",
    "rn6": "rn6.chromInfo.txt",  # rat
    # "calJac3": "calJac3.chromInfo.txt", # marmoset
}

GENOMES_ROOT = "https://umgear.org/tracks/genomes/"


class _StderrHandler(logging.StreamHandler):
    """A StreamHandler that writes to whatever sys.stderr is when a message is logged, not when it was created."""

    @property
    def stream(self):
        return sys.stderr

    @stream.setter
    def stream(self, value):
        pass  # always sys.stderr


def _log_hub2gos_warnings() -> None:
    """
    Send hub2gos warnings (e.g. a track skipped because of its data URL) to stderr, which is
    Apache's error log, like the rest of this module's messages.

    hub2gos logs through the logging module and attaches only a NullHandler, so without this its
    messages are dropped. Safe to call more than once: the handler is added only once.
    """
    logger = logging.getLogger("hub2gos")
    if any(getattr(handler, "gear_handler", False) for handler in logger.handlers):
        return
    handler = _StderrHandler()
    handler.setLevel(logging.WARNING)
    handler.setFormatter(logging.Formatter("%(levelname)s (hub2gos): %(message)s"))
    handler.gear_handler = True  # marks the handler so a module reload doesn't add a second one
    logger.addHandler(handler)


_log_hub2gos_warnings()


def _fix_local_gos_urls(tracks: list[dict], hub_url: str) -> list[dict]:
    """
    Replace a gos_url that is a local file path with the hub folder URL plus the file name.

    Hubs uploaded before the upload pipeline wrote gos_url as a URL hold the converted BED
    file's path in the upload staging folder. That folder became the hub folder when the upload
    was finalized, so the file is served next to hub.txt. A gos_url that is already http(s),
    such as a HiGlass tileset URL, is left alone.

    Args:
        tracks (list[dict]): Track dictionaries from the hub. Changed in place.
        hub_url (str): URL of the hub.txt file.

    Returns:
        list[dict]: The same tracks.
    """
    hub_folder_url = hub_url.rsplit("/", 1)[0]
    for track in tracks:
        gos_url = track.get("gos_url")
        if gos_url and not gos_url.startswith(("http://", "https://")):
            track["gos_url"] = f"{hub_folder_url}/{Path(gos_url).name}"
    return tracks

def _validate_hub_url(hub_url: str) -> None:
    """
    Validate hub URL to prevent SSRF attacks.

    Args:
        hub_url (str): The hub URL to validate.

    Raises:
        ValueError: If URL is invalid or points to a disallowed host.
    """
    domain_url = geardb._read_domain_url()

    if not domain_url:
        raise ValueError("Domain URL not configured. Cannot process track hub.")

    # Build allowed domains list from configuration
    domain_hostname = urlparse(domain_url).hostname
    if not domain_hostname:
        raise ValueError("Domain URL is not a valid URL. Cannot process track hub.")
    allowed_domains = [domain_hostname.lower()]

    # Allow internal Docker service name in development only
    if os.getenv("ENVIRONMENT", "production").lower() == "development":
        allowed_domains.append("umgear.org")    # A lot of testable data is on the main gEAR server
        allowed_domains.extend(["web", "localhost", "127.0.0.1"])

    parsed = urlparse(hub_url)

    # Ensure scheme is http or https
    if parsed.scheme not in ["http", "https"]:
        raise ValueError("Invalid URL scheme. Only http and https are allowed.")

    hostname = parsed.hostname
    if not hostname:
        raise ValueError("Invalid URL: missing hostname.")
    host = hostname.lower()

    try:
        ip = ipaddress.ip_address(host)
    except ValueError:
        ip = None

    if ip is not None:
        # IP addresses must be listed exactly, e.g. a server with no DNS name yet, or 127.0.0.1 in development
        if str(ip) in allowed_domains:
            return
        if ip.is_private or ip.is_loopback or ip.is_link_local:
            raise ValueError(f"Access to private/internal IP address {hostname} is not allowed.")
        raise ValueError(f"Hub IP address '{hostname}' is not in the allowed list.")

    # Check against whitelist (case-insensitive): the domain itself or a subdomain of it
    if not any(host == d or host.endswith("." + d) for d in allowed_domains):
        raise ValueError(f"Hub domain '{hostname}' is not in the allowed list.")


def _fetch_tracks_from_hub(hub_url: str, assembly: str) -> list[dict]:
    """
    Fetch and parse tracks from a track hub, handling both useOneFile and traditional modes.

    Args:
        hub_url (str): URL to the hub.txt file.
        assembly (str): Genome assembly identifier (e.g., 'hg38', 'mm10').

    Returns:
        list[dict]: List of track dictionaries.

    Raises:
        requests.RequestException: If hub files cannot be retrieved.
        ValueError: If assembly not found or parsing fails.
    """

    # Validate hub URL before making any requests
    # Addresses https://github.com/IGS/gEAR/security/code-scanning/344
    try:
        _validate_hub_url(hub_url)
    except ValueError:
        raise

    # Fix for Docker
    if os.environ.get("ENVIRONMENT", "production").lower() == "development" and hub_url.startswith("http://localhost:8080"):
        hub_url = hub_url.replace("http://localhost:8080", "http://web")

    try:
        hub_response = requests.get(hub_url)
        hub_response.raise_for_status()
    except requests.RequestException as e:
        raise ValueError(f"Failed to retrieve hub.txt from {hub_url}: {str(e)}") from e

    hub_txt = hub_response.text
    hub_json, tracks = parse_hub_from_file(hub_txt)

    if hub_json.get("useOneFile", "") == "on":
        return tracks

    # Traditional mode: parse genomes.txt and trackDb.txt
    base_url = hub_url.rsplit("/", 1)[0]

    genomes_file_name = hub_json.get("genomesFile", "genomes.txt")
    genomes_url = f"{base_url}/{genomes_file_name}"

    try:
        genomes_response = requests.get(genomes_url)
        genomes_response.raise_for_status()
    except requests.RequestException as e:
        raise ValueError(
            f"Failed to retrieve genomes.txt from {genomes_url}: {str(e)}"
        ) from e

    trackdb_path = fetch_trackdb_path(genomes_response.text, assembly)
    trackdb_url = f"{base_url}/{trackdb_path}"

    try:
        trackdb_response = requests.get(trackdb_url)
        trackdb_response.raise_for_status()
    except requests.RequestException as e:
        raise ValueError(
            f"Failed to retrieve trackDb from {trackdb_url}: {str(e)}"
        ) from e

    try:
        return parse_tracks_from_trackdb(trackdb_response.text, trackdb_url)
    except ValueError as e:
        raise ValueError(f"Failed to parse trackDb from {trackdb_url}: {str(e)}") from e

def build_assembly_array(assembly) -> list:
    """
    Builds a 2D array of chromosome names and sizes for a given genome assembly.
    Given an assembly identifier (e.g., 'hg38', 'mm10'), this function retrieves the corresponding chromosome sizes file,
    parses its contents, and returns a list of [chromosome, size] pairs. The chromosome sizes file is expected to be
    whitespace-delimited, where the first column is the chromosome name and the last column is the size. Blank lines are skipped.
    Args:
        assembly (str): The genome assembly identifier (e.g., 'hg38', 'mm10').
    Returns:
        list: A list of lists, where each sublist contains a chromosome name (str) and its size (int).
    Raises:
        ValueError: If the assembly is not supported, does not have a chromosome sizes file, or if the file cannot be retrieved.
    """

    chromosome_sizes_name = ASSEMBLY_TO_CHROMSIZES_FILE.get(assembly, None)
    if not chromosome_sizes_name:
        raise ValueError(
            f"Assembly {assembly} is not supported or does not have a chromosome sizes file."
        )

    # Strip out the port so we can use requests.get on it.
    genomes_base_url = GENOMES_ROOT

    chromosome_sizes_url = f"{genomes_base_url}{assembly}/{chromosome_sizes_name}"
    if not chromosome_sizes_url:
        raise ValueError(f"Chromosome sizes URL for assembly {assembly} is not valid.")

    assembly_array = []

    # Get the data from the chromosome sizes url
    response = requests.get(chromosome_sizes_url)
    if response.status_code != 200:
        raise ValueError(
            f"Failed to retrieve chromosome sizes from {chromosome_sizes_url}"
        )

    for line in response.text.splitlines():
        fields = line.split()
        if not fields:
            continue
        # The size is the last column (older files had a 0 in a middle column)
        assembly_array.append([fields[0], int(fields[-1])])
    return assembly_array


def build_assembly_gos_obj(assembly_array) -> gos.Assembly:
    """
    Builds and returns a Gosling Assembly object for the given genome assembly.

    Args:
        assembly_array: A 2D array where each sub-array contains a chromosome name and its size.

    Returns:
        gos.Assembly: An object containing chromosome size information for the specified assembly.
    """

    chrom_sizes = gos.ChromSizes(assembly_array)
    return gos.Assembly(chrom_sizes)

def build_assembly_json_from_array(assembly_array) -> list:
    """
    Builds and returns a Gosling Assembly JSON object for the given genome assembly.

    Args:
        assembly_array: A 2D array where each sub-array contains a chromosome name and its size.

    Returns:
        list: A list of dictionaries representing chromosome size information for the specified assembly.
    """

    values = []
    for chromosome, size in assembly_array:
        values.append({"chrom": chromosome, "chromStart": 1, "chromEnd": size})
    return values

def build_bed_annotation_tracks(assembly, zoom=False, title="left", colorblind=False):
    """
    Builds a Gosling view for gene and exon annotation tracks based on BED files for a given genome assembly.

    Parameters
    ----------
    assembly : str
        The genome assembly identifier (e.g., "hg38", "mm10").
    zoom : bool, optional
        If True, returns zoomed annotation tracks using `build_bed_zoomed_annotation_tracks`. Default is False.
    title : str, optional
        The title or identifier for the annotation view. Default is "left".
    colorblind : bool, optional
        If True, color the strands with colorblind-friendly colors instead of dark blue/red. Default is False.

    Returns
    -------
    gosling.View
        A Gosling overlay view containing gene and exon annotation tracks for the specified assembly.

    Raises
    ------
    ValueError
        If the specified assembly is not supported or does not have a corresponding BED file.

    Notes
    -----
    - Uses Ensembl-style BED files for genes and exons, sorted in chromosome order.
    - If exon BED file is missing for the assembly, only gene tracks are returned and a warning is printed.
    - The view includes text, rule, and rect tracks for gene names, gene regions, and exon regions, respectively.
    """

    ANNOTATION_CONDENSED_HEIGHT = 60 # Always taller for annotations
    #ANNOTATION_EXPANDED_HEIGHT = ANNOTATION_CONDENSED_HEIGHT * 2
    ANNOTATION_EXPANDED_HEIGHT = ANNOTATION_CONDENSED_HEIGHT

    beddb_uid = ANNOTATION_BEDDB_UID.get(assembly, None)
    if not beddb_uid:
        raise ValueError(
            f"Assembly {assembly} is not supported or does not have a BEDdb UID."
        )

    beddb_url = f"{HIGLASS_URL}/tileset_info/?d={beddb_uid}"

    # chrom, start, end, name, score, strand, exon_start, exon_end
    beddb_data = gos.beddb(
        url=beddb_url,
        genomicFields=[
            {"index": 1, "name": "start"},
            {"index": 2, "name": "end"}
        ],
        valueFields=[
            {"index": 5, "name": "strand", "type": "nominal"},
            {"index": 3, "name": "name", "type": "nominal"}
        ],
        exonIntervalFields=[
            {"index": 6, "name": "exon_start"},
            {"index": 7, "name": "exon_end"}
        ]
    )

    # Making these position and padding values precise, so the text from the first row
    # does not overlap with the 2nd row while keeping track height as slim as possible
    MINUS_ROW_POSITION = 51

    # These are shared amongst the genes and exons track
    condensed_row = gos.Row(field="strand", type="nominal", domain=["+", "-"], range=[0, MINUS_ROW_POSITION])  # type:ignore
    # For the displaced (piled) rows tried in the commented-out blocks below, the zoomed panels would use:
    # expanded_row = gos.Row(field="displace_row", type="nominal")
    # row = expanded_row if zoom else condensed_row
    row = condensed_row

    strand_colors = categorical_colors(2) if colorblind else ["darkblue", "darkred"]
    color = gos.Color(field="strand", type="nominal", domain=["+", "-"], range=strand_colors)  # type:ignore
    tooltip=[
                gos.Tooltip(field="start", type="genomic", alt="Start Position"),  # type: ignore
                gos.Tooltip(field="end", type="genomic", alt="End Position"),  # type: ignore
                gos.Tooltip(field="strand", type="nominal", alt="Strand"),  # type: ignore
                gos.Tooltip(field="name", type="nominal", alt="Name"),  # type: ignore
            ]


    base_track =  (
        gos.Track(data=beddb_data) # type: ignore
            .encode(
                x=gos.X(field="start", type="genomic"),  # type:ignore
                xe=gos.X(field="end", type="genomic"),  # type:ignore
                row=row,
                color=color,
                tooltip=tooltip,
            )
            .visibility_lt(
                measure="width", threshold="|xe-x|", transitionPadding=10, target="mark"
            )
    )

    gene_track = base_track.transform_filter(field="type", oneOf=["gene"])

    """
    # Instead of splitting by strand, displace on potential overlaps, though this isn't working right
    if zoom:
        gene_track = (
            gene_track
                .transform_displace(
                    method="pile",
                    boundingBox={"startField": "start", "endField": "end"},
                    newField="displace_row",
                    maxRows=4,
                )
            )
    """

    # Three tracks
    # 1) Text track - uses bed_track
    # 2) Rule track (for tooltips) - uses bed_track
    # 3) Rect track (for exons in a separate BED file)

    text_track = gene_track.mark_text().encode(
        text=gos.Text(field="name", type="nominal"),  # type: ignore
        size=gos.Size(value=10),  # type: ignore
        style=gos.Style(dy=-10),  # type: ignore
    )

    gene_rule_track = (
        gene_track.mark_rule()
        .encode(
            strokeWidth=gos.StrokeWidth(value=5),
        )
        .properties(id=f"{title}-annotation")   # used for zooming to specific region
    )

    exon_track = (
        base_track.mark_rect()
            .encode(
                x=gos.X(field="exon_start", type="genomic"),  # type:ignore
                xe=gos.X(field="exon_end", type="genomic"),  # type:ignore
                size=gos.Size(value=10)
                )
            .transform_filter(field="type", oneOf=["exon"])
        )

    """
    # Instead of splitting by strand, displace on potential overlaps, though this isn't working right
    if zoom:
        exon_track = exon_track.transform_displace(
                method="pile",
                boundingBox={"startField": "exon_start", "endField": "exon_end"},
                newField="displace_row",
                maxRows=4,
            )
    """


    tracks = [text_track, gene_rule_track, exon_track]

    panel_title = "Annotation"
    if zoom:
        panel_title = "Panel B" if title == "right" else "Panel A"

    annotation_view = gos.overlay(*tracks).properties(
        title=panel_title,
        width=EXPANDED_WIDTH if zoom else CONDENSED_WIDTH,
        height=ANNOTATION_EXPANDED_HEIGHT if zoom else ANNOTATION_CONDENSED_HEIGHT,
        opacity=gos.Opacity(value=0.8),
        id=f"{title}-annotation-view",
    )

    return annotation_view

def build_genome_wide_view(
    assembly, assembly_array, zoom=False, position: str | None = None, gene_symbol: str | None = None
) -> gos.View:
    """
    Build a Gosling genome-wide view track for a given genome assembly.

    This function creates a visualization track that displays all chromosomes for the specified assembly,
    using chromosome size information from a remote TSV file. The view includes a chromosome
    representation and interactive brush marks for zooming and selection.

    Args:
        assembly (str): The genome assembly identifier (e.g., "hg38", "mm10").
        zoom (bool, optional): If True, adds an additional brush for a secondary zoom panel. Defaults to False.
        position (str, optional): If provided, restricts the view to the specified chromosome (e.g., "chr1").

    Returns:
        gos.View: A Gosling view object representing the genome-wide track.
    """

    assembly_json = build_assembly_json_from_array(assembly_array)

    chrom = None
    start = None
    end = None
    if position is not None:
        _, chrom, start, end = parse_position_str(position)

    data = gos.json(
        chromosomeField="chrom",
        genomicFields=["chromStart", "chromEnd"],
        values=assembly_json,
    )

    base = gos.Track(data)  # type: ignore

    # Set track title
    title = f"{assembly} assembly"
    if chrom:
        title = f"Regional view around {gene_symbol}" if gene_symbol else f"Chromosome {chrom}"
    if zoom and chrom:
        title = f"Regional view around {gene_symbol}" if gene_symbol else f"Panel A chromosome {chrom}"

    # Genome-wide brush should be easier to see that chromosome brush
    brushwidth = 2 if chrom else 5

    # build *tracks for gos.overlay
    # The Gos documentation notes it is more idiomatic to set specific properties after initialization
    tracks = [
        base.mark_rect()
        .encode(
            x=gos.X(field="chromStart", type="genomic"),  # type:ignore
            xe=gos.X(field="chromEnd", type="genomic"),  # type:ignore
            color=gos.Color(field="chrom", type="nominal", range=["#666666", "#999999"]),  # type:ignore
            size=gos.Size(value=20),  # type: ignore
        )
        .properties(
            title=title,
        ),
        base.mark_brush().encode(
            x=gos.X(linkingId="zoom-to-panel-a"),  # type:ignore
            color=gos.Color(value="steelblue"),
            stroke=gos.Stroke(value="steelblue"),
            strokeWidth=gos.StrokeWidth(value=brushwidth),  # type: ignore
        ),
    ]
    if zoom:
        tracks.append(
            base.mark_brush().encode(
                x=gos.X(linkingId="zoom-to-panel-b"),  # type:ignore
                color=gos.Color(value="yellow"),
                stroke=gos.Stroke(value="yellow"),
                strokeWidth=gos.StrokeWidth(value=brushwidth),  # type: ignore
            )
        )

    genome_wide_view = gos.overlay(*tracks).properties(
        static=True,
        #static=False if chrom else True,
        id="chromosome-wide" if chrom else "genome-wide",
        width=CONDENSED_WIDTH,
        height=20,
    )

    if chrom:
        # restrict xDomain to the desired interval on chromosome to make the brush span visibly.
        # Fixes to the left-panel chromosome.
        padding = 5e5  # 50Kb padding on each side
        interval = None
        if start and end:
            # Adjust interval based on a padding.
            # Ending should not extend beyond the chromosome
            start = int(max(0, start - padding))

            end = end + padding
            chrom_end = assembly_json[
                next(i for i, v in enumerate(assembly_json) if v["chrom"] == chrom)
            ]["chromEnd"]
            end = int(min(chrom_end, end))

            interval = [start, end]

            genome_wide_view = genome_wide_view.properties(
                xDomain=gos.GenomicDomain(chromosome=chrom, interval=interval)  # type: ignore
            )


    """
    NOTE: There was a thought of linking the genome-wide brush to the chromosome brush.
    However, the 'betweenLink' mark does not work between two tracks of different scale.
    It also requires its own data source, which would have to be from one of the scales.
    """

    return genome_wide_view


# Track types gEAR won't draw, with the reason shown to users in the response's "skipped" list
REFUSED_TRACK_TYPES = {
    "bam": "BAM tracks are too resource-intensive. Use BigWig or BigBed instead.",
}


def build_gosling_tracks(annotation_view, track_descriptors: list, zoom: bool = False, prefix: str = "left-",
                         position_str: str = "NA", colorblind: bool = False):
    """
    Builds one panel (Panel A or Panel B) of the region view: the gene annotation track
    followed by the hub's tracks, which hub2gos turns into Gosling tracks.

    Args:
        annotation_view: The gene annotation view from build_bed_annotation_tracks(), drawn first.
        track_descriptors (list): Track dicts from the hub (see _fetch_tracks_from_hub()).
        zoom (bool): If True, the panel is half width, for the two-panel layout.
        prefix (str): "left-" for Panel A or "right-" for Panel B. Prepended to every track and view id.
        position_str (str): The gene's position (see parse_position_str()), used to highlight the gene
            on Hi-C matrices. "NA" draws no highlight.
        colorblind (bool): Replace the hub's track colors with colorblind-friendly colors (in hub order,
            after the two used by the annotation strands) and use the "cividis" Hi-C colorscale.

    Returns:
        tuple:
            - parent_view: The panel, as a Gosling stack view with id "<prefix>view".
            - result (hub2gos.BuildResult): What hub2gos built, including hic_found (a Hi-C track is
              drawn) and skipped (tracks left out, with the reason).

    Notes:
        - Tracks with "visibility hide" are left out and not reported as skipped.
        - Track types in REFUSED_TRACK_TYPES, unsupported types, and tracks whose data URL Gosling
          can't stream are left out and reported in result.skipped.
    """
    _, chrom, start, end = parse_position_str(position_str) if position_str != "NA" else (None, None, None, None)
    hic_highlight = (chrom, start, end) if chrom is not None else None

    options = RenderOptions(
        width=EXPANDED_WIDTH if zoom else CONDENSED_WIDTH,
        height=EXPANDED_HEIGHT if zoom else CONDENSED_HEIGHT,
        prefix=prefix,
        colorblind=colorblind,
        # The first two colorblind colors are left to the gene annotation strands
        palette=categorical_colors(len(track_descriptors) + 2)[2:] if colorblind else None,
        refuse=REFUSED_TRACK_TYPES,
        scale_multiwig_height=True,  # a "full" multiWig is taller than a "dense" one, like single tracks
        default_visibility="dense",
        hic_highlight=hic_highlight,
    )
    result = build_tracks(track_descriptors, options)

    link_id = "zoom-to-panel-b" if prefix == "right-" else "zoom-to-panel-a"
    parent_view = gos.stack(annotation_view, *result.tracks).properties(
        id=f"{prefix}view", linkingId=link_id, spacing=0,
    )

    return parent_view, result


def build_region_view(parent_view_left, parent_view_right=None):
    """
    Build a Gosling region view track for a given genome assembly.

    This function creates a visualization track that displays detailed genomic regions
    for the specified assembly, using chromosome size information from a remote TSV file.
    The view includes interactive brush marks for zooming and selection, and can optionally
    include a secondary zoom panel.

    Args:
        assembly (str): The genome assembly identifier (e.g., "hg38", "mm10").
        zoom (bool, optional): If True, adds an additional brush for a secondary zoom panel. Defaults to False.
        parent_view_left (gos.View): The left view containing tracks to be displayed in the region view.
        parent_view_right (gos.View, optional): The right view containing tracks for zoomed-in display. Defaults to None.
    Returns:
        gos.View: A Gosling view object representing the region track.
    """

    args = [parent_view_left]
    if parent_view_right:
        args.append(parent_view_right)

    region_view = gos.horizontal(*args)

    return region_view

def get_gene_info(gene_symbol, assembly):
    """
    Fetches gene coordinate information for a given gene symbol from the assembly stored in HiGlass

    Returns:
        tuple: A tuple containing (position_str, gene_symbol) where position_str is in the
            format 'assembly.chromosome:start-end' and gene_symbol is the official gene name.
    """

    try:
        response = requests.get(f"http://127.0.0.1/api/higlass/genes/{gene_symbol}", params={"assembly": assembly})
        response.raise_for_status()
    except requests.RequestException as e:
        print(f"Failed to retrieve gene information for {gene_symbol}: {e}", file=sys.stderr)
        return ("NA", "NA")

    gene_info = response.json()
    if gene_info is None:
        print(
            f"WARNING: Gene symbol '{gene_symbol}' not found in assembly {assembly}; cannot zoom track.",
            file=sys.stderr,
        )
        return ("NA", "NA")

    chrom = gene_info["chr"]
    start = gene_info["txStart"]
    end = gene_info["txEnd"]
    gene_symbol = gene_info["geneName"] # To use correct naming later

    left_position = f"{chrom}:{start}-{end}"
    position_str = f"{assembly}.{left_position}"  # This is the format if we want to export position to UCSC Genome Browser

    return position_str, gene_symbol

def parse_position_str(position_str: str) -> tuple:
    """
    Parses a position string in the format 'assembly.chromosome:start-end' and returns its components.

    Args:
        position_str (str): The position string to parse.

    Returns:
        tuple: A tuple containing (assembly, chromosome, start, end) if parsing is successful,
            otherwise (None, None, None, None) on failure.
    """
    try:
        assembly_chrom, interval = position_str.split(".")
        chromosome, positions = interval.split(":")
        start, end = positions.split("-")
        return assembly_chrom, chromosome, int(start), int(end)
    except Exception as e:
        print(f"ERROR: Failed to parse position string '{position_str}': {e}", file=sys.stderr)
        return None, None, None, None

REGION_RE = re.compile(r"^([\w.\-]+):(\d+)-(\d+)$")

def parse_region_str(region_str, assembly_array=None):
    """
    Parses a saved panel range ("chromosome:start-end", no assembly prefix) such as the
    "panel_a" and "panel_b" query parameters.

    Args:
        region_str (str): The range to parse.
        assembly_array (list, optional): [chromosome, size] pairs from build_assembly_array(). When given,
            the chromosome must be one of them and the end is clamped to the chromosome size.

    Returns:
        tuple: (chromosome, start, end), or None if the range is missing or invalid.
    """
    if not region_str:
        return None
    match = REGION_RE.match(region_str.strip())
    if not match:
        return None
    chromosome, start, end = match.group(1), int(match.group(2)), int(match.group(3))

    if assembly_array is not None:
        chrom_sizes = {chrom: int(size) for chrom, size in assembly_array}
        if chromosome not in chrom_sizes:
            return None
        end = min(end, chrom_sizes[chromosome])

    start = max(1, start)
    if start >= end:
        return None
    return chromosome, start, end

def set_view_region(view, region):
    """
    Sets a view's xDomain to an exact range (no padding). A child view's xDomain overrides the
    one inherited from its parent, so this can be used on one panel of the region view.

    Args:
        view: A Gosling view object.
        region (tuple): (chromosome, start, end) from parse_region_str().

    Returns:
        The updated view.
    """
    chromosome, start, end = region
    return view.properties(xDomain=gos.GenomicDomain(chromosome=chromosome, interval=[start, end]))

def region_to_str(region):
    """Formats a (chromosome, start, end) tuple as "chromosome:start-end", or None."""
    if not region:
        return None
    chromosome, start, end = region
    return f"{chromosome}:{start}-{end}"

def zoom_view_to_domain(view, position_str, hic_found=False):
    """
    Zooms a Gosling view to a specified genomic domain with padding.

    Args:
        view: A Gosling view object to be updated.
        position_str (str): A string representing the genomic position in the format expected by `parse_position_str`.

    Returns:
        The updated Gosling view object with its xDomain set to the specified genomic coordinates plus padding.

    Notes:
        Adds a base padding of 1500 base pairs to both sides of the specified genomic interval.
    """

    BASE_PADDING = 1500  # base padding on each side of gene
    padding = BASE_PADDING * 500 if hic_found else BASE_PADDING

    _, chrom, start, end = parse_position_str(position_str)

    # Set the x domain of the track to the gene coordinates
    view = view.properties(
        xDomain=gos.GenomicDomain(
            chromosome=chrom, interval=[start - padding, end + padding]
        )
    )
    return view

class GoslingSpec(Resource):
    """
    Flask-RESTful resource that builds a Gosling spec from a dataset's track hub.
    """
    def get(self, dataset_id):
        """
        Build a Gosling spec for a gene from the tracks in a track hub.

        Query params: gene, assembly, and hub_url (all required), plus zoom ("true"/"false"),
        and optionally panel_a and panel_b ("chromosome:start-end") to open Panel A or Panel B
        (zoom only) at a saved range instead of around the gene.

        Returns:
            tuple: (response dict, HTTP status). The dict has "success", "spec" (JSON
            string), "position" (gene position string or "NA"), "message", "hic_found" (a Hi-C
            track is drawn), "regions" ({"left", "right"}: the saved ranges that were applied, or
            None), and "skipped" (hub tracks that were left out: track, label, type, reason,
            message and parent).
        """
        # session_id = request.cookies.get("gear_session_id", "")
        args = request.args
        gene_symbol = args.get("gene")
        assembly = args.get("assembly")
        hub_url = args.get("hub_url", "")
        zoom = args.get("zoom", "false")
        # Optional saved panel ranges ("chromosome:start-end"). Invalid values are ignored and the gene is used instead.
        panel_a = args.get("panel_a", "")
        panel_b = args.get("panel_b", "")
        # Set zoom from string to bool
        if zoom.lower() == "true":
            zoom = True
        else:
            zoom = False
        # Per-viewer setting; the spec is built per request and never stored
        colorblind = args.get("colorblind_mode", "false").lower() == "true"

        response = {
            "success": 0,
            "spec": {},
            "position": "",  # will be filled with chr:start-end
            "message": "",
            "hic_found": False,  # If the spec has a HiC file, we need to adjust zooming behavior
            "regions": {"left": None, "right": None},  # saved panel ranges that were applied, if any
            "skipped": [],  # hub tracks that were left out, and why (see hub2gos.SkippedTrack)
        }

        if assembly is None:
            response["message"] = "Missing required parameter: assembly"
            return response, 400

        if gene_symbol is None:
            response["message"] = "Missing required parameter: gene"
            return response, 400

        if hub_url == "":
            response["message"] = "Missing required parameter: hub_url"
            return response, 400

        # Sanity check to confirm dataset exists
        dataset = geardb.get_dataset_by_id(d_id=dataset_id, include_shape=False)
        if not dataset:
            response["message"] = f"Dataset with ID {dataset_id} not found."
            return response, 404

        try:
            # Fetch and parse hub files
            tracks = _fetch_tracks_from_hub(hub_url, assembly)
            tracks = _fix_local_gos_urls(tracks, hub_url)

        except (ValueError, requests.RequestException) as e:
            response["message"] = str(e)
            return response, 400

        # Let's get the coordinates of the gene_symbol.
        (position_str, new_gene_symbol) = get_gene_info(gene_symbol, assembly)

        assembly_array = build_assembly_array(assembly)
        region_left = parse_region_str(panel_a, assembly_array)
        region_right = parse_region_str(panel_b, assembly_array) if zoom else None

        if new_gene_symbol != "NA":
            gene_symbol = new_gene_symbol

        # Panel A (left), and Panel B (right) in zoom mode: the gene annotation, then the hub's tracks
        (parent_view_left, left_result) = build_gosling_tracks(
            build_bed_annotation_tracks(assembly, zoom, "left", colorblind=colorblind),
            tracks, zoom=zoom, prefix="left-", position_str=position_str, colorblind=colorblind,
        )
        hic_found = left_result.hic_found
        if region_left:
            parent_view_left = set_view_region(parent_view_left, region_left)
        parent_view_right = None
        if zoom:
            # Both panels draw the same hub, so they skip the same tracks; report them once, from Panel A
            (parent_view_right, _) = build_gosling_tracks(
                build_bed_annotation_tracks(assembly, zoom, "right", colorblind=colorblind),
                tracks, zoom=zoom, prefix="right-", position_str=position_str, colorblind=colorblind,
            )
            if region_right:
                parent_view_right = set_view_region(parent_view_right, region_right)

        # Start building the Gosling spec
        region_view = build_region_view(parent_view_left, parent_view_right)

        base_views = []

        genome_wide_view = build_genome_wide_view(assembly, assembly_array, zoom=zoom, gene_symbol=gene_symbol)
        base_views.append(genome_wide_view)

        # Let's do some things that depend on whether we found a valid position_str
        if position_str != "NA":
            chromosome_view = build_genome_wide_view(assembly, assembly_array, zoom=zoom, position=position_str, gene_symbol=gene_symbol)
            base_views.append(chromosome_view)

            region_view = zoom_view_to_domain(region_view, position_str, hic_found)


        base_views.append(region_view)
        base_track = gos.vertical(*base_views)

        # Add assembly track to base track
        assembly_obj = build_assembly_gos_obj(assembly_array)
        base_track = base_track.properties(
            assembly=assembly_obj,
        )

        spec = base_track.to_json(indent=2)

        response["success"] = 1
        response["spec"] = spec
        response["position"] = position_str
        response["hic_found"] = hic_found
        response["regions"] = {"left": region_to_str(region_left), "right": region_to_str(region_right)}
        response["skipped"] = [skipped.to_dict() for skipped in left_result.skipped]
        return response, 200

    def post(self, dataset_id):
        """
        Not implemented.
        """
        # Implement your logic to create or update the Gosling spec for the given dataset_id
        pass
        # return view.save("gosling.json")

    def delete(self, dataset_id):
        """
        Not implemented.
        """
        # Implement your logic to delete the Gosling spec for the given dataset_id
        pass

    def put(self, dataset_id):
        """
        Not implemented.
        """
        # Implement your logic to replace the Gosling spec for the given dataset_id
        pass
