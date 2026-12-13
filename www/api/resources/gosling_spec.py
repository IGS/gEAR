"""
gosling_spec.py - Build Gosling genome browser specs from UCSC track hubs.

Serves /plot/<dataset_id>/gosling in www/api/api.py. Hub tracks (BigWig, BED,
BigInteract, VCF, Hi-C, multiWig) are converted into a Gosling JSON spec
zoomed to a requested gene.
"""

import ipaddress
import os
import re
import sys
from abc import ABC, abstractmethod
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


def _resolve_track_url(track: dict, use_gosling: bool = True) -> str | None:
    """
    Resolve the appropriate URL for a track based on context and available fields.

    For Gosling visualization, prefers gos_url if available (supports different file types).
    For UCSC export, uses bigDataUrl directly.

    Args:
        track (dict): Track specification dictionary.
        use_gosling (bool): If True, prefer gos_url for Gosling compatibility. If False, use bigDataUrl.

    Returns:
        str or None: The resolved URL, or None if URL cannot be determined.
    """

    # Gosling context: prefer gos_url if available
    if use_gosling and track.get("gos_url"):
        return track["gos_url"]

    # Fall back to bigDataUrl
    return track.get("bigDataUrl")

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
    expanded_row = gos.Row(field="displace_row", type="nominal")    # type: ignore
    #row = expanded_row if zoom else condensed_row
    row=condensed_row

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


def build_gosling_tracks(rendered_tracks: list, track_descriptors: list, zoom:bool=False, prefix:str="", position_str:str="NA", colorblind:bool=False):
    """
    Builds and configures Gosling tracks based on the provided track specifications.

    Args:
        rendered_tracks (list): A list of track objects.
        track_descriptors (list): A list of dictionaries, each representing a track specification. Each track dict should contain at least:
            - "type" (str): The type of the track (e.g., "bam", "bigWig", "bed", "vcf").
            - "bigDataUrl" (str): The URL to the data file for the track.
            - Optional: "color" (str), and other track-specific attributes.
        zoom (bool, optional): If True, builds both left and right tracks for zoomed-in views. Defaults to False.
        colorblind (bool, optional): If True, replace the hub's track colors (including multiWig overlay members)
            with colorblind-friendly colors, assigned in track order, and use a colorblind-friendly Hi-C colorscale.
            Defaults to False.

    Returns:
        tuple:
            - parent_view: The Gosling  view for the panel.
            - hic_found: A boolean flag indicating whether any HiC tracks were found (used for downstream layout decisions).

    Notes:
        - Unsupported track types or tracks missing "bigDataUrl" are skipped with a warning.
        - The function uses specific builder classes for each supported track type.
        - Tracks are configured with properties such as title, width, height, opacity, and visibility.
    """

    TRACK_TYPE_2_SPEC = {
        "bam": BamSpec,
        "bigWig": BigWigSpec,
        "bigBed": BedSpec,
        "vcfTabix": VcfSpec,
        "hic": HiCSpec,
        "bigInteract": BigInteractSpec,
    }

    hic_found = False

    multiwig_groups = {}

    # In colorblind mode, data tracks take palette colors in hub order (so both zoom panels match).
    # The first two colors are left to the gene annotation strands.
    track_palette = iter(categorical_colors(len(track_descriptors) + 2)[2:]) if colorblind else None

    # Build each individual track based on its type
    for group_track in track_descriptors:
        container = group_track.get("container", None)
        if container and container == "multiWig":
            multiwig_groups[group_track["track"]] = {
                "visibility": group_track.get("visibility", "dense"),
                "tracks": [],
                "index": len(rendered_tracks)
            }
            rendered_tracks.append(None)  # reserve this exact position for later
            continue

        # Process multiWig view after all the individual views
        parent = group_track.get("parent", None)
        if parent and parent in multiwig_groups and group_track.get("type", "") == "bigWig":
            multiwig_groups[parent]["tracks"].append(group_track)
            continue

        track_type = group_track.get("type", "")
        spec_builder_class = TRACK_TYPE_2_SPEC.get(track_type, None)

        if spec_builder_class is None:
            print(
                f"WARNING: Unsupported track type '{track_type}' for track '{group_track.get('shortLabel', '')}'; skipping.",
                file=sys.stderr,
            )
            continue

        # Resolve URL for Gosling context
        data_url = _resolve_track_url(group_track, use_gosling=True)
        if not data_url:
            print(
                f"WARNING: Could not resolve URL for track '{group_track.get('shortLabel', '')}'; skipping.",
                file=sys.stderr,
            )
            continue

        # Get other attributes to pass to the class
        color = group_track.get("color", "orange")  # Default color if not specified
        if track_palette is not None and spec_builder_class != HiCSpec:
            color = next(track_palette)

        # Title should be based on shortLabel, longLabel, bigDataUrl (in that order)
        title = group_track.get("shortLabel", group_track.get("longLabel", "bigDataUrl"))

        visibility = group_track.get("visibility", "dense")  # Dense, full, hide

        ident = group_track.get("track") or title.replace(" ", "_").lower()  # Use track ID if available, otherwise a sanitized version of the title

        # add any "gos_*" properties to kwargs
        kwargs = {}
        for key, value in group_track.items():
            if key.startswith("gos_"):
                kwargs[key] = value

        try:
            spec_builder = spec_builder_class(
                data_url=data_url, color=color, zoom=zoom, title=title, ident=ident, visibility=visibility,
                colorblind=colorblind, **kwargs
            )

            # If our datatype is HiC, do two things:
            # 1) Build the view using the HiC track and assign that as the "rendeed track
            # 2) Set a flag that can be passed downstream to add padding to the zoomed region, since HiC tracks need more context to be interpretable.
            if spec_builder_class == HiCSpec:
                hic_view_obj = HiCViewSpec(
                    title=title, zoom=zoom, ident=ident, visibility=visibility
                )
                hic_view = hic_view_obj.render(hic_obj=spec_builder, prefix=prefix, position_str=position_str)
                if hic_view is not None:
                    rendered_track = hic_view
                hic_found = True
            else:
                rendered_track = spec_builder.render(prefix=prefix)
            # Skip if track validation failed (render returns None)
            if rendered_track is None:
                continue
            rendered_tracks.append(rendered_track)
        except Exception as e:
            print(f"ERROR building track '{title}': {e}", file=sys.stderr)
            continue

    # Build multiWig views after all the individual tracks have been built
    for parent_id, group_tracks in multiwig_groups.items():
        if not group_tracks:
            continue
        multiwig_view_obj = MultiWigSpec(title=parent_id, ident=parent_id, zoom=zoom, visibility=group_tracks["visibility"])
        for group_track in group_tracks["tracks"]:
            track_obj = BigWigSpec(
                data_url = _resolve_track_url(group_track, use_gosling=True),
                color=next(track_palette) if track_palette is not None else group_track.get("color", "orange"),
                ident=group_track.get("track") or group_track.get("shortLabel", "").replace(" ", "_").lower(),
                zoom=zoom
            )
            multiwig_view_obj.add_member(track_obj)

        multiwig_view = multiwig_view_obj.render(prefix=prefix)
        rendered_tracks[group_tracks["index"]] = multiwig_view if multiwig_view is not None else None

    # filter out Nones in the tracks
    rendered_tracks = [track for track in rendered_tracks if track is not None]

    link_id = "zoom-to-panel-a"
    if prefix == "right-":
        link_id = "zoom-to-panel-b"

    parent_view = gos.stack(*rendered_tracks).properties(
        id=f"{prefix}view", linkingId=link_id, spacing=0,
    )

    return parent_view, hic_found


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
        print(f"Failed to retrieve gene information for {gene_symbol}", file=sys.stderr)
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

class Component(ABC):
    """Base class for anything that can be rendered in a Gosling layout."""
    @abstractmethod
    def render(self):
        """
        Return the Gosling object for this component.
        """
        pass

class TrackSpec(ABC):
    """
    Abstract base for a single Gosling track built from a remote data file.

    Extra keyword arguments (e.g. hub stanza fields such as "gos_" options) are set
    as instance attributes.
    """
    def __init__(self, data_url, color="steelblue", zoom=False, title="", ident="", visibility="full", colorblind=False, **kwargs):
        self.data_url = data_url
        self.colorblind = colorblind  # Use colorblind-friendly colorscales (e.g. Hi-C)
        self.color = color  # Passed as RGB string
        self.zoom = zoom
        self.width = EXPANDED_WIDTH if zoom else CONDENSED_WIDTH
        self.height = EXPANDED_HEIGHT if zoom else CONDENSED_HEIGHT
        self.title = title
        self.ident = ident or title
        self.visibility = visibility
        self.track = None

        if self.visibility == "hide":
            self.height = 0 # effectively hide it
        elif self.visibility == "full":
            self.height *= 1.5

        if kwargs:
            for key, value in kwargs.items():
                setattr(self, key, value)

    @abstractmethod
    def get_encoding(self, width, height, prefix="", is_child=False):
        """Returns a track with specific dimensions applied by the parent."""
        pass

    def render(self, prefix=""):
        """Standalone render using default dimensions."""
        if self.visibility == "hide":
            return None
        return self.get_encoding(self.width, self.height, prefix=prefix, is_child=False)

    def validate_track_url(self, url: str, expected_extensions: list[str]) -> None:
        """
        Validate track URL with scheme, extension, and accessibility checks.

        Performs checks in order of cost (cheapest first) to fail fast:
        1. Scheme validation (no network)
        2. Extension validation (no network)

        Args:
            url (str): URL to validate.
            expected_extensions (list[str]): List of valid extensions (e.g., ['.bam', '.bw']).

        Raises:
            ValueError: If any validation fails.
        """
        # Cheap checks first
        self._validate_url_scheme(url)
        self._validate_url_extension(url, expected_extensions)

    @staticmethod
    def _validate_url_scheme(url: str) -> None:
        """Common URL scheme validation."""
        if not (url.startswith("http://") or url.startswith("https://")):
            raise ValueError("Invalid URL: must start with http:// or https://")

    @staticmethod
    def _validate_url_extension(url: str, valid_extensions: list[str]) -> None:
        """Validate URL ends with one of the valid extensions (case-insensitive)."""
        normalized_url = url.lower()
        normalized_extensions = [ext.lower() for ext in valid_extensions]

        if not any(normalized_url.endswith(ext) for ext in normalized_extensions):
            extensions_str = ", ".join(valid_extensions)
            raise ValueError(f"Invalid URL: must end with {extensions_str}")

class BamSpec(TrackSpec):
    """
    BAM coverage track. Currently disabled; the constructor raises NotImplementedError.
    """
    def __init__(self, *args, **kwargs):
        raise NotImplementedError("BAM tracks are currently not supported due to performance issues. Please use BigWig or BigBed formats instead.")

    def get_encoding(self, width, height, prefix="", is_child=False):
        """
        Return a coverage bar track for the BAM file, or None if the URL is invalid.
        """
        url = self.data_url
        color = self.color

        try:
            self.validate_track_url(url, [".bam"])
            self.validate_track_url(f"{url}.bai", [".bam.bai"])
        except ValueError as e:
            print(f"WARNING: Skipping BAM track '{self.title}': {e}", file=sys.stderr)
            return None

        bamData = gos.bam(url=url, indexUrl=f"{url}.bai")

        track = (
            gos.Track(
                data=bamData,  # pyright: ignore[reportArgumentType]
            )
            .mark_bar()
            .encode(
                x=gos.X(field="start", type="genomic"),  # pyright: ignore[reportArgumentType]
                xe=gos.X(field="end", type="genomic"),  # pyright: ignore[reportArgumentType]
                y=gos.Y(field="coverage", type="quantitative", axis="right"),  # pyright: ignore[reportArgumentType]
                color=gos.Color(value=color),
            ).properties(
                width=width,
                id=f"{prefix}track-{self.ident}",   # Use the file name without extension as the ID
            )
        )

        if not is_child:
            track = track.properties(
                height=height,
                title=self.title
                )

        return track


class BedSpec(TrackSpec):
    """
    Tabix-indexed BED (.bed.gz) interval track.
    """
    def get_encoding(self, width, height, prefix="", is_child=False):
        """
        Return a rect track of the BED intervals, or None if the URL is invalid.
        """
        url = self.data_url
        color = self.color

        try:
            self.validate_track_url(url, [".bed.gz"])
            self.validate_track_url(f"{url}.tbi", [".bed.gz.tbi"])
        except ValueError as e:
            print(f"WARNING: Skipping BED track '{self.title}': {e}", file=sys.stderr)
            return None

        bed_data = gos.bed(url=url, indexUrl=f"{url}.tbi")

        track = (
            gos.Track(
                data=bed_data,  # pyright: ignore[reportArgumentType]
            )
            .mark_rect()
            .encode(
                x=gos.X(field="start", type="genomic", axis="none"),  # pyright: ignore[reportArgumentType]
                xe=gos.X(field="end", type="genomic"),  # pyright: ignore[reportArgumentType]
                size=gos.Size(value=10),
                color=gos.Color(value=color),
            ).properties(
                width=width,
                id=f"{prefix}track-{self.ident}",  # Use the file name without extension as the ID
            )
        )

        if not is_child:
            track = track.properties(
                height=height,
                title=self.title
                )

        return track

class BigWigSpec(TrackSpec):
    """
    BigWig signal track drawn as an area chart.
    """
    def get_encoding(self, width, height, prefix="", is_child=False):
        """
        Return an area track of the BigWig signal, or None if the URL is invalid.
        """
        url = self.data_url
        color = self.color

        try:
            self.validate_track_url(url, [".bw", ".bigwig"])
        except ValueError as e:
            print(f"WARNING: Skipping BigWig track '{self.title}': {e}", file=sys.stderr)
            return None

        # TODO: figure out appropriate binsize when zooming out: Default is 256. It looks blocky briefly
        bigwig_data = gos.bigwig(url=url)

        track = (
            gos.Track(
                data=bigwig_data,  # pyright: ignore[reportArgumentType]
            )
            .mark_area()
            .encode(
                color=gos.Color(value=color),
                # Tooltip only works when hovering over the peak
                tooltip=[
                    gos.Tooltip(field="position", type="genomic", alt="Position"),  # type: ignore
                    gos.Tooltip(field="value", type="quantitative", alt="Peak value", format=".2"),  # type: ignore
                ],
                x=gos.X(field="start", type="genomic", axis="none"),  # pyright: ignore[reportArgumentType]
                xe=gos.X(field="end", type="genomic"),  # pyright: ignore[reportArgumentType]
                y=gos.Y(field="value", type="quantitative", axis="right", aggregate="count"),  # pyright: ignore[reportArgumentType]
            )
            .properties(
                width=width,
                id=f"{prefix}track-{self.ident}",  # Use the file name without extension as the ID
            )
        )

        # If this track has a parent view, the encoding will be determined by the parent.
        if not is_child:
            track = track.properties(
                height=height,
                title=self.title,
            )

        return track

class BigInteractSpec(TrackSpec):
    """
    Splice-junction/interaction track drawn as arcs within the track.
    """
    # This is based on STAR splice-junction output, which is a tab-delimited file with the following columns:
    # chr, start, end, strand, intron_motif, annotated, unique_reads, multi_reads, max_overhang
    def get_encoding(self, width, height, prefix="", is_child=False):
        """
        Return a withinLink arc track; arcs are flipped if the "gos_flip" field is truthy.
        """
        url = self.data_url
        color = self.color

        flip = False
        if hasattr(self, 'gos_flip'):
            flip = True if self.gos_flip.lower() in ["true", "yes", "1"] else False

        biginteract_data = gos.beddb(
            url=url,
            genomicFields=[
                {"index": 1, "name": "start"},
                {"index": 2, "name": "end"}
            ],
            valueFields=[
                {"index": 0, "name": "chr", "type": "nominal"},
                {"index": 3, "name": "strand", "type": "nominal"},
            ],
        )

        track = (
            gos.Track(
                data=biginteract_data,  # pyright: ignore[reportArgumentType]
            )
            .mark_withinLink()
            .encode(
                x=gos.X(field="start", type="genomic", axis="none"),  # pyright: ignore[reportArgumentType]
                xe=gos.X(field="end", type="genomic"),  # pyright: ignore[reportArgumentType]
                y=gos.Y(flip=flip),
                stroke=gos.Stroke(value=color),
                strokeWidth=gos.StrokeWidth(value=1)
            ).properties(
                width=width,
                id=f"{prefix}track-{self.ident}",  # Use the file name without extension as the ID
            )
        )

        if not is_child:
            track = track.properties(
                height=height,
                title=self.title,
            )

        return track

class VcfSpec(TrackSpec):
    """
    Tabix-indexed VCF (.vcf.gz) variant track drawn as one row of points.
    """
    def get_encoding(self, width, height, prefix="", is_child=False):
        """
        Return a point track of the VCF variants (x = POS, hub colour, POS/REF/ALT/MUTTYPE tooltip),
        or None if the URL is invalid.
        """
        url = self.data_url
        color = self.color

        try:
            self.validate_track_url(url, [".vcf.gz"])
            self.validate_track_url(f"{url}.tbi", [".vcf.gz.tbi"])
        except ValueError as e:
            print(f"WARNING: Skipping VCF track '{self.title}': {e}", file=sys.stderr)
            return None

        vcf_data = gos.VcfData(type="vcf", url=url, indexUrl=f"{url}.tbi")  # type: ignore

        # gosling.js VCF data has POS, POSEND, REF, ALT, QUAL, MUTTYPE, DISTPREV and DISTPREVLOGE fields.
        # Variants are drawn as one row of points, with no y channel: QUAL is often missing ("."),
        # and a rainfall plot (DISTPREVLOGE on y) is a mutation-density view, not a sensible default.
        track = (
            gos.Track(
                data=vcf_data,  # pyright: ignore[reportArgumentType]
            )
            .mark_point()
            .encode(
                x=gos.X(field="POS", type="genomic", axis="none"),  # pyright: ignore[reportArgumentType]
                color=gos.Color(value=color),
                tooltip=[
                    gos.Tooltip(field="POS", type="genomic", alt="Position"),  # type: ignore
                    gos.Tooltip(field="REF", type="nominal", alt="Reference"),  # type: ignore
                    gos.Tooltip(field="ALT", type="nominal", alt="Alternate"),  # type: ignore
                    gos.Tooltip(field="MUTTYPE", type="nominal", alt="Mutation type"),  # type: ignore
                ],
            ).properties(
                width=width,
                id=f"{prefix}track-{self.ident}",  # Use the file name without extension as the ID
            )
        )

        if not is_child:
            track = track.properties(
                height=height,
                title=self.title)

        return track

class HiCSpec(TrackSpec):
    """
    Hi-C contact matrix track.
    """
    def get_encoding(self, width, height, prefix="", is_child=False):
        """
        Return a matrix track colored by contact value.
        """
        url = self.data_url
        #color = self.color  # colorscale instead of single color

        """Accepted HiGlass color ranges (others will not work)
            viridis: interpolateViridis,
            grey: interpolateGreys,
            warm: interpolateWarm,
            spectral: interpolateSpectral,
            cividis: interpolateCividis,
            bupu: interpolateBuPu,
            rdbu: interpolateRdBu,
            hot: interpolateYlOrBr,
            pink: interpolateRdPu
        """

        #try:
        # TODO: This requires the HiGlass mcool path
        #    self.validate_track_url(url)
        #except ValueError:
        #    raise

        hic_data = gos.matrix(url=url)

        hic_track = (
            gos.Track(
                data=hic_data,  # pyright: ignore[reportArgumentType]
            )
            .mark_bar()
            .encode(
                x=gos.X(field="xs", type="genomic", axis="bottom"),  # pyright: ignore[reportArgumentType]
                xe=gos.Xe(field="xe", type="genomic", axis="none"),  # pyright: ignore[reportArgumentType]
                y=gos.Y(field="ys", type="genomic", axis="none"),  # pyright: ignore[reportArgumentType]
                ye=gos.Ye(field="ye", type="genomic", axis="none"),  # pyright: ignore[reportArgumentType]
                color=gos.Color(field="value", type="quantitative", range="cividis" if self.colorblind else "bupu", legend=True),  # pyright: ignore[reportArgumentType]
                style=gos.Style(matrixExtent="full"), # pyright: ignore[reportArgumentType]
            ).properties(
                width=width,
                id=f"{prefix}track-{self.ident}",  # Use the file name without extension as the ID
            )
        )

        if not is_child:
            hic_track = hic_track.properties(
                height=height,
                title=self.title
                )

        return hic_track

    def add_annotation_track(self, position_str):
        """
        Return a translucent yellow overlay track highlighting the gene region on the matrix.

        Args:
            position_str (str): Gene position in the format accepted by parse_position_str.
        """
        _, chrom, start, end = parse_position_str(position_str)

        json_data = gos.json(
            values=[
                {
                    "c": chrom,
                    "x": start,
                    "xe": end,
                    "y": start,
                    "ye": end,
                }
            ],
            chromosomeField="c",
            genomicFields=["x", "xe", "y", "ye"],
            )

        track = (
            gos.Track(
                data=json_data, # type: ignore
            )
            .mark_bar()
            .encode(
                x=gos.X(field="x", type="genomic", axis="none"), # pyright: ignore[reportArgumentType]
                xe=gos.Xe(field="xe", type="genomic", axis="none"), # pyright: ignore[reportArgumentType]
                y=gos.Y(field="y", type="genomic", axis="none"), # pyright: ignore[reportArgumentType]
                ye=gos.Ye(field="ye", type="genomic", axis="none"), # pyright: ignore[reportArgumentType]
                color=gos.Color(value="yellow"),
                opacity=gos.Opacity(value=0.2),
                stroke=gos.Stroke(value="yellow"),
                strokeWidth=gos.StrokeWidth(value=4),
            )
        )

        return track

# Assembly track class
class AssemblySpec:
    """
    Placeholder for an assembly track spec (not yet implemented).
    """
    pass


class ViewSpec(ABC):
    """
    Abstract base for a Gosling view that combines multiple TrackSpec members.
    """
    def __init__(self, title="", zoom=False, ident="", visibility="full"):
        self.title = title
        self.ident = ident or title
        self.zoom = zoom
        self.visibility = visibility
        self.width = EXPANDED_WIDTH if zoom else CONDENSED_WIDTH
        self.height = EXPANDED_HEIGHT if zoom else CONDENSED_HEIGHT

        if self.visibility == "hide":
            self.height = 0
        elif self.visibility == "full":
            self.height *= 1.5

        self.members = [] # List of TrackSpec objects

    def add_member(self, track: TrackSpec):
        """
        Add a track to this view.
        """
        self.members.append(track)

    def clear_members(self):
        """
        Remove all member tracks from this view.
        """
        self.members = []

    @abstractmethod
    def render(self):
        """Returns the final gosling view (overlay/stack)"""
        pass

class HiCViewSpec(ViewSpec):
    """
    Square view for a Hi-C track, optionally overlaid with a gene-region highlight.
    """
    def render(self, hic_obj: HiCSpec,  prefix="", position_str="NA"):
        """
        Render the Hi-C track as a square view.

        Args:
            hic_obj (HiCSpec): The Hi-C track to render.
            prefix (str): Prefix for the view ID.
            position_str (str): Gene position string. If "NA", no highlight overlay is added.

        Returns:
            The Gosling track or overlay view, or None if the view is hidden.

        Raises:
            ValueError: If hic_obj is None.
        """
        if self.visibility == "hide":
            return None

        if hic_obj is None:
            raise ValueError("HiCViewSpec requires a hic_obj to render.")

        # Use "width" as "height" to maintain square aspect ratio
        hic_track = hic_obj.get_encoding(width=self.width, height=self.width, prefix=prefix, is_child=True)

        if position_str == "NA":
            return hic_track

        annotation_track = hic_obj.add_annotation_track(position_str)
        view = gos.overlay(hic_track, annotation_track, width=self.width, height=self.width, id=f"{prefix}view-{self.ident}")

        return view

class MultiWigSpec(ViewSpec):
    """
    MultiWig is a UCSC Genome Browser container format that holds a collection of BigWig tracks.
    They will be displayed in an overlay format instead of a stack, so that they can be easily compared to each other.
    """

    def render(self, prefix=""):
        """
        Render the member BigWig tracks as one overlay view.

        Members that fail validation (get_encoding returns None) are left out. Returns None if the
        view is hidden or no member could be rendered.
        """
        if self.visibility == "hide":
            return None

        # Each child 'encodes' itself, but the MultiWig controls the container properties
        rendered_members = []
        for member in self.members:
            track = member.get_encoding(width=self.width, height=self.height, prefix=prefix, is_child=True)
            if track is not None:
                rendered_members.append(track)

        if not rendered_members:
            return None

        # Only the first rendered track shows the y-axis
        for i in range(1, len(rendered_members)):
            rendered_members[i] = rendered_members[i].properties(
                y=gos.Y(field="value", type="quantitative", axis="none", aggregate="count")  # pyright: ignore[reportArgumentType]
            )

        # We wrap them in the overlay
        return gos.overlay(*rendered_members).properties(
            title=self.title,
            width=self.width,
            height=self.height,
            opacity=gos.Opacity(value=0.5), # Better for multi-way overlays,
            id=f"{prefix}view-{self.ident}"
        )

#####################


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
            string), "position" (gene position string or "NA"), "message", "hic_found", and
            "regions" ({"left", "right"}: the saved ranges that were applied, or None).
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

        gos_tracks = {"left": [], "right": []}
        # Add BED annotation tracks to left (and right if zoom) gos_tracks in the first index position
        # build left and right track
        # Insert into gos_tracks["left"] at index 0 (and gos_tracks["right"] if zoom)
        gos_tracks["left"].append(build_bed_annotation_tracks(assembly, zoom, "left", colorblind=colorblind))
        (parent_view_left, hic_found) = build_gosling_tracks(
            gos_tracks["left"], tracks, zoom=zoom, prefix="left-", position_str=position_str, colorblind=colorblind
        )
        if region_left:
            parent_view_left = set_view_region(parent_view_left, region_left)
        parent_view_right = None
        if zoom:
            gos_tracks["right"].append(
                build_bed_annotation_tracks(assembly, zoom, "right", colorblind=colorblind)
            )
            (parent_view_right, _) = build_gosling_tracks(
                gos_tracks["right"], tracks, zoom=zoom, prefix="right-", position_str=position_str, colorblind=colorblind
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
