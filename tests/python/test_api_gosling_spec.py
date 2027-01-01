"""resources.gosling_spec: hub URL validation (SSRF guard), position strings, assembly arrays, saved ranges, and the hub tracks hub2gos builds."""

import types

import pytest

pytest.importorskip("gosling")
from resources import gosling_spec  # noqa: E402

DOMAIN_URL = "https://gear.example.org"


# ---------------------------------------------------------------- _validate_hub_url

@pytest.fixture
def domain(monkeypatch):
    monkeypatch.setattr(gosling_spec.geardb, "_read_domain_url", lambda: DOMAIN_URL)
    monkeypatch.delenv("ENVIRONMENT", raising=False)


@pytest.fixture
def development(domain, monkeypatch):
    monkeypatch.setenv("ENVIRONMENT", "development")


@pytest.mark.parametrize("url", [
    "https://gear.example.org/hub.txt",
    "http://GEAR.example.org/hub.txt",
    "https://tracks.gear.example.org/hubs/hub.txt",
])
def test_validate_hub_url_accepts(domain, url):
    gosling_spec._validate_hub_url(url)


@pytest.mark.parametrize("url, message", [
    ("ftp://gear.example.org/hub.txt", "scheme"),
    ("file:///etc/passwd", "scheme"),
    ("https:///hub.txt", "missing hostname"),
    ("http://127.0.0.1/hub.txt", "private"),
    ("http://10.0.0.5/hub.txt", "private"),
    ("http://192.168.1.1/hub.txt", "private"),
    ("http://169.254.169.254/latest/meta-data", "private"),
    ("http://[::1]/hub.txt", "private"),
    ("https://example.org/hub.txt", "not in the allowed list"),
    ("https://evilgear.example.org/hub.txt", "not in the allowed list"),
    ("https://gear.example.org.evil.com/hub.txt", "not in the allowed list"),
    ("https://umgear.org/hub.txt", "not in the allowed list"),
    ("http://localhost/hub.txt", "not in the allowed list"),
])
def test_validate_hub_url_rejects(domain, url, message):
    with pytest.raises(ValueError, match=message):
        gosling_spec._validate_hub_url(url)


@pytest.mark.parametrize("url", ["https://8.8.8.8/hub.txt", "http://[2001:4860:4860::8888]/hub.txt"])
def test_validate_hub_url_rejects_public_ip_outside_allowlist(domain, url):
    with pytest.raises(ValueError, match="not in the allowed list"):
        gosling_spec._validate_hub_url(url)


@pytest.mark.parametrize("domain_url", ["https://203.0.113.7", "http://10.1.2.3:8080"])
def test_validate_hub_url_accepts_configured_ip(monkeypatch, domain_url):
    """A server with no DNS name yet is configured by IP address, and its own hubs must still load."""
    monkeypatch.setattr(gosling_spec.geardb, "_read_domain_url", lambda: domain_url)
    monkeypatch.delenv("ENVIRONMENT", raising=False)
    host = domain_url.split("//")[1]
    gosling_spec._validate_hub_url(f"http://{host}/hub.txt")
    with pytest.raises(ValueError):
        gosling_spec._validate_hub_url("https://203.0.113.8/hub.txt")


def test_validate_hub_url_rejects_domain_url_without_scheme(monkeypatch):
    monkeypatch.setattr(gosling_spec.geardb, "_read_domain_url", lambda: "gear.example.org")
    with pytest.raises(ValueError, match="not a valid URL"):
        gosling_spec._validate_hub_url("https://gear.example.org/hub.txt")


def test_validate_hub_url_requires_configured_domain(monkeypatch):
    monkeypatch.setattr(gosling_spec.geardb, "_read_domain_url", lambda: None)
    with pytest.raises(ValueError, match="not configured"):
        gosling_spec._validate_hub_url("https://gear.example.org/hub.txt")


@pytest.mark.parametrize("url", [
    "https://umgear.org/hub.txt",
    "https://devel.umgear.org/hub.txt",
    "http://web/hub.txt",
    "http://localhost:8080/hub.txt",
    "http://127.0.0.1:8080/hub.txt",
    "https://gear.example.org/hub.txt",
])
def test_validate_hub_url_development_extras(development, url):
    gosling_spec._validate_hub_url(url)


@pytest.mark.parametrize("url", [
    # Each ends with a single character of "umgear.org"
    "https://example.org/hub.txt",
    "https://example.com/hub.txt",
    "https://evilumgear.org/hub.txt",
    "https://notweb/hub.txt",
    "http://127.0.0.2/hub.txt",
    "http://0.0.0.0/hub.txt",
    "http://169.254.169.254/latest/meta-data",
    "https://8.8.8.8/hub.txt",
])
def test_validate_hub_url_development_still_restricted(development, url):
    with pytest.raises(ValueError):
        gosling_spec._validate_hub_url(url)


# ---------------------------------------------------------------- position strings

def test_parse_position_str():
    assert gosling_spec.parse_position_str("mm10.chr7:142575529-142578143") == ("mm10", "chr7", 142575529, 142578143)


# Dotted (non-UCSC) assembly names and comma-grouped coordinates are never produced internally, so are unsupported
@pytest.mark.parametrize("position", [
    "NA", "", "mm10.chr7", "mm10.chr7:100", "mm10.chr7:a-b", "GRCh38.p14.chr1:100-200", "hg38.chr1:1,000-2,000",
])
def test_parse_position_str_invalid_returns_nones(position):
    assert gosling_spec.parse_position_str(position) == (None, None, None, None)


class _View:
    def properties(self, **kwargs):
        return types.SimpleNamespace(**kwargs)


@pytest.mark.parametrize("hic_found, padding", [(False, 1500), (True, 1500 * 500)])
def test_zoom_view_to_domain_pads_gene(hic_found, padding):
    view = gosling_spec.zoom_view_to_domain(_View(), "mm10.chr7:100000-200000", hic_found=hic_found)
    assert view.xDomain.chromosome == "chr7"
    assert view.xDomain.interval == [100000 - padding, 200000 + padding]


# ---------------------------------------------------------------- saved panel ranges

ASSEMBLY_ARRAY = [["chr1", 1000000], ["chr7", 145441459], ["chrUn_JH584304", 114452]]


@pytest.mark.parametrize("region, expected", [
    ("chr7:100-200", ("chr7", 100, 200)),
    (" chr7:100-200 ", ("chr7", 100, 200)),
    ("chrUn_JH584304:1-500", ("chrUn_JH584304", 1, 500)),
    ("chr1:0-500", ("chr1", 1, 500)),                    # start clamped to 1
    ("chr1:900000-5000000", ("chr1", 900000, 1000000)),  # end clamped to the chromosome size
])
def test_parse_region_str(region, expected):
    assert gosling_spec.parse_region_str(region, ASSEMBLY_ARRAY) == expected


@pytest.mark.parametrize("region", [
    None, "", "chr7", "chr7:100", "chr7:a-b", "mm10.chr7:100-200", "chr7:1,000-2,000",
    "chr7:200-100", "chr7:100-100",   # empty or reversed
    "chr99:100-200",                  # not in the assembly
    "chr7:100-200;drop",
])
def test_parse_region_str_invalid(region):
    assert gosling_spec.parse_region_str(region, ASSEMBLY_ARRAY) is None


def test_parse_region_str_without_assembly_skips_chromosome_check():
    assert gosling_spec.parse_region_str("chr99:100-200") == ("chr99", 100, 200)


def test_set_view_region_is_exact():
    view = gosling_spec.set_view_region(_View(), ("chr7", 100, 200))
    assert view.xDomain.chromosome == "chr7"
    assert view.xDomain.interval == [100, 200]


def test_region_to_str():
    assert gosling_spec.region_to_str(("chr7", 100, 200)) == "chr7:100-200"
    assert gosling_spec.region_to_str(None) is None


# ---------------------------------------------------------------- assembly arrays

class _Response:
    def __init__(self, text, status_code=200):
        self.text = text
        self.status_code = status_code


@pytest.fixture
def fake_get(monkeypatch):
    calls = []

    def install(text, status_code=200):
        def get(url, *args, **kwargs):
            calls.append(url)
            return _Response(text, status_code)
        monkeypatch.setattr(gosling_spec.requests, "get", get)
        return calls

    return install


def test_build_assembly_array(fake_get):
    calls = fake_get("chr1\t195471971\nchr2\t182113224\n")
    assert gosling_spec.build_assembly_array("mm10") == [["chr1", 195471971], ["chr2", 182113224]]
    assert calls == ["https://umgear.org/tracks/genomes/mm10/mm10.chromInfo.txt"]


def test_build_assembly_array_tolerates_blank_lines_spaces_and_three_columns(fake_get):
    fake_get("chr1\t195154279\nchrZ    82529921\nchrM\t0\t16299\n\n")
    assert gosling_spec.build_assembly_array("mm39") == [["chr1", 195154279], ["chrZ", 82529921], ["chrM", 16299]]


def test_build_assembly_array_unsupported_assembly(fake_get):
    calls = fake_get("")
    with pytest.raises(ValueError, match="not supported"):
        gosling_spec.build_assembly_array("xenLae2")
    assert calls == []


def test_build_assembly_array_http_error(fake_get):
    fake_get("Not Found", status_code=404)
    with pytest.raises(ValueError, match="Failed to retrieve"):
        gosling_spec.build_assembly_array("hg38")


def test_build_assembly_json_from_array():
    assert gosling_spec.build_assembly_json_from_array([["chr1", 100], ["chrX", 50]]) == [
        {"chrom": "chr1", "chromStart": 1, "chromEnd": 100},
        {"chrom": "chrX", "chromStart": 1, "chromEnd": 50},
    ]
    assert gosling_spec.build_assembly_json_from_array([]) == []


# ---------------------------------------------------------------- GET /plot/<dataset_id>/gosling

def _find_view(node, view_id):
    """Returns the spec node with the given id (depth-first), or None."""
    if isinstance(node, dict):
        if node.get("id") == view_id:
            return node
        node = list(node.values())
    if isinstance(node, list):
        for child in node:
            found = _find_view(child, view_id)
            if found is not None:
                return found
    return None


@pytest.fixture
def spec_client(monkeypatch):
    from flask import Flask
    from flask_restful import Api

    monkeypatch.setattr(gosling_spec.geardb, "get_dataset_by_id", lambda **kwargs: object())
    monkeypatch.setattr(gosling_spec, "_fetch_tracks_from_hub", lambda hub_url, assembly: [])
    monkeypatch.setattr(gosling_spec, "get_gene_info", lambda gene, assembly: ("mm10.chr7:100000-200000", "Pou4f3"))
    monkeypatch.setattr(gosling_spec, "build_assembly_array", lambda assembly: ASSEMBLY_ARRAY)

    app = Flask(__name__)
    Api(app).add_resource(gosling_spec.GoslingSpec, "/plot/<dataset_id>/gosling")

    def get(**params):
        query = {"gene": "Pou4f3", "assembly": "mm10", "hub_url": "https://gear.example.org/hub.txt", **params}
        resp = app.test_client().get("/plot/DS1/gosling", query_string=query)
        body = resp.get_json()
        import json
        return resp.status_code, body, json.loads(body["spec"]) if body.get("spec") else None
    return get


def test_spec_without_saved_ranges_centers_on_gene(spec_client):
    status, body, spec = spec_client(zoom="true")
    assert status == 200
    assert body["regions"] == {"left": None, "right": None}
    assert "xDomain" not in _find_view(spec, "left-view")
    assert "xDomain" not in _find_view(spec, "right-view")


def test_spec_opens_panels_at_saved_ranges(spec_client):
    status, body, spec = spec_client(zoom="true", panel_a="chr7:150000-160000", panel_b="chr1:5000-9000")
    assert status == 200
    assert body["regions"] == {"left": "chr7:150000-160000", "right": "chr1:5000-9000"}
    assert _find_view(spec, "left-view")["xDomain"] == {"chromosome": "chr7", "interval": [150000, 160000]}
    assert _find_view(spec, "right-view")["xDomain"] == {"chromosome": "chr1", "interval": [5000, 9000]}


def test_spec_ignores_panel_b_without_zoom(spec_client):
    _, body, spec = spec_client(panel_a="chr7:150000-160000", panel_b="chr1:5000-9000")
    assert body["regions"] == {"left": "chr7:150000-160000", "right": None}
    assert _find_view(spec, "right-view") is None


def test_spec_ignores_invalid_saved_range(spec_client):
    status, body, spec = spec_client(zoom="true", panel_a="chr99:1-2", panel_b="nonsense")
    assert status == 200
    assert body["regions"] == {"left": None, "right": None}
    assert "xDomain" not in _find_view(spec, "left-view")


# ---------------------------------------------------------------- hub tracks built by hub2gos (#1426)

@pytest.fixture
def hub_spec(monkeypatch):
    """
    Calls GET /plot/<dataset_id>/gosling with the given hub tracks (dicts, as the hub parser returns
    them) and returns (status, body, spec). The hub fetch, gene lookup and chromosome sizes are stubbed.
    """
    import json

    from flask import Flask
    from flask_restful import Api

    monkeypatch.setattr(gosling_spec.geardb, "get_dataset_by_id", lambda **kwargs: object())
    monkeypatch.setattr(gosling_spec, "get_gene_info", lambda gene, assembly: ("mm10.chr7:100000-200000", "Pou4f3"))
    monkeypatch.setattr(gosling_spec, "build_assembly_array", lambda assembly: ASSEMBLY_ARRAY)

    app = Flask(__name__)
    Api(app).add_resource(gosling_spec.GoslingSpec, "/plot/<dataset_id>/gosling")

    def get(tracks, **params):
        monkeypatch.setattr(gosling_spec, "_fetch_tracks_from_hub", lambda hub_url, assembly: [dict(t) for t in tracks])
        query = {"gene": "Pou4f3", "assembly": "mm10", "hub_url": "https://gear.example.org/tracks/DS1/hub.txt", **params}
        resp = app.test_client().get("/plot/DS1/gosling", query_string=query)
        body = resp.get_json()
        return resp.status_code, body, json.loads(body["spec"]) if body.get("spec") else None
    return get


BAM_TRACK = {"track": "reads", "type": "bam", "bigDataUrl": "https://gear.example.org/tracks/DS1/reads.bam",
             "shortLabel": "Reads", "visibility": "dense"}
BAD_URL_TRACK = {"track": "signal", "type": "bigWig", "bigDataUrl": "https://gear.example.org/tracks/DS1/signal.txt",
                 "shortLabel": "Signal", "visibility": "dense"}
GOOD_BIGWIG_TRACK = {"track": "coverage", "type": "bigWig", "bigDataUrl": "https://gear.example.org/tracks/DS1/coverage.bw",
                     "shortLabel": "Coverage", "visibility": "dense"}
HIC_TRACK = {"track": "contacts", "type": "hic", "bigDataUrl": "https://gear.example.org/tracks/DS1/contacts.hic",
             "gos_url": "https://higlass.example.org/api/v1/tileset_info/?d=abc", "shortLabel": "Contacts", "visibility": "dense"}


def test_spec_reports_refused_bam_track(hub_spec):
    status, body, spec = hub_spec([BAM_TRACK, GOOD_BIGWIG_TRACK])
    assert status == 200
    assert _find_view(spec, "left-track-reads") is None
    assert _find_view(spec, "left-track-coverage") is not None
    skipped = body.get("skipped", [])
    assert [(s["track"], s["type"], s["reason"]) for s in skipped] == [("reads", "bam", "refused_type")]
    assert "resource-intensive" in skipped[0]["message"]


def test_spec_reports_track_with_bad_url(hub_spec):
    _, body, spec = hub_spec([BAD_URL_TRACK])
    assert _find_view(spec, "left-track-signal") is None
    assert [(s["track"], s["reason"]) for s in body.get("skipped", [])] == [("signal", "url_check")]


def test_spec_reports_skipped_tracks_once_with_both_panels(hub_spec):
    _, body, spec = hub_spec([BAM_TRACK, BAD_URL_TRACK], zoom="true")
    assert _find_view(spec, "right-view") is not None
    assert [s["track"] for s in body.get("skipped", [])] == ["reads", "signal"]


def test_spec_without_skipped_tracks_reports_empty_list(hub_spec):
    _, body, _ = hub_spec([GOOD_BIGWIG_TRACK])
    assert body.get("skipped") == []


def test_hidden_hic_track_does_not_count_as_hic_found(hub_spec):
    _, body, spec = hub_spec([{**HIC_TRACK, "visibility": "hide"}, GOOD_BIGWIG_TRACK])
    assert _find_view(spec, "left-view-contacts") is None
    assert body["hic_found"] is False


def test_visible_hic_track_is_highlighted_at_the_gene(hub_spec):
    _, body, spec = hub_spec([HIC_TRACK])
    assert body["hic_found"] is True
    highlight = _find_view(spec, "left-highlight-contacts")
    assert highlight is not None
    data = highlight["data"]
    [box] = data["values"]
    assert box[data["chromosomeField"]] == "chr7"
    assert [box[field] for field in ("x", "xe", "y", "ye")] == [100000, 200000, 100000, 200000]


def test_full_multiwig_view_is_taller_than_dense(hub_spec):
    def multiwig(visibility):
        return [
            {"track": "replicates", "container": "multiWig", "shortLabel": "Replicates", "visibility": visibility},
            {**GOOD_BIGWIG_TRACK, "track": "rep0", "parent": "replicates"},
        ]
    _, _, dense = hub_spec(multiwig("dense"))
    _, _, full = hub_spec(multiwig("full"))
    dense_height = _find_view(dense, "left-view-replicates")["height"]
    assert _find_view(full, "left-view-replicates")["height"] == dense_height * 1.5


def test_hub2gos_warnings_go_to_the_server_log(hub_spec, capfd):
    """hub2gos logs through the logging module; gEAR sends its warnings to stderr (Apache's error log)."""
    hub_spec([BAD_URL_TRACK])
    err = capfd.readouterr().err
    assert "WARNING (hub2gos):" in err
    assert "signal" in err
