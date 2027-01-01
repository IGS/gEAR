"""
The curator's "API default" maps (www/js/helpers/curator-config-defaults.js, #1380).

The Scanpy and multigene curators drop a setting from a saved display when it equals the API's default.
That is only safe if each map really matches what the API uses for a missing key, and what the curator
control shows when a reopened display has no value for it. These tests check both.
"""

import ast
import json
import re
from pathlib import Path

import pytest
from resources import tsne_data

WWW = Path(__file__).resolve().parents[2] / "www"
DEFAULTS_JS = WWW / "js" / "helpers" / "curator-config-defaults.js"
MG_PLOTLY_DATA = WWW / "api" / "resources" / "mg_plotly_data.py"

# map name -> (curator JS that uses it, class prefix of its controls)
MAPS = {
    "SINGLE_GENE_SCANPY_DEFAULTS": ("dataset_curator.js", "js-tsne-"),
    "MULTIGENE_SCANPY_DEFAULTS": ("multigene_curator.js", "js-tsne-"),
    "GENES_AS_AXIS_DEFAULTS": ("multigene_curator.js", "js-dash-"),
    "GENES_AS_DATA_DEFAULTS": ("multigene_curator.js", "js-dash-"),
}

# Their curator inputs show a starting value that is only sent when another option enables them
# (plot-by-group for max_columns, the override box for marker_size). Otherwise the curator sends null.
STARTING_VALUE_ONLY = {"max_columns", "marker_size"}


def load_maps():
    source = DEFAULTS_JS.read_text()
    maps = {name: json.loads(body) for name, body in re.findall(r"export const (\w+) = (\{.*?\n\});", source, re.DOTALL)}
    assert set(maps) == set(MAPS)
    return maps


DEFAULT_MAPS = load_maps()


def mg_plotly_api_defaults():
    """{key: default} for every req.get(key, default) and _number_param(req, key, default) in MGPlotlyData."""
    source = MG_PLOTLY_DATA.read_text()
    defaults = {key: ast.literal_eval(value) for key, value in re.findall(r"req\.get\(['\"](\w+)['\"],\s*([^)#]+?)\)", source)}
    defaults.update({key: ast.literal_eval(value) for key, value in re.findall(r'_number_param\(req, "(\w+)", (-?[\d.]+)\)', source)})
    return defaults


API_DEFAULTS = {
    "SINGLE_GENE_SCANPY_DEFAULTS": {arg.name: arg.default for arg in tsne_data.single_gene_parser.args},
    "MULTIGENE_SCANPY_DEFAULTS": {arg.name: arg.default for arg in tsne_data.multi_gene_parser.args},
    "GENES_AS_AXIS_DEFAULTS": mg_plotly_api_defaults(),
    "GENES_AS_DATA_DEFAULTS": mg_plotly_api_defaults(),
}


@pytest.mark.parametrize("map_name", MAPS)
def test_map_matches_api_defaults(map_name):
    """Every listed default is what the API uses when the key is missing."""
    api = API_DEFAULTS[map_name]
    for key, value in DEFAULT_MAPS[map_name].items():
        assert key in api, f"{map_name}.{key} is not a setting the API reads"
        assert value == api[key], f"{map_name}.{key}: map says {value!r}, API default is {api[key]!r}"


def curator_controls(js_file, prefix):
    """{config key: element class} from the classElt2Prop blocks of a curator, for classes with the given prefix."""
    source = (WWW / "js" / js_file).read_text()
    controls = {}
    for block in re.findall(r"classElt2Prop\s*=\s*\{(.*?)\};", source, re.DOTALL):
        for cls, key in re.findall(r'"(js-[\w-]+)"\s*:\s*"(\w+)"', block):
            if cls.startswith(prefix):
                controls[key] = cls
    return controls


PLOT_CONFIG_INPUTS = [
    tag
    for page in (WWW / "include" / "plot_config").rglob("*.html")
    for tag in re.findall(r"<input[^>]*>", page.read_text())
]


def html_default(cls):
    """The starting value of the curator inputs with this class: True/False for checkboxes, a number, or None if no static input."""
    tags = [tag for tag in PLOT_CONFIG_INPUTS if re.search(rf'class="[^"]*\b{re.escape(cls)}\b', tag)]
    values = set()
    for tag in tags:
        if 'type="checkbox"' in tag:
            values.add(bool(re.search(r"\schecked\b", tag)))
        elif 'type="number"' in tag:
            match = re.search(r'value="(-?[\d.]+)"', tag)
            values.add(float(match.group(1)) if match else None)
    assert len(values) <= 1, f"{cls} starts with different values in different places: {values}"
    return values.pop() if values else "not a static input"


@pytest.mark.parametrize("map_name", MAPS)
def test_curator_controls_start_at_the_api_default(map_name):
    """A key left out of a saved display reopens at the control's starting value, so that must equal the API default."""
    js_file, prefix = MAPS[map_name]
    controls = curator_controls(js_file, prefix)
    checked = 0
    for key, value in DEFAULT_MAPS[map_name].items():
        if key not in controls or key in STARTING_VALUE_ONLY:
            continue
        start = html_default(controls[key])
        if start == "not a static input":
            continue
        expected = float(value) if isinstance(value, (int, float)) and not isinstance(value, bool) else value
        assert start == expected, f"{map_name}.{key}: curator starts at {start!r}, API default is {value!r}"
        checked += 1
    assert checked, f"no {map_name} control was checked"
