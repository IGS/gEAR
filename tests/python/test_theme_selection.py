import re
import shutil
import subprocess
from pathlib import Path

import pytest


CSS_DIR = Path(__file__).resolve().parents[2] / "www" / "css"
THEME_SOURCE = CSS_DIR / "gear-theme-purple.scss"
THEME_CSS = CSS_DIR / "gear-theme-purple.css"


def luminance(color):
    if len(color) == 4:
        color = "#" + "".join(char * 2 for char in color[1:])
    channels = [int(color[index : index + 2], 16) / 255 for index in (1, 3, 5)]
    linear = [
        value / 12.92 if value <= 0.04045 else ((value + 0.055) / 1.055) ** 2.4
        for value in channels
    ]
    return sum(value * weight for value, weight in zip(linear, (0.2126, 0.7152, 0.0722)))


def contrast(first, second):
    light, dark = sorted((luminance(first), luminance(second)), reverse=True)
    return (light + 0.05) / (dark + 0.05)


def variables(css):
    return dict(re.findall(r"(--gear-[\w-]+):\s*(#[0-9a-fA-F]+)\s*;", css))


def test_checked_in_theme_matches_primary_and_has_readable_selection():
    css = THEME_CSS.read_text()
    theme = variables(css)
    primary = re.search(
        r"\.button\.is-primary\s*\{\s*background-color:\s*(#[0-9a-fA-F]+)", css
    )
    assert primary
    assert theme["--gear-bg-primary"].lower() == primary.group(1).lower()
    assert contrast(theme["--gear-bg-primary"], theme["--gear-text-on-primary"]) >= 4.5


@pytest.mark.skipif(shutil.which("sass") is None, reason="Dart Sass is not installed")
def test_theme_selection_contrast_for_all_portal_colors():
    source = THEME_SOURCE.read_text()
    primary_colors = re.findall(
        r"^\s*(?://)?\$gear-bg-primary:\s*(#[0-9a-fA-F]{6})\s*;",
        source,
        re.MULTILINE,
    )
    assert len(primary_colors) >= 6
    source = source.split("// Update some of Bulma's global variables")[0]
    source += "\n".join(
        f".test-{index} {{ background: {color}; color: accessible-text-color({color}); }}"
        for index, color in enumerate(primary_colors + ["#757575", "#777777"])
    )
    result = subprocess.run(
        ["sass", "--stdin", "--no-source-map", "--silence-deprecation=if-function"],
        input=source,
        text=True,
        capture_output=True,
        check=True,
    )
    pairs = re.findall(
        r"\.test-\d+\s*\{\s*background:\s*(#[0-9a-fA-F]+);\s*color:\s*(#[0-9a-fA-F]+);",
        result.stdout,
    )
    assert len(pairs) == len(primary_colors) + 2
    for background, foreground in pairs:
        assert contrast(background, foreground) >= 4.5, (background, foreground)


@pytest.mark.parametrize(
    ("filename", "selector"),
    [
        ("expression.css", "ul#gene-result-list li.is-selected"),
        ("projection.css", "ul#pattern-result-list li.is-selected"),
    ],
)
def test_selected_rows_use_theme_colors_with_fallbacks(filename, selector):
    css = (CSS_DIR / filename).read_text()
    rule = re.search(re.escape(selector) + r"\s*\{([^}]+)\}", css)
    assert rule
    assert "background-color: var(--gear-bg-primary, #362E5C)" in rule.group(1)
    assert "color: var(--gear-text-on-primary, #fff)" in rule.group(1)
