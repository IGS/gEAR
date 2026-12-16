"""Turning Jupyter notebooks off with [jupyterhub] enabled in gear.ini (on when left out)."""

from configparser import ConfigParser
from pathlib import Path

import pytest

from gear.notebooks import notebooks_enabled
from helpers.cgi_harness import run_cgi

FAKE_CONFIG = {"gear.serverconfig": Path(__file__).parent / "fakes" / "notebooks_serverconfig.py"}

# gear.ini contents, and whether notebooks should be on
CASES = [
    ("", True),                                     # gear.ini predates the setting
    ("[jupyterhub]\n", True),                       # section without the key
    ("[jupyterhub]\nenabled = 1\n", True),
    ("[jupyterhub]\nenabled = 0\n", False),
    ("[jupyterhub]\nenabled = false\n", False),
    ("[jupyterhub]\nenabled = maybe\n", True),      # not a yes/no value: leave the feature on
]


@pytest.mark.parametrize("ini, expected", CASES)
def test_notebooks_enabled(ini, expected):
    config = ConfigParser()
    config.read_string(ini)
    assert notebooks_enabled(config) is expected


def run(script, tmp_path, ini, **query):
    ini_path = tmp_path / "gear.ini"
    ini_path.write_text(ini)
    return run_cgi(script, query=query, fake_modules=FAKE_CONFIG, env={"GEAR_TEST_INI": str(ini_path)})


class TestCatalog:
    def test_lists_notebooks_when_setting_is_missing(self, tmp_path):
        data = run("get_jupyter_notebook_catalog.cgi", tmp_path, "").json()
        assert data["enabled"] is True
        assert any(nb["id"] == "getting_started" for nb in data["notebooks"])

    def test_empty_when_turned_off(self, tmp_path):
        result = run("get_jupyter_notebook_catalog.cgi", tmp_path, "[jupyterhub]\nenabled = 0\n")
        assert result.status == 200
        assert result.json() == {"enabled": False, "notebooks": []}


class TestLaunch:
    def test_refused_when_turned_off(self, tmp_path):
        result = run("get_jupyter_notebook_launch_url.cgi", tmp_path, "[jupyterhub]\nenabled = 0\n",
                     share_id="abc", session_id="s1", language="python")
        assert result.status == 403
        assert result.json() == {"error": "Jupyter notebooks are turned off on this portal"}

    def test_checks_continue_when_turned_on(self, tmp_path):
        """Past the setting check, the usual request validation runs."""
        result = run("get_jupyter_notebook_launch_url.cgi", tmp_path, "[jupyterhub]\nenabled = 1\n", language="python")
        assert result.status == 400
        assert result.json() == {"error": "No share_id provided"}
