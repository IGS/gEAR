"""gear.projection_registry: where projections are stored, and reading and writing each dataset's registry (#1143)."""

import hashlib
import json
import stat
import uuid
from pathlib import Path

import pytest
from gear import projection_registry as registry
from gear.search import projections as search_projections
from resources import common

GEAR_ROOT = Path(__file__).resolve().parents[2]


class TestLocation:
    def test_projections_live_under_the_cache_folder(self):
        assert registry.PROJECTIONS_ROOT == GEAR_ROOT / "www" / "cache" / "projections"

    def test_readers_use_the_shared_location(self):
        assert common.PROJECTIONS_BASE_DIR == registry.PROJECTIONS_ROOT
        assert search_projections.PROJECTIONS_ROOT == registry.PROJECTIONS_ROOT

    @pytest.mark.parametrize("script", ["download_projection.cgi", "update_share_id.cgi"])
    def test_cgis_use_the_shared_location(self, script):
        # The CGIs build the path from their own web root, so they can be tested from a copy
        source = (GEAR_ROOT / "www" / "cgi" / script).read_text()
        assert "PROJECTIONS_SUBDIR" in source
        assert '"projections"' not in source and "'projections'" not in source


def test_projection_id_matches_ids_already_on_disk():
    # Same formula as resources.projectr.create_new_uuid (see test_api_projectr_helpers.py)
    expected = str(uuid.UUID(hashlib.md5(b"DS1-cart1-nmf-False").hexdigest()))
    assert registry.projection_id("DS1", "cart1", "nmf", False) == expected


class TestReadRegistry:
    def test_missing_or_empty_file_is_empty(self, tmp_path):
        assert registry.read_registry(tmp_path / "projections.json") == {}
        (tmp_path / "projections.json").write_text("")
        assert registry.read_registry(tmp_path / "projections.json") == {}

    @pytest.mark.parametrize("text", ['{"GC1": [', "[]"])
    def test_invalid_registry_raises(self, tmp_path, text):
        (tmp_path / "projections.json").write_text(text)
        with pytest.raises(ValueError):
            registry.read_registry(tmp_path / "projections.json")


class TestWriteRegistry:
    def test_replaces_the_file_and_keeps_its_mode(self, tmp_path):
        path = tmp_path / "projections.json"
        path.write_text("{}")
        path.chmod(0o664)
        registry.write_registry({"GC1": []}, path)
        assert json.loads(path.read_text()) == {"GC1": []}
        assert stat.S_IMODE(path.stat().st_mode) == 0o664
        assert [p.name for p in tmp_path.iterdir()] == ["projections.json"]   # no temporary file left

    def test_new_file_is_readable_by_all(self, tmp_path):
        path = tmp_path / "projections.json"
        registry.write_registry({}, path)
        assert stat.S_IMODE(path.stat().st_mode) == 0o644


class TestMatchingConfigs:
    def test_old_formats_and_legacy_key_are_read(self):
        content = {
            "GC1": [{"uuid": "A", "algorithm": "nmf"}, {"uuid": "B", "algorithm": "nmf", "zscore": True}],
            "cart.GC1": [{"uuid": "C", "is_pca": 0}, {"uuid": "D", "is_pca": 1}],
        }
        assert [c["uuid"] for c in registry.matching_configs(content, "GC1", "nmf", False)] == ["A", "C"]
        assert [c["uuid"] for c in registry.matching_configs(content, "GC1", "pca", False)] == ["D"]

    def test_algorithm_wins_over_is_pca(self):
        content = {"GC1": [{"uuid": "A", "algorithm": "fixednmf", "is_pca": 1}]}
        assert [c["uuid"] for c in registry.matching_configs(content, "GC1", "fixednmf", False)] == ["A"]


class TestRenameGeneList:
    def test_moves_current_and_legacy_keys_only(self, tmp_path):
        path = tmp_path / "projections.json"
        path.write_text(json.dumps({"ab12": [{"uuid": "1"}], "cart.ab12": [{"uuid": "0"}],
                                    "ab1299": [{"uuid": "ab12-x"}]}))
        assert registry.rename_gene_list(path, "ab12", "new") is True
        assert json.loads(path.read_text()) == {"ab1299": [{"uuid": "ab12-x"}], "new": [{"uuid": "1"}, {"uuid": "0"}]}

    def test_registry_without_the_list_is_left_alone(self, tmp_path):
        path = tmp_path / "projections.json"
        path.write_text('{"other": []}')
        before = path.stat().st_mtime_ns
        assert registry.rename_gene_list(path, "ab12", "new") is False
        assert path.stat().st_mtime_ns == before
