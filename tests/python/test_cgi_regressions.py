"""Regression tests for closed GitHub issues in CGI scripts (one class per issue or area)."""

import json
import re
import shutil
import uuid
from pathlib import Path

import pytest
from helpers.cgi_harness import CGI_DIR, run_cgi

FAKES = Path(__file__).resolve().parent / "fakes"
USERHISTORY = {"gear.userhistory": FAKES / "accounts_userhistory.py"}
SESSIONS = {"owner": 1, "other": 2}


def assert_clean_exit(result):
    assert result.returncode == 0, result.stderr[-2000:]
    assert "Traceback" not in result.stderr, result.stderr[-2000:]


# ---------------------------------------------------------------- get_shared_info.cgi

class TestGetSharedInfo:
    EMPTY = {"gene_symbol": None, "dataset_label": None, "layout_label": None, "owner_name": None}
    DB = {
        "users": {"1": {"user_name": "Sally Nguyen"}},
        "datasets": [{"id": "DS1", "share_id": "S1", "owner_id": 1, "title": "Utricle",
                      "owner_display": {"plotly_config": '{"gene_symbol": "Sox2"}'}}],
        "layouts": [{"id": 10, "share_id": "L1", "user_id": 1, "label": "My collection",
                     "members": [{"dataset_id": "DS1"}]},
                    {"id": 11, "share_id": "L2", "user_id": 1, "label": "Empty collection"}],
    }

    @pytest.mark.parametrize("query", [{"dataset_share_id": "NOPE"}, {"layout_share_id": "NOPE"},
                                       {"dataset_share_id": "null", "layout_share_id": "null"}, {}])
    def test_unknown_share_id_returns_empty_info(self, query):
        """Regression for #1001: an unknown dataset or collection share ID returns empty JSON, not an UnboundLocalError."""
        result = run_cgi("get_shared_info.cgi", db=self.DB, query=query)
        assert_clean_exit(result)
        assert result.json() == self.EMPTY

    def test_dataset_share(self):
        """Regression for #1001: a known dataset share returns its title, owner and the owner's curated gene."""
        result = run_cgi("get_shared_info.cgi", db=self.DB, query={"dataset_share_id": "S1"})
        assert result.json() == {**self.EMPTY, "dataset_label": "Utricle", "owner_name": "Sally Nguyen",
                                 "gene_symbol": "Sox2"}

    def test_layout_share_uses_first_dataset(self):
        """Regression for #1001: a known collection share returns its label, owner and its first dataset's gene."""
        result = run_cgi("get_shared_info.cgi", db=self.DB, query={"layout_share_id": "L1"})
        assert result.json() == {**self.EMPTY, "layout_label": "My collection", "owner_name": "Sally Nguyen",
                                 "gene_symbol": "Sox2"}

    def test_empty_layout_share(self):
        """Regression for #1001: a collection with no datasets still returns its label and owner."""
        result = run_cgi("get_shared_info.cgi", db=self.DB, query={"layout_share_id": "L2"})
        assert_clean_exit(result)
        assert result.json() == {**self.EMPTY, "layout_label": "Empty collection", "owner_name": "Sally Nguyen"}


# ---------------------------------------------------------------- search_genes.cgi

class TestSearchGenesHistory:
    DB = {"sessions": SESSIONS, "genes": [{"gene_symbol": "Sox2", "organism_id": 1}],
          "layouts": [{"id": 10, "share_id": "L1", "user_id": 1, "label": "Hearing"}]}

    def run(self, **query):
        return run_cgi("search_genes.cgi", db=self.DB, fake_modules=USERHISTORY,
                       query={"search_gene_symbol": "Sox2", "exact_match": "true", **query})

    @pytest.mark.parametrize("layout_share_id", ["NOPE", None])
    def test_unknown_layout_writes_no_history(self, layout_share_id):
        """Regression for #940: a logged-in search with an unknown layout_share_id logs no history and doesn't crash."""
        query = {"session_id": "owner"}
        if layout_share_id:
            query["layout_share_id"] = layout_share_id
        result = self.run(**query)
        assert_clean_exit(result)
        assert result.json() == {"sox2": {"by_organism": {"1": [{"gene_symbol": "Sox2", "organism_id": 1}]}}}
        assert not result.logged("userhistory.add_record")

    def test_known_layout_writes_history(self):
        """Regression for #940: a logged-in search with a known collection is still recorded in the user's history."""
        result = self.run(session_id="owner", layout_share_id="L1")
        assert_clean_exit(result)
        (record,) = result.logged("userhistory.add_record")
        assert record["user_id"] == 1 and record["layout_share_id"] == "L1"
        assert record["entry_category"] == "gene_search" and record["label"] == '"Sox2" in Hearing'

    def test_anonymous_search_writes_no_history(self):
        """Regression for #940: an anonymous search logs no history."""
        result = self.run(layout_share_id="L1")
        assert_clean_exit(result)
        assert "sox2" in result.json()
        assert not result.logged("userhistory.add_record")


# ---------------------------------------------------------------- get_gene_cart_members.cgi

@pytest.mark.parametrize("session", [None, "expired"])
def test_gene_cart_members_without_login(session):
    """Regression for #963: an anonymous (or unrecognised-session) request for a public gene list returns its genes."""
    db = {"sessions": SESSIONS,
          "gene_carts": [{"id": 5, "share_id": "GC1", "user_id": 1, "gctype": "unweighted-list", "is_public": 1}],
          "sql": [{"match": "FROM gene_cart_member", "rows": [[11, "Sox2"]]}]}
    query = {"share_id": "GC1"}
    if session:
        query["session_id"] = session
    result = run_cgi("get_gene_cart_members.cgi", db=db, query=query)
    assert result.json() == {"gene_symbols": [{"id": 11, "label": "Sox2"}], "success": 1}
    assert result.writes() == []


# ---------------------------------------------------------------- update_share_id.cgi (gene lists)

class TestUpdateGeneCartShareId:
    """Runs a copy of update_share_id.cgi from a temporary www/ so cart and projection files are disposable."""

    OLD, NEW = "ab12cd34", "my-markers"

    @pytest.fixture
    def www(self, tmp_path):
        www = tmp_path / "www"
        (www / "cgi").mkdir(parents=True)
        shutil.copy2(CGI_DIR / "update_share_id.cgi", www / "cgi" / "update_share_id.cgi")
        for sub in ("carts", "projections/by_dataset", "projections/by_genecart"):
            (www / sub).mkdir(parents=True)
        (www / "carts" / f"cart.{self.OLD}.tab").write_text("id\tgene\tP1\n")
        (www / "carts" / f"cart.{self.OLD}.h5ad").write_bytes(b"h5ad")
        return www

    def run(self, www, session_id="owner", gctype="weighted-list"):
        db = {"sessions": SESSIONS,
              "gene_carts": [{"id": 6, "share_id": self.OLD, "user_id": 1, "gctype": gctype}]}
        return run_cgi(str(www / "cgi" / "update_share_id.cgi"), db=db, query={
            "session_id": session_id, "scope": "genecart", "share_id": self.OLD, "new_share_id": self.NEW})

    def cart_files(self, www):
        return sorted(p.name for p in (www / "carts").iterdir())

    def test_weighted_cart_files_are_renamed(self, www):
        """Regression for #978: renaming a weighted gene list's share ID also renames its cart.<id>.tab/.h5ad files."""
        result = self.run(www)
        assert_clean_exit(result)
        assert result.json() == {"error": "", "success": 1}
        assert result.logged("gene_cart.save_change", self.NEW)
        assert self.cart_files(www) == [f"cart.{self.NEW}.h5ad", f"cart.{self.NEW}.tab"]

    def test_other_carts_containing_the_old_id_are_not_renamed(self, www):
        """Regression for #978: only this list's own files are renamed, not other carts whose names contain its ID."""
        (www / "carts" / f"cart.{self.OLD}99.tab").write_text("other list\n")
        (www / "carts" / f"cart.x{self.OLD}.h5ad").write_bytes(b"other list")
        assert self.run(www).json()["success"] == 1
        assert self.cart_files(www) == sorted([f"cart.{self.NEW}.h5ad", f"cart.{self.NEW}.tab",
                                               f"cart.{self.OLD}99.tab", f"cart.x{self.OLD}.h5ad"])

    def test_non_owner_is_refused(self, www):
        """Regression for #978: another user can't rename the list or its files."""
        result = self.run(www, session_id="other")
        assert result.json() == {"error": "User does not own this genecart.", "success": 0}
        assert not result.logged("gene_cart.save_change")
        assert result.writes() == []
        assert self.cart_files(www) == [f"cart.{self.OLD}.h5ad", f"cart.{self.OLD}.tab"]


    def test_projection_keys_are_renamed_without_touching_other_ids(self, www):
        """Renaming a gene list updates only its own key in each dataset's projections.json; other lists' keys and
        projection IDs that contain its ID as a substring are left alone (this used to be a find-and-replace)."""
        by_dataset = www / "projections" / "by_dataset"
        configs = {
            self.OLD: [{"uuid": "u1", "algorithm": "nmf", "zscore": False}],
            f"cart.{self.OLD}": [{"uuid": "u0", "algorithm": "pca", "zscore": False}],
            f"{self.OLD}99": [{"uuid": f"{self.OLD}-not-mine", "algorithm": "nmf", "zscore": False}],
        }
        (by_dataset / "DS1").mkdir()
        (by_dataset / "DS1" / "projections.json").write_text(json.dumps(configs))
        (by_dataset / "DS2").mkdir()
        untouched = json.dumps({"other": [{"uuid": f"x{self.OLD}"}]})
        (by_dataset / "DS2" / "projections.json").write_text(untouched)

        assert self.run(www, gctype="unweighted-list").json()["success"] == 1

        renamed = json.loads((by_dataset / "DS1" / "projections.json").read_text())
        assert renamed == {
            f"{self.OLD}99": configs[f"{self.OLD}99"],
            self.NEW: configs[self.OLD] + configs[f"cart.{self.OLD}"],
        }
        assert (by_dataset / "DS2" / "projections.json").read_text() == untouched

    def test_genecart_projection_dir_is_renamed(self, www):
        """Only this gene list's own projections/by_genecart directory is renamed."""
        by_genecart = www / "projections" / "by_genecart"
        for name in (self.OLD, f"{self.OLD}99"):
            (by_genecart / name).mkdir()
            (by_genecart / name / "projections.json").write_text("{}")

        assert self.run(www, gctype="unweighted-list").json()["success"] == 1
        assert sorted(p.name for p in by_genecart.iterdir()) == sorted([self.NEW, f"{self.OLD}99"])
        assert (by_genecart / self.NEW / "projections.json").read_text() == "{}"

    def test_missing_projection_dirs_do_not_fail_the_rename(self, www):
        """A site with no projections yet (no projections/ directory) still renames the list cleanly."""
        shutil.rmtree(www / "projections")
        result = self.run(www)
        assert_clean_exit(result)
        assert result.json() == {"error": "", "success": 1}
        assert self.cart_files(www) == [f"cart.{self.NEW}.h5ad", f"cart.{self.NEW}.tab"]


# ---------------------------------------------------------------- remove_dataset.cgi

class TestRemoveDataset:
    DB = {"sessions": SESSIONS, "sql": [{"match": "FROM dataset d WHERE d.id", "rows": [["DS1", 1]]}]}

    def test_owner_removes_dataset(self):
        """Regression for #860: deleting from layout_displays uses multi-table DELETE syntax (it joins dataset_display)."""
        result = run_cgi("remove_dataset.cgi", db=self.DB, query={"session_id": "owner", "dataset_id": "DS1"})
        assert result.json() == {"success": 1, "dataset": []}
        layout_displays, shares, dataset = result.writes()
        assert layout_displays["query"].startswith(
            "DELETE layout_displays FROM layout_displays JOIN dataset_display "
            "ON layout_displays.display_id = dataset_display.id")
        assert layout_displays["params"] == ["DS1"]
        assert shares["query"] == "DELETE FROM dataset_shares WHERE dataset_id = %s" and shares["params"] == ["DS1"]
        assert dataset["query"].startswith("UPDATE dataset SET marked_for_removal = 1") and dataset["params"] == ["DS1"]
        assert result.logged("commit")

    @pytest.mark.parametrize("session, dataset_id", [("other", "DS1"), (None, "DS1"), ("owner", "NOPE")])
    def test_non_owner_is_refused(self, session, dataset_id):
        """Regression for #860: someone who doesn't own the dataset (or an unknown dataset) gets an error and no writes."""
        db = self.DB if dataset_id == "DS1" else {"sessions": SESSIONS}
        query = {"dataset_id": dataset_id}
        if session:
            query["session_id"] = session
        result = run_cgi("remove_dataset.cgi", db=db, query=query)
        assert result.json() == {"success": 0,
                                 "error": "Not able to remove dataset. User does not own the dataset."}
        assert result.writes() == []
        assert not result.logged("commit")


# ---------------------------------------------------------------- delete_dataset_analysis.cgi

class TestDeleteDatasetAnalysis:
    """Uses the real gear.analysis with its root moved to tmp_path (fakes/regress_analysis.py)."""

    DATASET_ID = "5f0c1a6e-0000-4000-8000-000000000001"
    ANALYSIS_ID = "9d7e2b4c-1111-4111-8111-111111111111"
    DB = {"sessions": SESSIONS, "datasets": [{"id": DATASET_ID, "owner_id": 1}]}

    def run(self, root, session_id="owner", **form):
        form = {"session_id": session_id, "dataset_id": self.DATASET_ID, **form}
        return run_cgi("delete_dataset_analysis.cgi", db=self.DB, form=form, env={"REGRESS_ROOT_DIR": str(root)},
                       fake_modules={"gear.analysis": FAKES / "regress_analysis.py"})

    def saved_dir(self, root, user_id, analysis_id):
        path = root / "www" / "analyses" / "by_user" / str(user_id) / self.DATASET_ID / analysis_id
        path.mkdir(parents=True)
        (path / f"{self.DATASET_ID}.h5ad").write_bytes(b"h5ad")
        return path

    @pytest.fixture
    def primary(self, tmp_path):
        datasets = tmp_path / "www" / "datasets"
        datasets.mkdir(parents=True)
        (datasets / f"{self.DATASET_ID}.h5ad").write_bytes(b"primary")
        return datasets

    def test_owner_deletes_saved_analysis(self, tmp_path):
        """Regression for #1151: a user's saved analysis (UUID-named directory) is deleted, and nothing else."""
        target = self.saved_dir(tmp_path, 1, self.ANALYSIS_ID)
        sibling = self.saved_dir(tmp_path, 1, str(uuid.uuid4()))
        result = self.run(tmp_path, analysis_id=self.ANALYSIS_ID, analysis_type="user_saved")
        assert result.json() == {"success": 1}
        assert not target.exists() and sibling.exists()

    def test_missing_type_cannot_delete_primary_files(self, tmp_path, primary):
        """Regression for #1151: with no analysis_type (so a primary analysis), the www/datasets directory is not deleted."""
        result = self.run(tmp_path, analysis_id=self.ANALYSIS_ID)
        assert result.json()["success"] == 0
        assert (primary / f"{self.DATASET_ID}.h5ad").read_bytes() == b"primary"

    def test_primary_type_is_refused(self, tmp_path, primary):
        """Regression for #1151: an explicit primary analysis is refused."""
        result = self.run(tmp_path, analysis_id=self.DATASET_ID, analysis_type="primary")
        assert result.json() == {"success": 0, "error": "Cannot delete primary analyses"}
        assert (primary / f"{self.DATASET_ID}.h5ad").exists()

    @pytest.mark.parametrize("analysis_id", ["my-analysis", f"{ANALYSIS_ID}x"])
    def test_non_uuid_directory_is_refused(self, tmp_path, analysis_id):
        """Regression for #1151: a directory whose name is not a UUID is never deleted."""
        target = self.saved_dir(tmp_path, 1, analysis_id)
        result = self.run(tmp_path, analysis_id=analysis_id, analysis_type="user_saved")
        assert result.json()["success"] == 0
        assert target.exists()

    def test_path_in_analysis_id_cannot_reach_another_users_analysis(self, tmp_path):
        """Regression for #1151: analysis_id "../../2/<dataset>/<uuid>" can't delete user 2's analysis (its basename is a UUID)."""
        self.saved_dir(tmp_path, 1, str(uuid.uuid4()))    # user 1's own dataset directory exists
        victim = self.saved_dir(tmp_path, 2, self.ANALYSIS_ID)
        result = self.run(tmp_path, analysis_id=f"../../2/{self.DATASET_ID}/{self.ANALYSIS_ID}",
                          analysis_type="user_saved")
        assert result.json()["success"] == 0
        assert victim.exists()

    def test_public_analysis_cannot_be_deleted(self, tmp_path):
        """Regression for #1151: only the user's own saved/unsaved analyses can be deleted, not a public one."""
        public = tmp_path / "www" / "analyses" / "by_dataset" / self.DATASET_ID / self.ANALYSIS_ID
        public.mkdir(parents=True)
        result = self.run(tmp_path, session_id="other", analysis_id=self.ANALYSIS_ID, analysis_type="public")
        assert result.json()["success"] == 0
        assert public.exists()

    def test_other_users_analysis_is_not_found(self, tmp_path):
        """Regression for #1151: another user's request resolves to their own (missing) directory, so nothing is deleted."""
        target = self.saved_dir(tmp_path, 1, self.ANALYSIS_ID)
        result = self.run(tmp_path, session_id="other", analysis_id=self.ANALYSIS_ID, analysis_type="user_saved")
        assert result.json() == {"success": 0, "error": "Analysis not found"}
        assert target.exists()

    def test_anonymous_is_refused(self, tmp_path):
        """Regression for #1151: an anonymous request deletes nothing."""
        target = self.saved_dir(tmp_path, 1, self.ANALYSIS_ID)
        result = self.run(tmp_path, session_id="", analysis_id=self.ANALYSIS_ID, analysis_type="user_saved")
        assert result.json() == {"success": 0, "error": "User not found"}
        assert target.exists()


# ---------------------------------------------------------------- get_h5ad_dataset_list.cgi

class TestH5adDatasetListShareId:
    DB = {"sessions": SESSIONS, "datasets": [
        {"id": "PUB", "share_id": "SPUB", "owner_id": 1, "is_public": 1},
        {"id": "PRIV", "share_id": "SPRIV", "owner_id": 1, "is_public": 0},
        {"id": "ODD", "share_id": "null", "owner_id": 1, "is_public": 0},
    ]}

    def ids(self, body):
        return {key: [d["id"] for d in body[key]["datasets"]] for key in ("user", "public", "shared_with_user")}

    @pytest.mark.parametrize("session", [None, "other"])
    def test_share_id_adds_a_dataset_the_user_cant_otherwise_see(self, session):
        """Regression for #1010/#1094: a share_id for a private dataset adds it to "shared_with_user"."""
        query = {"share_id": "SPRIV"}
        if session:
            query["session_id"] = session
        result = run_cgi("get_h5ad_dataset_list.cgi", db=self.DB, query=query)
        assert self.ids(result.json()) == {"user": [], "public": ["PUB"], "shared_with_user": ["PRIV"]}

    def test_share_id_already_listed_is_not_duplicated(self):
        """Regression for #1010/#1094: a share_id for a dataset already listed isn't added again."""
        result = run_cgi("get_h5ad_dataset_list.cgi", db=self.DB, query={"session_id": "owner", "share_id": "SPUB"})
        assert self.ids(result.json()) == {"user": ["PUB", "PRIV", "ODD"], "public": ["PUB"], "shared_with_user": []}

    @pytest.mark.parametrize("share_id", ["null", "NOPE"])
    def test_null_or_unknown_share_id_adds_nothing(self, share_id):
        """Regression for #1010/#1094: share_id "null" is treated as no share_id, and an unknown one adds nothing."""
        result = run_cgi("get_h5ad_dataset_list.cgi", db=self.DB, query={"session_id": "other", "share_id": share_id})
        assert self.ids(result.json()) == {"user": [], "public": ["PUB"], "shared_with_user": []}


class TestIssue1385DatasetListLogTransformation:
    DB = {"sessions": SESSIONS, "datasets": [
        {"id": "LOG10", "owner_id": 1, "dtype": "bulk-rnaseq", "log_transformation": "log10 transformation"},
        {"id": "UNKNOWN", "owner_id": 1, "dtype": "bulk-rnaseq"},
    ]}

    def test_datasets_carry_their_log_transformation(self):
        """Regression for #1385: the comparison page locks "Report output as" from each listed dataset's log_transformation."""
        body = run_cgi("get_h5ad_dataset_list.cgi", db=self.DB, query={"session_id": "owner", "tool": "compare-tool"}).json()
        listed = {d["id"]: d["log_transformation"] for d in body["user"]["datasets"]}
        assert listed == {"LOG10": "log10 transformation", "UNKNOWN": None}


class TestH5adDatasetListTypes:
    """Each tool passes its name so only the dataset types it supports are listed (lib/gear/analysis_tools.py)."""
    DB = {"sessions": SESSIONS, "datasets": [
        {"id": "SC", "owner_id": 1, "dtype": "single-cell-rnaseq"},
        {"id": "SPATIAL", "owner_id": 1, "dtype": "spatial"},
        {"id": "BULK", "share_id": "SBULK", "owner_id": 1, "dtype": "bulk-rnaseq"},
        {"id": "SVG", "owner_id": 2, "dtype": "svg-expression", "is_public": 0, "shared_with": [1]},
    ]}

    def ids(self, **query):
        body = run_cgi("get_h5ad_dataset_list.cgi", db=self.DB, query=query).json()
        return {key: sorted(d["id"] for d in body[key]["datasets"]) for key in ("user", "public", "shared_with_user")}

    @pytest.mark.parametrize("tool, user, shared", [
        ("sc-workbench", ["SC", "SPATIAL"], []),
        ("compare-tool", ["BULK", "SC", "SPATIAL"], []),
        ("dataset-curator", ["BULK", "SC", "SPATIAL"], ["SVG"]),
        (None, ["BULK", "SC", "SPATIAL"], ["SVG"]),
        ("unknown-tool", ["BULK", "SC", "SPATIAL"], ["SVG"]),
    ])
    def test_only_the_tools_types_are_listed(self, tool, user, shared):
        query = {"session_id": "owner"}
        if tool:
            query["tool"] = tool
        assert self.ids(**query) == {"user": user, "public": user, "shared_with_user": shared}

    def test_share_id_does_not_add_an_unsupported_type(self):
        assert self.ids(session_id="other", share_id="SBULK", tool="sc-workbench") == \
            {"user": [], "public": ["SC", "SPATIAL"], "shared_with_user": []}


# ---------------------------------------------------------------- search_datasets.cgi / search_gene_carts.cgi

# Owners who share a group with the user (gear.search.access)
GROUP_SUBQUERY = re.compile(
    r"IN \(SELECT DISTINCT \w+\.user_id FROM user_group_membership \w+ WHERE \w+\.group_id IN "
    r"\(SELECT \w+\.group_id FROM user_group_membership \w+ WHERE \w+\.user_id = %s\)\)")
EMPTY_PARENS = re.compile(r"\(\s*\)")


def main_query(result, table):
    (entry,) = [e for e in result.logged("sql") if f"FROM {table}" in e["query"] and "COUNT(" not in e["query"]]
    return entry


@pytest.mark.parametrize("script, table, key", [
    ("search_datasets.cgi", "dataset d", "datasets"),
    ("search_gene_carts.cgi", "gene_cart gc", "gene_carts"),
])
class TestSearchOwnership:
    def run(self, script, **query):
        return run_cgi(script, db={"sessions": SESSIONS}, fake_modules=USERHISTORY, query=query)

    def test_group_ownership_with_no_matches_is_empty(self, script, table, key):
        """Regression for #787: ownership=group adds the user_group_membership subquery and returns no results, not an error."""
        result = self.run(script, session_id="owner", ownership="group")
        assert_clean_exit(result)
        body = result.json()
        assert body["success"] == 1 and body[key] == [] and body["pagination"]["total_results"] == 0
        entry = main_query(result, table)
        assert GROUP_SUBQUERY.search(entry["query"])
        assert entry["params"] == [1]

    def test_shared_only_ownership_is_empty_not_an_error(self, script, table, key):
        """Regression for #787: ownership=shared alone (nothing shared) returns no results instead of an SQL error."""
        result = self.run(script, session_id="owner", ownership="shared")
        body = result.json()
        assert body["success"] == 1 and body[key] == []
        assert not EMPTY_PARENS.search(main_query(result, table)["query"])

    def test_unrecognized_ownership_is_empty_not_an_error(self, script, table, key):
        """An ownership value with no matching filter returns no results instead of an SQL error from "AND ()"."""
        result = self.run(script, session_id="owner", ownership="nonsense")
        body = result.json()
        assert body["success"] == 1 and body[key] == []
        assert not EMPTY_PARENS.search(main_query(result, table)["query"])

    def test_anonymous_ownership_group_sees_only_public(self, script, table, key):
        """Regression for #787: ownership is ignored for anonymous users, who only see public items."""
        result = self.run(script, ownership="group")
        assert result.json()["success"] == 1
        entry = main_query(result, table)
        assert "user_group_membership" not in entry["query"] and "is_public = 1" in entry["query"]


class TestSearchDatasetsSortOrder:
    def run(self, **query):
        db = {"sql": [{"match": "SELECT d.id", "rows": [["B"], ["A"], ["C"]]},
                      {"match": "SELECT COUNT(*)", "rows": [[3]]}]}
        return run_cgi("search_datasets.cgi", db=db, fake_modules=USERHISTORY, query=query)

    def test_sort_by_owner_joins_guser(self):
        """Regression for #756/#781: sort_by=owner joins guser on the owner and orders by g.user_name, in both queries."""
        result = self.run(sort_by="owner")
        assert result.json()["pagination"]["total_results"] == 3
        main = main_query(result, "dataset d")["query"]
        assert "SELECT d.id, g.user_name FROM dataset d, guser g" in main
        assert "d.owner_id = g.id" in main and re.search(r"ORDER BY\s+g\.user_name", main)
        (count,) = result.logged("sql", "COUNT(*)")
        assert "FROM dataset d, guser g" in count["query"] and "d.owner_id = g.id" in count["query"]

    @pytest.mark.parametrize("sort_by", ["owner", "title", "date"])
    def test_result_order_is_kept(self, sort_by):
        """Regression for #756: dataset IDs are looked up in the order the sorted query returned them."""
        result = self.run(sort_by=sort_by)
        (lookup,) = result.logged("dataset_collection.get_by_dataset_ids")
        assert lookup["ids"] == ["B", "A", "C"]


class TestIssue1407WorkbenchVariableGenes:
    """
    The workbench's "Identify variable genes" step normalizes and natural-logs the data before flagging
    highly variable genes. Data that are already logged, whether before upload or by gEAR (spatial
    uploads, or an earlier run of this step), must not be normalized and logged again.
    """

    FAKES = Path(__file__).resolve().parent / "fakes"
    QUERY = {"dataset_id": "DS1", "analysis_id": "A1", "session_id": "owner", "norm_counts_per_cell": "1e4",
             "flavor": "seurat", "n_top_genes": "5", "min_mean": "0.0125", "max_mean": "3",
             "min_dispersion": "0.5", "regress_out": "false", "scale_unit_variance": "false", "save_dataset": "1"}

    pytestmark = pytest.mark.slow

    @pytest.fixture(autouse=True)
    def needs_scanpy(self):
        pytest.importorskip("scanpy")

    def run(self, tmp_path, log_transformation, analysis_type="primary"):
        db = {"sessions": {"owner": 1},
              "datasets": [{"id": "DS1", "owner_id": 1, "log_transformation": log_transformation}]}
        result = run_cgi("h5ad_identify_variable_genes.cgi", db=db,
                         query={**self.QUERY, "analysis_type": analysis_type},
                         fake_modules={"gear.analysis": self.FAKES / "cgi_wb_analysis.py"},
                         env={"GEAR_TEST_ANALYSIS_DIR": str(tmp_path)})
        assert result.returncode == 0, result.stderr[-3000:]
        return result.json()

    @staticmethod
    def saved_x(tmp_path):
        import anndata
        return anndata.read_h5ad(tmp_path / "user_unsaved" / "owner" / "A1" / "DS1.h5ad").X

    @pytest.mark.parametrize("log_transformation, log_base, label", [
        ("natural log transformation", "e", "natural log"),
        ("log2 transformation", "2", "log2"),
        ("log10 transformation", "10", "log10"),
    ])
    def test_logged_dataset_is_not_logged_again(self, tmp_path, log_transformation, log_base, label):
        """Regression for #1407: a dataset stored logged keeps its values and reports its stored scale."""
        import numpy as np
        from fakes.cgi_wb_analysis import build_adata
        body = self.run(tmp_path, log_transformation)
        assert body["success"] == 1
        assert np.allclose(self.saved_x(tmp_path), build_adata().X)
        assert body["normalized_and_logged"] == 0
        assert body["expression_scale"] == {"log_base": log_base, "label": label, "source": "stored"}

    def test_analysis_already_logged_by_gear_is_not_logged_again(self, tmp_path):
        """Regression for #1407: data gEAR already logged (scanpy's uns["log1p"] marker) are not logged again."""
        import numpy as np
        import scanpy as sc
        from fakes.cgi_wb_analysis import build_adata
        adata = build_adata()
        sc.pp.normalize_total(adata)
        sc.pp.log1p(adata)
        path = tmp_path / "user_unsaved" / "owner" / "A1" / "DS1.h5ad"
        path.parent.mkdir(parents=True)
        adata.write_h5ad(path)
        body = self.run(tmp_path, None, analysis_type="user_unsaved")
        assert body["success"] == 1
        assert np.allclose(self.saved_x(tmp_path), adata.X)
        assert body["normalized_and_logged"] == 0
        assert body["expression_scale"] == {"log_base": "e", "label": "natural log", "source": "applied"}

    @pytest.mark.parametrize("log_transformation", ["No Transformation", None])
    def test_unlogged_dataset_is_normalized_and_logged(self, tmp_path, log_transformation):
        """Regression for #1407: unlogged data are still normalized and natural-logged, and the response says so."""
        import numpy as np
        import scanpy as sc
        from fakes.cgi_wb_analysis import build_adata
        expected = build_adata()
        sc.pp.normalize_total(expected, target_sum=1e4)
        sc.pp.log1p(expected)
        body = self.run(tmp_path, log_transformation)
        assert body["success"] == 1
        assert np.allclose(self.saved_x(tmp_path), expected.X)
        assert body["normalized_and_logged"] == 1
        assert body["expression_scale"] == {"log_base": "e", "label": "natural log", "source": "applied"}
