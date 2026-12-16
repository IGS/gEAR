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

# Items shared with one of the user's groups (gear.search.access)
GROUP_SUBQUERY = re.compile(
    r"\.id IN \(SELECT \w+\.\w+ FROM \w+_group_membership \w+ JOIN user_group_membership \w+ "
    r"ON \w+\.group_id = \w+\.group_id WHERE \w+\.user_id = %s\)")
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
             "min_dispersion": "0.5", "save_dataset": "1"}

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


    @pytest.mark.parametrize("log_transformation, base", [("log2 transformation", 2), ("log10 transformation", 10)])
    def test_stored_log_base_is_used_to_measure_dispersion(self, tmp_path, log_transformation, base):
        """
        Regression for #1407: the "seurat" flavor un-logs data to measure dispersion. Data stored as log2 or
        log10 get the same dispersions as the same values in natural log, and no gEAR log marker is saved.
        """
        import anndata
        import numpy as np
        import scanpy as sc
        from fakes.cgi_wb_analysis import build_adata
        natural = build_adata()
        sc.pp.normalize_total(natural, target_sum=1e4)
        sc.pp.log1p(natural)
        del natural.uns["log1p"]

        dispersions = {}
        for name, log_name, divisor in [("ln", "natural log transformation", 1),
                                        ("stored", log_transformation, np.log(base))]:
            adata = natural.copy()
            adata.X = adata.X / divisor
            path = tmp_path / name / "user_unsaved" / "owner" / "A1" / "DS1.h5ad"
            path.parent.mkdir(parents=True)
            adata.write_h5ad(path)
            assert self.run(tmp_path / name, log_name, analysis_type="user_unsaved")["success"] == 1
            saved = anndata.read_h5ad(path)
            assert "log1p" not in saved.uns
            dispersions[name] = saved.var["dispersions_norm"].to_numpy()

        assert np.allclose(dispersions["stored"], dispersions["ln"], equal_nan=True)

    def test_suggested_genes_skip_rarely_detected_genes(self, tmp_path):
        """
        Regression for #1407: the suggested highly variable genes leave out genes detected in under 1% of
        cells. Genes like hemoglobin, high in a handful of cells, otherwise top the list but show nothing
        when they color the PCA or UMAP.
        """
        import anndata
        import numpy as np
        import pandas as pd
        rng = np.random.default_rng(0)
        n_cells = 200
        common = rng.poisson(3, size=(n_cells, 40)).astype(np.float32)
        common[:100, :5] += rng.poisson(20, size=(100, 5))
        low = rng.poisson(0.2, size=(n_cells, 20)).astype(np.float32)
        # Each detected in a single cell (0.5%), at a level that puts them among the most variable genes
        rare = np.zeros((n_cells, 3), dtype=np.float32)
        for gene in range(3):
            rare[gene, gene] = 90
        rare_symbols = ["Hba-a1", "Hba-a2", "Hbb-bs"]
        symbols = [f"G{i}" for i in range(60)] + rare_symbols
        adata = anndata.AnnData(X=np.hstack([common, low, rare]),
                                var=pd.DataFrame({"gene_symbol": symbols},
                                                 index=[f"ENSG{i:04d}" for i in range(len(symbols))]))
        path = tmp_path / "user_unsaved" / "owner" / "A1" / "DS1.h5ad"
        path.parent.mkdir(parents=True)
        adata.write_h5ad(path)

        body = self.run(tmp_path, None, analysis_type="user_unsaved")
        assert body["success"] == 1
        suggested = body["top_genes"].split(", ")
        assert suggested and not set(suggested) & set(rare_symbols)


class TestIssue1407WorkbenchPlotScale:
    """
    Workbench plots of expression (PCA and tSNE/UMAP gene colors, marker-gene dot plot and stacked violin,
    compare-genes violins) name the scale of the values they show, and their responses return it.
    """

    FAKES = Path(__file__).resolve().parent / "fakes"
    PLOTS = {
        "h5ad_generate_pca.cgi": {"compute_pca": "true", "genes_to_color": "G0"},
        "h5ad_generate_tsne.cgi": {"n_pcs": "5", "n_neighbors": "5", "random_state": "0", "genes_to_color": "G0",
                                   "compute_neighbors": "0", "compute_tsne": "0",
                                   "compute_umap": "0", "plot_tsne": "1", "plot_umap": "0"},
        "h5ad_generate_marker_gene_visualization.cgi": {"marker_genes": '["G0", "G1"]'},
        "h5ad_compare_genes.cgi": {"query_cluster": "g1", "reference_cluster": "g2", "n_genes": "3",
                                   "method": "t-test", "corr_method": "benjamini-hochberg"},
    }
    LN_APPLIED = {"log_base": "e", "label": "natural log", "source": "applied"}

    pytestmark = pytest.mark.slow

    @pytest.fixture(autouse=True)
    def needs_scanpy(self):
        pytest.importorskip("scanpy")

    def write_analysis(self, tmp_path, logged=True, scaled=False, keep_raw=True):
        """
        Store a user's unsaved analysis as the "Identify variable genes" step leaves it. scaled=True makes one
        from before July 2024, when that step scaled the logged values. G5 is not expressed in half the cells.
        """
        import numpy as np
        import scanpy as sc
        from fakes.cgi_wb_analysis import build_adata
        adata = build_adata()
        adata.X[30:, 5] = 0
        if logged:
            sc.pp.normalize_total(adata, target_sum=1e4)
            sc.pp.log1p(adata)
            adata.raw = adata
        if scaled:
            sc.pp.scale(adata, max_value=10)
        if not keep_raw:
            del adata.raw
        adata.obsm["X_tsne"] = np.random.default_rng(0).normal(size=(adata.n_obs, 2))
        path = tmp_path / "user_unsaved" / "owner" / "A1" / "DS1.h5ad"
        path.parent.mkdir(parents=True, exist_ok=True)
        adata.write_h5ad(path)

    def run(self, tmp_path, script, log_transformation=None, **query):
        db = {"sessions": {"owner": 1},
              "datasets": [{"id": "DS1", "owner_id": 1, "log_transformation": log_transformation}]}
        query = {"dataset_id": "DS1", "analysis_id": "A1", "analysis_type": "user_unsaved", "session_id": "owner",
                 **self.PLOTS[script], **query}
        result = run_cgi(script, db=db, query=query,
                         fake_modules={"gear.analysis": self.FAKES / "cgi_wb_analysis.py"},
                         env={"GEAR_TEST_ANALYSIS_DIR": str(tmp_path)})
        assert result.returncode == 0, result.stderr[-3000:]
        body = result.json()
        assert body["success"] == 1, result.stderr[-3000:]
        return body

    @pytest.mark.parametrize("script", list(PLOTS))
    def test_data_logged_by_the_workbench(self, tmp_path, script):
        """Regression for #1407: after the workbench logged the data, each plot reports the natural log."""
        self.write_analysis(tmp_path)
        assert self.run(tmp_path, script)["expression_scale"] == self.LN_APPLIED

    @pytest.mark.parametrize("script", list(PLOTS))
    def test_unlogged_data_have_no_scale(self, tmp_path, script):
        """Regression for #1407: raw values, before the variable genes step, get no scale rather than a guess."""
        self.write_analysis(tmp_path, logged=False)
        assert self.run(tmp_path, script)["expression_scale"] is None

    def test_stored_log_is_reported(self, tmp_path):
        """Regression for #1407: data stored logged report their stored scale."""
        self.write_analysis(tmp_path, logged=False)
        body = self.run(tmp_path, "h5ad_generate_marker_gene_visualization.cgi", "log2 transformation")
        assert body["expression_scale"] == {"log_base": "2", "label": "log2", "source": "stored"}

    @pytest.mark.parametrize("script", ["h5ad_generate_marker_gene_visualization.cgi", "h5ad_compare_genes.cgi"])
    def test_adjusted_data_are_labeled_adjusted(self, tmp_path, script):
        """
        Regression for #1407: plots of an older analysis's scaled values (logged values below zero) say they
        were adjusted instead of naming a log.
        """
        self.write_analysis(tmp_path, scaled=True)
        assert self.run(tmp_path, script)["expression_scale"] == \
            {"log_base": None, "label": "adjusted", "source": "adjusted"}

    def test_pca_colors_show_logged_values(self, tmp_path):
        """Regression for #1407: PCA gene colors come from adata.raw, the logged values from before scaling."""
        self.write_analysis(tmp_path, scaled=True)
        assert self.run(tmp_path, "h5ad_generate_pca.cgi")["expression_scale"] == self.LN_APPLIED

    def test_tsne_shows_logged_values(self, tmp_path):
        """Regression for #1407: tSNE/UMAP gene colors come from adata.raw, the logged values from before scaling."""
        self.write_analysis(tmp_path, scaled=True)
        assert self.run(tmp_path, "h5ad_generate_tsne.cgi")["expression_scale"] == self.LN_APPLIED

    @staticmethod
    def gray_pixels(tmp_path, name):
        """Count the pixels of a saved plot drawn in the zero-expression gray (192/256 in each channel)."""
        import matplotlib.image as mpimg
        import numpy as np
        rgb = mpimg.imread(tmp_path / "user_unsaved" / "owner" / "A1" / "figures" / f"{name}.png")[..., :3]
        return int(np.all(np.abs(rgb - 0.75) < 0.01, axis=-1).sum())

    @pytest.mark.parametrize("script, name", [("h5ad_generate_pca.cgi", "pca"), ("h5ad_generate_tsne.cgi", "tsne")])
    def test_cells_without_expression_are_gray(self, tmp_path, script, name):
        """Regression for #1407: cells that don't express a colored gene are gray, as in the tSNE curations."""
        self.write_analysis(tmp_path)
        self.run(tmp_path, script, genes_to_color="G5")
        assert self.gray_pixels(tmp_path, name) > 1000

    def test_scaled_values_have_no_gray(self, tmp_path):
        """
        Regression for #1407: scaled values have no "no expression" level, so none of their cells are gray.
        Plots show scaled values only for an analysis without adata.raw.
        """
        self.write_analysis(tmp_path, scaled=True, keep_raw=False)
        self.run(tmp_path, "h5ad_generate_tsne.cgi", genes_to_color="G5")
        assert self.gray_pixels(tmp_path, "tsne") < 100


class TestIssue1407WorkbenchImageFilenames:
    """Workbench images download under a name that says which plot and analysis they are."""

    FAKES = Path(__file__).resolve().parent / "fakes"
    DB = {"sessions": {"owner": 1}, "datasets": [{"id": "DS1", "owner_id": 1}]}

    pytestmark = pytest.mark.slow

    def run(self, tmp_path, **query):
        figures = tmp_path / "user_unsaved" / "figures"
        figures.mkdir(parents=True, exist_ok=True)
        for name in ("pca", "tsne", "tsne_colorblind"):
            (figures / f"{name}.png").write_bytes(b"png")
        query = {"dataset_id": "DS1", "analysis_id": "A1", "analysis_type": "user_unsaved",
                 "session_id": "owner", **query}
        return run_cgi("get_analysis_image.cgi", db=self.DB, query=query,
                       fake_modules={"gear.analysis": self.FAKES / "workbench_analysis.py"},
                       env={"GEAR_TEST_ANALYSIS_DIR": str(tmp_path)})

    def test_image_is_named_for_its_plot_and_analysis(self, tmp_path):
        """Regression for #1407: a saved workbench image is named for its plot and analysis, not the script."""
        result = self.run(tmp_path, analysis_name="pca")
        assert result.headers.get("content-disposition") == 'inline; filename="pca_A1.png"'

    def test_colorblind_copy_says_so(self, tmp_path):
        """Regression for #1407: the colorblind copy of an image keeps "colorblind" in its name."""
        result = self.run(tmp_path, analysis_name="tsne", colorblind_mode="true")
        assert result.headers.get("content-disposition") == 'inline; filename="tsne_colorblind_A1.png"'


class TestIssue1431WorkbenchNamedReductions:
    """
    Analyses of RDS uploads still hold Seurat's reductions in obsm ("umap", "tsne", "pca"). Workbench
    images must show the embedding the workbench computed ("X_umap" etc.), not the uploaded one.
    """

    FAKES = Path(__file__).resolve().parent / "fakes"
    DB = {"sessions": {"owner": 1}, "datasets": [{"id": "DS1", "owner_id": 1}]}
    TSNE_STEP = {"n_pcs": "5", "n_neighbors": "5", "random_state": "0", "compute_neighbors": "0",
                 "compute_tsne": "0", "compute_umap": "0", "plot_tsne": "1", "plot_umap": "1"}
    CLUSTER_STEP = {"resolution": "1.0", "compute_clusters": "false", "cluster_info": "[]",
                    "plot_tsne": "1", "plot_umap": "1"}

    pytestmark = pytest.mark.slow

    @pytest.fixture(autouse=True)
    def needs_scanpy(self):
        pytest.importorskip("scanpy")

    def draw(self, root, script, query, seurat_reductions):
        """Run a workbench step on a stored analysis, and return the directory of the images it saved."""
        import numpy as np
        from fakes.cgi_wb_analysis import build_adata

        adata = build_adata()
        rng = np.random.default_rng(0)
        for name in ("X_tsne", "X_umap"):
            adata.obsm[name] = rng.normal(size=(adata.n_obs, 2))
        if seurat_reductions:
            # A straight line, which looks nothing like the computed embeddings
            line = np.repeat(np.arange(adata.n_obs, dtype=float)[:, None], 2, axis=1)
            for name in ("tsne", "umap", "pca"):
                adata.obsm[name] = line
        path = root / "user_unsaved" / "owner" / "A1" / "DS1.h5ad"
        path.parent.mkdir(parents=True)
        adata.write_h5ad(path)

        result = run_cgi(script, db=self.DB,
                         query={"dataset_id": "DS1", "analysis_id": "A1", "analysis_type": "user_unsaved",
                                "session_id": "owner", **query},
                         fake_modules={"gear.analysis": self.FAKES / "cgi_wb_analysis.py"},
                         env={"GEAR_TEST_ANALYSIS_DIR": str(root)})
        assert result.returncode == 0, result.stderr[-3000:]
        assert result.json()["success"] == 1, result.stderr[-3000:]
        return path.parent / "figures"

    @pytest.mark.parametrize("script, query, images", [
        ("h5ad_generate_tsne.cgi", TSNE_STEP, ["tsne", "umap"]),
        ("h5ad_generate_tsne.cgi", {**TSNE_STEP, "genes_to_color": "G0"}, ["tsne", "umap"]),
        ("h5ad_generate_clusters.cgi", CLUSTER_STEP, ["tsne_clustering", "umap_clustering"]),
        ("h5ad_generate_pca.cgi", {"compute_pca": "true"}, ["pca"]),
        ("h5ad_generate_pca.cgi", {"compute_pca": "true", "genes_to_color": "G0"}, ["pca"]),
    ], ids=["tsne-umap", "tsne-umap-genes", "clusters", "pca", "pca-genes"])
    def test_images_show_the_computed_embedding(self, tmp_path, script, query, images):
        """Regression for #1431: workbench images drew Seurat's reductions in place of the computed embeddings."""
        import matplotlib.image as mpimg
        import numpy as np

        expected = self.draw(tmp_path / "computed_only", script, query, seurat_reductions=False)
        actual = self.draw(tmp_path / "with_seurat", script, query, seurat_reductions=True)
        different = [name for name in images
                     if not np.array_equal(mpimg.imread(expected / f"{name}.png"), mpimg.imread(actual / f"{name}.png"))]
        assert different == [], "images changed because the analysis also holds Seurat's reductions"


# ---------------------------------------------------------------- apply_obs_dtype_choices.cgi (spatial)

@pytest.mark.spatial
class TestSpatialDtypeChoicesKeepTableFormat:
    """
    The uploader's column-type review rewrote a spatial upload's table with anndata's write_zarr,
    which drops the SpatialData attributes on the table group (its format "version", region, etc.).
    spatialdata.read_zarr then fails, which broke spatial image extraction for those datasets.
    """

    @staticmethod
    def stage_zarr(share):
        sd = pytest.importorskip("spatialdata")
        anndata = pytest.importorskip("anndata")
        import numpy as np
        import pandas as pd
        from spatialdata.models import ShapesModel, TableModel

        obs = pd.DataFrame({"replicate": [1, 2, 1, 2], "region": pd.Categorical(["cells"] * 4),
                            "cell_id": np.arange(4)}, index=[f"c{i}" for i in range(4)])
        table = TableModel.parse(anndata.AnnData(X=np.ones((4, 3), dtype=np.float32), obs=obs),
                                 region="cells", region_key="region", instance_key="cell_id")
        cells = ShapesModel.parse(np.array([[0.0, 0.0], [1.0, 1.0], [2.0, 2.0], [3.0, 3.0]]),
                                  geometry=0, radius=np.ones(4))
        sd.SpatialData(shapes={"cells": cells}, tables={"table": table}).write(share / f"{share.name}.zarr")

    def test_table_still_reads_as_spatialdata(self, upload_session):
        """Regression: applying column-type choices keeps the spatial table readable by spatialdata.read_zarr."""
        sd = pytest.importorskip("spatialdata")
        import pandas as pd

        session_id, path = upload_session
        share = path / "pytestshare"
        share.mkdir()
        (share / "metadata.json").write_text(json.dumps({
            "dataset_format": "spatial",
            "questionable_obs_columns": {"replicate": {"current": "continuous", "suggested": "categorical"}},
        }))
        self.stage_zarr(share)

        result = run_cgi("apply_obs_dtype_choices.cgi", db={"sessions": {session_id: 1}},
                         form={"session_id": session_id, "share_uid": "pytestshare",
                               "choices": json.dumps({"replicate": "categorical"})})
        assert result.json() == {"success": 1, "message": "Column types updated."}

        sdata = sd.read_zarr(share / "pytestshare.zarr")
        table = sdata.tables["table"]
        assert isinstance(table.obs["replicate"].dtype, pd.CategoricalDtype)
        assert table.uns["spatialdata_attrs"]["region"] == "cells"
        assert table.uns["spatialdata_attrs"]["instance_key"] == "cell_id"
