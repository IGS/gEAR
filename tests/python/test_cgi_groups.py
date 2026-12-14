"""
manage_groups.cgi (the Groups page): logging in, dispatching actions, and committing only
requests that were allowed. The rules themselves are tested in test_groups.py.
"""

from helpers.cgi_harness import run_cgi

SESSIONS = {"creator": 1, "member": 2, "outsider": 3}
GROUP = {"match": "SELECT id, label, description, creator_id", "rows": [[5, "Smith lab", None, 1, "ABCDEFGHJK", None]]}


def run(query, sql=()):
    db = {"sessions": SESSIONS, "users": {"2": {"user_name": "Member"}}, "sql": list(sql), "lastrowid": 42}
    return run_cgi("manage_groups.cgi", db=db, query=query)


def commits(result):
    return result.logged("commit")


def test_must_be_logged_in():
    result = run({"action": "list"})
    assert result.json() == {"success": 0, "error": "You must be logged in to manage groups."}
    assert result.writes() == []


def test_unknown_action():
    result = run({"session_id": "member", "action": "explode"})
    assert result.json() == {"success": 0, "error": "Unknown action."}


def test_create_commits():
    result = run({"session_id": "member", "action": "create", "label": "New lab"})
    assert result.json() == {"group_id": 42, "success": 1}
    assert [w["query"].split()[2] for w in result.writes()] == ["ggroup", "user_group_membership"]
    assert commits(result)


def test_refused_request_writes_and_commits_nothing():
    result = run({"session_id": "member", "action": "delete", "group_id": "5"}, sql=[GROUP])
    assert result.json() == {"success": 0, "error": "Only the group's creator can do that."}
    assert result.writes() == []
    assert not commits(result)


def test_join_reports_the_group():
    result = run({"session_id": "outsider", "action": "join", "join_code": "abcde-fghjk"},
                 sql=[{"match": "SELECT id FROM ggroup WHERE join_code", "rows": [[5]]}, GROUP])
    assert result.json() == {"group_id": 5, "group_label": "Smith lab", "already_member": False, "success": 1}
    assert commits(result)


def test_new_join_code_is_formatted():
    result = run({"session_id": "creator", "action": "new_join_code", "group_id": "5"}, sql=[GROUP])
    body = result.json()
    assert body["success"] == 1
    assert len(body["join_code"]) == 11 and body["join_code"][5] == "-"


def test_list_is_read_only():
    result = run({"session_id": "member", "action": "list"})
    assert result.json() == {"groups": [], "is_admin": False, "success": 1}
    assert not commits(result)


def test_database_errors_get_a_general_message():
    result = run_cgi("manage_groups.cgi",
                     db={"sessions": SESSIONS, "fail_sql": ["INSERT INTO ggroup"]},
                     query={"session_id": "member", "action": "create", "label": "Lab"})
    assert result.json() == {"success": 0, "error": "Something went wrong. Please try again."}
    assert not commits(result)
