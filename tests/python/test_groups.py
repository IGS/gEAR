"""
Lab groups (lib/gear/groups.py): join codes, who may manage a group, and who may share what.

A scripted cursor stands in for the database: each query gets the rows of the first rule whose
text appears in it. Refused requests must raise GroupError before writing anything.
"""

import types

import pytest
from gear import groups
from gear.groups import GroupError

CREATOR = types.SimpleNamespace(id=1, is_admin=0)
MEMBER = types.SimpleNamespace(id=2, is_admin=0)
OUTSIDER = types.SimpleNamespace(id=3, is_admin=0)
ADMIN = types.SimpleNamespace(id=9, is_admin=1)

# ggroup row: id, label, description, creator_id, join_code, pi_user_id
GROUP_ROW = (5, "Smith lab", None, CREATOR.id, "ABCDEFGHJK", None)

WRITES = ("INSERT", "UPDATE", "DELETE")


class Cursor:
    """Answers each query with the rows of the first (substring, rows) rule that matches it."""

    def __init__(self, rules=(), members=(CREATOR.id, MEMBER.id), owners=None):
        self.rules = list(rules)
        self.members = set(members)
        # item id -> owner id, for the item ownership lookups
        self.owners = owners or {}
        self.queries = []
        self.lastrowid = 42

    def execute(self, qry, params=()):
        assert qry.count("%s") == len(params), qry
        self.queries.append((" ".join(qry.split()), list(params)))

    def fetchall(self):
        qry, params = self.queries[-1]
        for text, rows in self.rules:
            if text in qry:
                return list(rows)
        if qry.startswith("SELECT id, label, description, creator_id") and params == [GROUP_ROW[0]]:
            return [GROUP_ROW]
        if qry.startswith("SELECT 1 FROM user_group_membership"):
            return [(1,)] if params[1] in self.members else []
        if qry.startswith("SELECT i.owner_id") or qry.startswith("SELECT i.user_id") \
                or qry.startswith("SELECT owner_id") or qry.startswith("SELECT user_id"):
            owner = self.owners.get(params[0])
            return [(owner,)] if owner is not None else []
        return []

    def writes(self):
        return [q for q in self.queries if q[0].startswith(WRITES)]


# ---------------------------------------------------------------- join codes

class TestJoinCodes:
    def test_new_codes_use_the_unambiguous_alphabet(self):
        for _ in range(50):
            code = groups.new_join_code()
            assert len(code) == groups.JOIN_CODE_LENGTH
            assert set(code) <= set(groups.JOIN_CODE_ALPHABET)
            assert not set(code) & set("01OI")

    def test_codes_are_normalized_from_how_people_type_them(self):
        assert groups.normalize_join_code(" abcde-fghjk ") == "ABCDEFGHJK"
        assert groups.normalize_join_code(None) == ""

    def test_display_format(self):
        assert groups.format_join_code("ABCDEFGHJK") == "ABCDE-FGHJK"
        assert groups.format_join_code(None) is None


# ---------------------------------------------------------------- managing

class TestManaging:
    def test_create_adds_the_creator_as_a_member(self):
        cursor = Cursor()
        assert groups.create_group(cursor, CREATOR, "  New lab ", "") == 42
        (insert_group, insert_member) = cursor.writes()
        assert insert_group[0].startswith("INSERT INTO ggroup")
        assert insert_group[1][:3] == [CREATOR.id, "New lab", None]
        assert insert_member[1] == [CREATOR.id, 42]

    @pytest.mark.parametrize("label", ["", "   ", None, "x" * 256])
    def test_create_needs_a_sensible_name(self, label):
        cursor = Cursor()
        with pytest.raises(GroupError):
            groups.create_group(cursor, CREATOR, label)
        assert cursor.writes() == []

    def test_logged_out_can_do_nothing(self):
        with pytest.raises(GroupError, match="logged in"):
            groups.create_group(Cursor(), None, "Lab")

    @pytest.mark.parametrize("call", [
        lambda c, u: groups.update_group(c, u, 5, "Renamed"),
        lambda c, u: groups.delete_group(c, u, 5),
        lambda c, u: groups.regenerate_join_code(c, u, 5),
        lambda c, u: groups.remove_member(c, u, 5, MEMBER.id),
    ])
    @pytest.mark.parametrize("user", [MEMBER, OUTSIDER])
    def test_only_the_creator_manages(self, call, user):
        cursor = Cursor()
        with pytest.raises(GroupError, match="creator"):
            call(cursor, user)
        assert cursor.writes() == []

    def test_site_admins_manage_every_group(self):
        cursor = Cursor()
        groups.delete_group(cursor, ADMIN, 5)
        assert cursor.writes() == [("DELETE FROM ggroup WHERE id = %s", [5])]

    def test_missing_group(self):
        cursor = Cursor()
        with pytest.raises(GroupError, match="doesn't exist"):
            groups.delete_group(cursor, CREATOR, 999)
        with pytest.raises(GroupError, match="doesn't exist"):
            groups.delete_group(cursor, CREATOR, "not a number")

    def test_new_join_code_replaces_the_old(self):
        cursor = Cursor()
        code = groups.regenerate_join_code(cursor, CREATOR, 5)
        assert cursor.writes() == [("UPDATE ggroup SET join_code = %s WHERE id = %s", [code, 5])]

    def test_pi_must_be_a_member(self):
        cursor = Cursor()
        with pytest.raises(GroupError, match="PI must be a member"):
            groups.update_group(cursor, CREATOR, 5, "Lab", pi_user_id=OUTSIDER.id)
        assert cursor.writes() == []

        groups.update_group(cursor, CREATOR, 5, "Lab", "About us", pi_user_id=str(MEMBER.id))
        (update,) = cursor.writes()
        assert update[1] == ["Lab", "About us", MEMBER.id, 5]

    def test_pi_can_be_cleared(self):
        cursor = Cursor()
        groups.update_group(cursor, CREATOR, 5, "Lab", pi_user_id="")
        assert cursor.writes()[0][1][2] is None


# ---------------------------------------------------------------- membership

class TestMembership:
    def test_join_with_a_code(self):
        cursor = Cursor(rules=[("SELECT id FROM ggroup WHERE join_code", [(5,)])], members=[CREATOR.id])
        group, already = groups.join_group(cursor, OUTSIDER, "abcde-fghjk")
        assert group["id"] == 5 and not already
        assert ("SELECT id FROM ggroup WHERE join_code = %s", ["ABCDEFGHJK"]) in cursor.queries
        assert cursor.writes() == [("INSERT INTO user_group_membership (user_id, group_id) VALUES (%s, %s)",
                                    [OUTSIDER.id, 5])]

    def test_joining_twice_changes_nothing(self):
        cursor = Cursor(rules=[("SELECT id FROM ggroup WHERE join_code", [(5,)])])
        _, already = groups.join_group(cursor, MEMBER, "ABCDEFGHJK")
        assert already and cursor.writes() == []

    @pytest.mark.parametrize("code", ["", "short", "ABCDEFGHJKLMN", "WRONGCODE2"])
    def test_wrong_codes_all_get_the_same_message(self, code):
        cursor = Cursor()
        with pytest.raises(GroupError, match="isn't valid"):
            groups.join_group(cursor, OUTSIDER, code)
        assert cursor.writes() == []

    def test_leaving_unshares_your_items(self):
        cursor = Cursor()
        groups.leave_group(cursor, MEMBER, 5)
        writes = cursor.writes()
        unshared = {q.split()[3] for q, _ in writes if q.startswith("DELETE m FROM")}
        assert unshared == {"dataset_group_membership", "layout_group_membership", "gene_cart_group_membership"}
        assert all(params == [5, MEMBER.id] for q, params in writes if q.startswith("DELETE m FROM"))
        assert writes[-1] == ("DELETE FROM user_group_membership WHERE group_id = %s AND user_id = %s", [5, MEMBER.id])

    def test_creator_cant_leave(self):
        cursor = Cursor()
        with pytest.raises(GroupError, match="delete it instead"):
            groups.leave_group(cursor, CREATOR, 5)
        assert cursor.writes() == []

    def test_cant_leave_a_group_you_arent_in(self):
        cursor = Cursor()
        with pytest.raises(GroupError, match="aren't a member"):
            groups.leave_group(cursor, OUTSIDER, 5)
        assert cursor.writes() == []

    def test_creator_removes_a_member(self):
        cursor = Cursor()
        groups.remove_member(cursor, CREATOR, 5, str(MEMBER.id))
        assert cursor.writes()[-1][1] == [5, MEMBER.id]

    def test_creator_cant_be_removed(self):
        cursor = Cursor()
        with pytest.raises(GroupError, match="creator can't be removed"):
            groups.remove_member(cursor, ADMIN, 5, CREATOR.id)
        assert cursor.writes() == []

    def test_removing_the_pi_clears_the_pi(self):
        row = GROUP_ROW[:5] + (MEMBER.id,)
        cursor = Cursor(rules=[("SELECT id, label, description, creator_id", [row])])
        groups.remove_member(cursor, CREATOR, 5, MEMBER.id)
        assert cursor.writes()[-1] == ("UPDATE ggroup SET pi_user_id = NULL WHERE id = %s", [5])


# ---------------------------------------------------------------- sharing

class TestSharing:
    @pytest.mark.parametrize("item_type, item_id, table", [
        ("dataset", "DS-1", "dataset_group_membership"),
        ("collection", "11", "layout_group_membership"),
        ("gene_list", 12, "gene_cart_group_membership"),
    ])
    def test_members_share_their_own_items(self, item_type, item_id, table):
        key = item_id if item_type == "dataset" else int(item_id)
        cursor = Cursor(owners={key: MEMBER.id})
        groups.share_item(cursor, MEMBER, 5, item_type, item_id)
        (insert,) = cursor.writes()
        assert insert[0].startswith(f"INSERT IGNORE INTO {table}")
        assert insert[1] == [key, 5]

    def test_only_finished_datasets_can_be_shared(self):
        cursor = Cursor(owners={"DS-1": MEMBER.id})
        groups.share_item(cursor, MEMBER, 5, "dataset", "DS-1")
        (owner_check,) = [q for q, _ in cursor.queries if q.startswith("SELECT i.owner_id")]
        assert "marked_for_removal = 0" in owner_check and "load_status = 'completed'" in owner_check

    def test_cant_share_someone_elses_item(self):
        cursor = Cursor(owners={"DS-1": CREATOR.id})
        with pytest.raises(GroupError, match="your own items"):
            groups.share_item(cursor, MEMBER, 5, "dataset", "DS-1")
        assert cursor.writes() == []

    def test_cant_share_with_a_group_you_arent_in(self):
        cursor = Cursor(owners={"DS-1": OUTSIDER.id})
        with pytest.raises(GroupError, match="groups you're a member of"):
            groups.share_item(cursor, OUTSIDER, 5, "dataset", "DS-1")
        assert cursor.writes() == []

    @pytest.mark.parametrize("item_type, item_id", [("project", 1), ("collection", "abc"), ("dataset", "")])
    def test_bad_items(self, item_type, item_id):
        cursor = Cursor()
        with pytest.raises(GroupError):
            groups.share_item(cursor, MEMBER, 5, item_type, item_id)
        assert cursor.writes() == []

    @pytest.mark.parametrize("user", [MEMBER, CREATOR, ADMIN])
    def test_owner_or_manager_can_unshare(self, user):
        cursor = Cursor(owners={"DS-1": MEMBER.id})
        groups.unshare_item(cursor, user, 5, "dataset", "DS-1")
        assert cursor.writes() == [
            ("DELETE FROM dataset_group_membership WHERE dataset_id = %s AND group_id = %s", ["DS-1", 5])]

    def test_other_members_cant_unshare(self):
        cursor = Cursor(owners={"DS-1": CREATOR.id})
        with pytest.raises(GroupError, match="owner or the group's creator"):
            groups.unshare_item(cursor, MEMBER, 5, "dataset", "DS-1")
        assert cursor.writes() == []

    def test_site_admins_share_anyones_item_with_any_group(self):
        # The admin isn't a member of group 5 and doesn't own the dataset
        cursor = Cursor(owners={"DS-1": MEMBER.id})
        groups.share_item(cursor, ADMIN, 5, "dataset", "DS-1")
        (insert,) = cursor.writes()
        assert insert == ("INSERT IGNORE INTO dataset_group_membership (dataset_id, group_id) VALUES (%s, %s)",
                          ["DS-1", 5])

    def test_site_admins_cant_share_a_missing_or_unfinished_item(self):
        cursor = Cursor(owners={})
        with pytest.raises(GroupError, match="doesn't exist"):
            groups.share_item(cursor, ADMIN, 5, "dataset", "DS-1")
        assert cursor.writes() == []


class TestItemGroups:
    def test_lists_the_owners_groups_with_shared_flags(self):
        cursor = Cursor(rules=[("FROM ggroup g JOIN user_group_membership ugm",
                                [(5, "Smith lab", 5), (6, "Hearing project", None)])],
                        owners={12: MEMBER.id})
        result = groups.item_groups(cursor, MEMBER, "gene_list", "12")
        assert result == [{"id": 5, "label": "Smith lab", "shared": True},
                          {"id": 6, "label": "Hearing project", "shared": False}]
        qry, params = cursor.queries[-1]
        assert "LEFT JOIN gene_cart_group_membership m" in qry
        assert params == [MEMBER.id, 12]

    def test_other_users_may_not_ask(self):
        cursor = Cursor(owners={"DS-1": CREATOR.id})
        with pytest.raises(GroupError, match="your own items"):
            groups.item_groups(cursor, MEMBER, "dataset", "DS-1")
        assert not any("FROM ggroup g" in q for q, _ in cursor.queries)

    def test_site_admins_see_every_group_for_anyones_item(self):
        cursor = Cursor(rules=[("FROM ggroup g", [(5, "Smith lab", None)])], owners={"DS-1": CREATOR.id})
        assert groups.item_groups(cursor, ADMIN, "dataset", "DS-1") == [
            {"id": 5, "label": "Smith lab", "shared": False}]
        qry, params = cursor.queries[-1]
        assert "user_group_membership" not in qry
        assert params == ["DS-1"]


# ---------------------------------------------------------------- listing

class TestListing:
    def rules(self):
        return [
            ("FROM ggroup g", [(5, "Smith lab", "", CREATOR.id, "Creator", "ABCDEFGHJK", MEMBER.id, None)]),
            ("FROM user_group_membership ugm JOIN guser u", [
                (5, CREATOR.id, "Creator", "c@example.org", "IGS"),
                (5, MEMBER.id, "Member", "m@example.org", None),
            ]),
            ("FROM dataset_group_membership m", [(5, "DS-1", "S1", "A dataset", MEMBER.id, "Member")]),
        ]

    def test_members_see_names_but_not_codes_or_emails(self):
        cursor = Cursor(rules=self.rules())
        (group,) = groups.list_groups(cursor, MEMBER)
        assert group["join_code"] is None and not group["can_manage"]
        assert group["is_member"] and not group["is_creator"]
        assert [m["name"] for m in group["members"]] == ["Creator", "Member"]
        assert all(m["email"] is None for m in group["members"])
        assert [m["is_pi"] for m in group["members"]] == [False, True]
        (item,) = group["items"]
        assert item["type"] == "dataset" and item["can_remove"]

    def test_creator_sees_code_and_emails(self):
        cursor = Cursor(rules=self.rules())
        (group,) = groups.list_groups(cursor, CREATOR)
        assert group["join_code"] == "ABCDE-FGHJK"
        assert group["members"][1]["email"] == "m@example.org"

    def test_only_your_groups_unless_an_admin_asks_for_all(self):
        cursor = Cursor()
        groups.list_groups(cursor, MEMBER, all_groups=True)
        assert "WHERE g.creator_id = %s" in cursor.queries[0][0]

        cursor = Cursor()
        groups.list_groups(cursor, ADMIN, all_groups=True)
        assert "WHERE" not in cursor.queries[0][0] and cursor.queries[0][1] == []
