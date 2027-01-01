#!/opt/bin/python3

"""
Lab group administration for groups.html: list, create, join, leave and manage groups, and share
the user's own datasets, collections and gene lists with them. The rules are in lib/gear/groups.py.

Input (POST or GET):
    session_id   required
    action       one of:
                 list            [all=1: every group, for site admins]
                 my_items        the user's own items and the groups each is shared with
                 item_groups     item_type, item_id: the groups the item can be shared with and
                                 whether it is (the owner's groups; every group for site admins)
                 create          label, description
                 update          group_id, label, description, pi_user_id
                 delete          group_id
                 new_join_code   group_id
                 join            join_code
                 leave           group_id
                 remove_member   group_id, member_id
                 share           group_id, item_type (dataset|collection|gene_list), item_id
                                 (the owner, into their groups; site admins, anything anywhere)
                 unshare         group_id, item_type, item_id

Output: JSON {"success": 1, ...} or {"success": 0, "error": "message for the user"}
"""

import cgi
import json
import os
import sys

lib_path = os.path.abspath(os.path.join('..', '..', 'lib'))
sys.path.append(lib_path)
import geardb
from gear import groups
from gear.groups import GroupError

# Actions that change something, so the transaction is committed
WRITE_ACTIONS = {"create", "update", "delete", "new_join_code", "join", "leave", "remove_member",
                 "share", "unshare"}


def run_action(cursor, user, action, form):
    """Do one action and return the fields to add to the JSON result."""
    get = form.getfirst

    if action == "list":
        return {"groups": groups.list_groups(cursor, user, all_groups=get("all") == "1"),
                "is_admin": bool(user.is_admin)}

    if action == "my_items":
        return {"items": groups.owned_items(cursor, user)}

    if action == "item_groups":
        return {"groups": groups.item_groups(cursor, user, get("item_type"), get("item_id"))}

    if action == "create":
        return {"group_id": groups.create_group(cursor, user, get("label"), get("description"))}

    if action == "update":
        groups.update_group(cursor, user, get("group_id"), get("label"), get("description"),
                            get("pi_user_id"))
        return {}

    if action == "delete":
        groups.delete_group(cursor, user, get("group_id"))
        return {}

    if action == "new_join_code":
        code = groups.regenerate_join_code(cursor, user, get("group_id"))
        return {"join_code": groups.format_join_code(code)}

    if action == "join":
        group, already_member = groups.join_group(cursor, user, get("join_code"))
        return {"group_id": group["id"], "group_label": group["label"],
                "already_member": already_member}

    if action == "leave":
        groups.leave_group(cursor, user, get("group_id"))
        return {}

    if action == "remove_member":
        groups.remove_member(cursor, user, get("group_id"), get("member_id"))
        return {}

    if action == "share":
        groups.share_item(cursor, user, get("group_id"), get("item_type"), get("item_id"))
        return {}

    if action == "unshare":
        groups.unshare_item(cursor, user, get("group_id"), get("item_type"), get("item_id"))
        return {}

    raise GroupError("Unknown action.")


def main():
    print('Content-Type: application/json\n')

    form = cgi.FieldStorage()
    action = form.getfirst("action")

    user = geardb.get_user_from_session_id(session_id=form.getfirst("session_id"))
    if user is None:
        print(json.dumps({"success": 0, "error": "You must be logged in to manage groups."}))
        return

    cnx = geardb.Connection()
    cursor = cnx.get_cursor()
    try:
        result = run_action(cursor, user, action, form)
        if action in WRITE_ACTIONS:
            cnx.commit()
        result["success"] = 1
    except GroupError as err:
        result = {"success": 0, "error": str(err)}
    except Exception as err:
        # Nothing was committed. Log the details; the user gets a general message.
        print(f"manage_groups.cgi: {action} failed: {err!r}", file=sys.stderr)
        result = {"success": 0, "error": "Something went wrong. Please try again."}
    finally:
        cursor.close()
        cnx.close()

    print(json.dumps(result, default=str))


if __name__ == '__main__':
    main()
