"""
Lab groups: create and manage groups, join one with its join code, and share items with a group.

Rules:

- Any user can create a group. Its creator manages it (renames it, sets its PI, makes a new join
  code, removes members, deletes it). Site admins (guser.is_admin) can manage every group.
- Users can't search for other users to add them. A manager sends the group's join code to the
  people they want, and anyone who enters it joins at once. A new code stops the old one working.
- Every member can see who else is in the group (names; managers also see email addresses).
- Nothing is shared with a group automatically. A member chooses which of their own datasets,
  collections (layouts) and gene lists (gene carts) a group can see. Site admins can share anyone's
  item with any group, since users often ask the gEAR team to do it for them. The item's owner or a group
  manager can take an item back out. Leaving a group, or being removed, unshares that member's items.
- The creator can't leave their own group; they delete it instead.

Every function takes a database cursor and leaves committing to the caller. A refused request
raises GroupError, whose message is meant for the user, before anything is written.

gear.search.access and the collection selectors read these tables to decide what group members see.
"""

import re
import secrets

# No 0/O or 1/I, so a code read aloud or copied by hand is unambiguous
JOIN_CODE_ALPHABET = "ABCDEFGHJKLMNPQRSTUVWXYZ23456789"
JOIN_CODE_LENGTH = 10

MAX_LABEL_LENGTH = 255
MAX_DESCRIPTION_LENGTH = 5000

# For each kind of shareable item: its membership table and column, its own table, owner column,
#  title column and whether its id is a number. live_clause ({a} is the table's alias) picks the items
#  that can be shared and are listed: only finished, not-deleted datasets.
ITEM_TYPES = {
    "dataset": {
        "membership_table": "dataset_group_membership",
        "membership_column": "dataset_id",
        "table": "dataset",
        "owner_column": "owner_id",
        "title_column": "title",
        "numeric_id": False,
        "live_clause": "{a}.marked_for_removal = 0 AND {a}.load_status = 'completed'",
    },
    "collection": {
        "membership_table": "layout_group_membership",
        "membership_column": "layout_id",
        "table": "layout",
        "owner_column": "user_id",
        "title_column": "label",
        "numeric_id": True,
        "live_clause": "1 = 1",
    },
    "gene_list": {
        "membership_table": "gene_cart_group_membership",
        "membership_column": "gene_cart_id",
        "table": "gene_cart",
        "owner_column": "user_id",
        "title_column": "label",
        "numeric_id": True,
        "live_clause": "1 = 1",
    },
}


class GroupError(Exception):
    """A request the user isn't allowed to make, or one that can't be done. The message is for the user."""


# ---------------------------------------------------------------- join codes

def new_join_code():
    """A random join code (uppercase, no separator)."""
    return "".join(secrets.choice(JOIN_CODE_ALPHABET) for _ in range(JOIN_CODE_LENGTH))


def normalize_join_code(text):
    """The code as stored: uppercase, with spaces, dashes and anything else not in a code removed."""
    return re.sub(r"[^A-Z0-9]", "", (text or "").upper())


def format_join_code(code):
    """The code as shown to users: two halves joined by a dash (ABCDE-FGHJK)."""
    if not code:
        return None
    half = len(code) // 2
    return f"{code[:half]}-{code[half:]}"


def _unused_join_code(cursor):
    """A new join code no other group has."""
    while True:
        code = new_join_code()
        cursor.execute("SELECT 1 FROM ggroup WHERE join_code = %s", (code,))
        if not cursor.fetchall():
            return code


# ---------------------------------------------------------------- lookups and permissions

def _first(cursor):
    rows = cursor.fetchall()
    return rows[0] if rows else None


def get_group(cursor, group_id):
    """The group as a dict (id, label, description, creator_id, join_code, pi_user_id), or None."""
    try:
        group_id = int(group_id)
    except (TypeError, ValueError):
        return None

    cursor.execute(
        "SELECT id, label, description, creator_id, join_code, pi_user_id FROM ggroup WHERE id = %s",
        (group_id,),
    )
    row = _first(cursor)
    if row is None:
        return None
    keys = ("id", "label", "description", "creator_id", "join_code", "pi_user_id")
    return dict(zip(keys, row))


def is_member(cursor, group_id, user_id):
    cursor.execute(
        "SELECT 1 FROM user_group_membership WHERE group_id = %s AND user_id = %s",
        (group_id, user_id),
    )
    return bool(cursor.fetchall())


def _is_admin(user):
    return bool(getattr(user, "is_admin", 0))


def can_manage(user, group):
    """Whether the user may manage the group: its creator, or a site admin."""
    return bool(user) and (group["creator_id"] == user.id or _is_admin(user))


def _require_user(user):
    if not user:
        raise GroupError("You must be logged in to manage groups.")


def _require_group(cursor, group_id):
    group = get_group(cursor, group_id)
    if group is None:
        raise GroupError("That group doesn't exist.")
    return group


def _require_manager(cursor, user, group_id):
    _require_user(user)
    group = _require_group(cursor, group_id)
    if not can_manage(user, group):
        raise GroupError("Only the group's creator can do that.")
    return group


def _clean_label(label):
    label = (label or "").strip()
    if not label:
        raise GroupError("A group needs a name.")
    if len(label) > MAX_LABEL_LENGTH:
        raise GroupError(f"Group names can be at most {MAX_LABEL_LENGTH} characters.")
    return label


def _clean_description(description):
    description = (description or "").strip()
    if len(description) > MAX_DESCRIPTION_LENGTH:
        raise GroupError(f"Descriptions can be at most {MAX_DESCRIPTION_LENGTH} characters.")
    return description or None


def _item_type(item_type):
    info = ITEM_TYPES.get(item_type)
    if info is None:
        raise GroupError("Unknown kind of item.")
    return info


def _item_id(info, item_id):
    if info["numeric_id"]:
        try:
            return int(item_id)
        except (TypeError, ValueError):
            raise GroupError("That item doesn't exist.") from None
    if not item_id:
        raise GroupError("That item doesn't exist.")
    return str(item_id)


def _item_owner(cursor, info, item_id):
    """The owner's user id of a live item, or None if there is no such item."""
    cursor.execute(
        f"SELECT i.{info['owner_column']} FROM {info['table']} i WHERE i.id = %s AND {info['live_clause'].format(a='i')}",
        (item_id,),
    )
    row = _first(cursor)
    return row[0] if row else None


# ---------------------------------------------------------------- managing groups

def create_group(cursor, user, label, description=None):
    """Create a group managed by the user, who is its first member. Returns the new group's id."""
    _require_user(user)
    label = _clean_label(label)
    description = _clean_description(description)

    cursor.execute(
        "INSERT INTO ggroup (creator_id, label, description, join_code) VALUES (%s, %s, %s, %s)",
        (user.id, label, description, _unused_join_code(cursor)),
    )
    group_id = cursor.lastrowid
    cursor.execute(
        "INSERT INTO user_group_membership (user_id, group_id) VALUES (%s, %s)",
        (user.id, group_id),
    )
    return group_id


def update_group(cursor, user, group_id, label, description=None, pi_user_id=None):
    """Change a group's name, description and PI. The PI, if given, must be a member."""
    group = _require_manager(cursor, user, group_id)
    label = _clean_label(label)
    description = _clean_description(description)

    if pi_user_id in (None, "", "0", 0):
        pi_user_id = None
    else:
        try:
            pi_user_id = int(pi_user_id)
        except (TypeError, ValueError):
            raise GroupError("The PI must be a member of the group.") from None
        if not is_member(cursor, group["id"], pi_user_id):
            raise GroupError("The PI must be a member of the group.")

    cursor.execute(
        "UPDATE ggroup SET label = %s, description = %s, pi_user_id = %s WHERE id = %s",
        (label, description, pi_user_id, group["id"]),
    )


def delete_group(cursor, user, group_id):
    """Delete a group. Its memberships and shares go with it (ON DELETE CASCADE)."""
    group = _require_manager(cursor, user, group_id)
    cursor.execute("DELETE FROM ggroup WHERE id = %s", (group["id"],))


def regenerate_join_code(cursor, user, group_id):
    """Give the group a new join code, so the old one stops working. Returns the new code."""
    group = _require_manager(cursor, user, group_id)
    code = _unused_join_code(cursor)
    cursor.execute("UPDATE ggroup SET join_code = %s WHERE id = %s", (code, group["id"]))
    return code


def join_group(cursor, user, code):
    """
    Join the group whose join code this is. Returns (group, already_member).
    The same message is given for a wrong code whatever the reason, so codes can't be probed.
    """
    _require_user(user)
    code = normalize_join_code(code)
    if len(code) != JOIN_CODE_LENGTH:
        raise GroupError("That join code isn't valid. Check it with the person who sent it.")

    cursor.execute("SELECT id FROM ggroup WHERE join_code = %s", (code,))
    row = _first(cursor)
    if row is None:
        raise GroupError("That join code isn't valid. Check it with the person who sent it.")
    group = get_group(cursor, row[0])

    if is_member(cursor, group["id"], user.id):
        return group, True

    cursor.execute(
        "INSERT INTO user_group_membership (user_id, group_id) VALUES (%s, %s)",
        (user.id, group["id"]),
    )
    return group, False


def _remove_membership(cursor, group, member_id):
    """Remove a member, unshare their items from the group, and clear them as PI."""
    for info in ITEM_TYPES.values():
        cursor.execute(
            f"""DELETE m FROM {info['membership_table']} m
                  JOIN {info['table']} i ON i.id = m.{info['membership_column']}
                 WHERE m.group_id = %s AND i.{info['owner_column']} = %s""",
            (group["id"], member_id),
        )
    cursor.execute(
        "DELETE FROM user_group_membership WHERE group_id = %s AND user_id = %s",
        (group["id"], member_id),
    )
    if group.get("pi_user_id") == member_id:
        cursor.execute("UPDATE ggroup SET pi_user_id = NULL WHERE id = %s", (group["id"],))


def leave_group(cursor, user, group_id):
    """Leave a group. The creator can't: they delete the group instead."""
    _require_user(user)
    group = _require_group(cursor, group_id)
    if group["creator_id"] == user.id:
        raise GroupError("You created this group, so you can't leave it. You can delete it instead.")
    if not is_member(cursor, group["id"], user.id):
        raise GroupError("You aren't a member of this group.")
    _remove_membership(cursor, group, user.id)


def remove_member(cursor, user, group_id, member_id):
    """A manager removes a member (not the creator)."""
    group = _require_manager(cursor, user, group_id)
    try:
        member_id = int(member_id)
    except (TypeError, ValueError):
        raise GroupError("That person isn't a member of this group.") from None
    if member_id == group["creator_id"]:
        raise GroupError("The group's creator can't be removed.")
    if not is_member(cursor, group["id"], member_id):
        raise GroupError("That person isn't a member of this group.")
    _remove_membership(cursor, group, member_id)


# ---------------------------------------------------------------- sharing items

def share_item(cursor, user, group_id, item_type, item_id):
    """
    Share one of the user's own items with a group they belong to. A site admin can share any
    item with any group.
    """
    _require_user(user)
    info = _item_type(item_type)
    item_id = _item_id(info, item_id)
    group = _require_group(cursor, group_id)
    owner_id = _item_owner(cursor, info, item_id)

    if _is_admin(user):
        if owner_id is None:
            raise GroupError("That item doesn't exist.")
    else:
        if not is_member(cursor, group["id"], user.id):
            raise GroupError("You can only share with groups you're a member of.")
        if owner_id != user.id:
            raise GroupError("You can only share your own items with a group.")

    cursor.execute(
        f"""INSERT IGNORE INTO {info['membership_table']} ({info['membership_column']}, group_id)
            VALUES (%s, %s)""",
        (item_id, group["id"]),
    )


def item_groups(cursor, user, item_type, item_id):
    """
    The groups an item can be shared with, and whether it is, as [{"id", "label", "shared"}].
    For the item's owner: the groups they belong to. For a site admin: every group, whoever owns
    the item. Nobody else may ask.
    """
    _require_user(user)
    info = _item_type(item_type)
    item_id = _item_id(info, item_id)
    owner_id = _item_owner(cursor, info, item_id)

    if _is_admin(user):
        if owner_id is None:
            raise GroupError("That item doesn't exist.")
        groups_clause, params = "", (item_id,)
    else:
        if owner_id != user.id:
            raise GroupError("You can only share your own items with a group.")
        groups_clause = "JOIN user_group_membership ugm ON ugm.group_id = g.id AND ugm.user_id = %s"
        params = (user.id, item_id)

    cursor.execute(
        f"""SELECT g.id, g.label, m.group_id
              FROM ggroup g
                   {groups_clause}
                   LEFT JOIN {info['membership_table']} m
                          ON m.group_id = g.id AND m.{info['membership_column']} = %s
             ORDER BY g.label""",
        params,
    )
    return [{"id": group_id, "label": label, "shared": shared_id is not None}
            for group_id, label, shared_id in cursor.fetchall()]


def unshare_item(cursor, user, group_id, item_type, item_id):
    """Take an item out of a group: its owner or a group manager may."""
    _require_user(user)
    info = _item_type(item_type)
    item_id = _item_id(info, item_id)
    group = _require_group(cursor, group_id)

    cursor.execute(
        f"SELECT {info['owner_column']} FROM {info['table']} WHERE id = %s",
        (item_id,),
    )
    row = _first(cursor)
    owner_id = row[0] if row else None
    if owner_id != user.id and not can_manage(user, group):
        raise GroupError("Only the item's owner or the group's creator can remove it from the group.")

    cursor.execute(
        f"DELETE FROM {info['membership_table']} WHERE {info['membership_column']} = %s AND group_id = %s",
        (item_id, group["id"]),
    )


# ---------------------------------------------------------------- listing

def _placeholders(values):
    return ", ".join(["%s"] * len(values))


def list_groups(cursor, user, all_groups=False):
    """
    The groups the user created or belongs to (every group, for a site admin who asks for
    all_groups), each with its members and shared items, as dicts ready for JSON.
    Join codes and email addresses are only included for groups the user manages.
    """
    _require_user(user)
    is_admin = _is_admin(user)

    qry = """
        SELECT g.id, g.label, g.description, g.creator_id, c.user_name, g.join_code, g.pi_user_id,
               g.date_created
          FROM ggroup g
               LEFT JOIN guser c ON c.id = g.creator_id
    """
    params = []
    if not (all_groups and is_admin):
        qry += """
         WHERE g.creator_id = %s
            OR g.id IN (SELECT group_id FROM user_group_membership WHERE user_id = %s)
        """
        params = [user.id, user.id]
    qry += " ORDER BY g.label"
    cursor.execute(qry, params)

    groups = []
    for (group_id, label, description, creator_id, creator_name, join_code, pi_user_id,
         date_created) in cursor.fetchall():
        group = {"id": group_id, "creator_id": creator_id}
        manages = can_manage(user, group)
        groups.append({
            "id": group_id,
            "label": label,
            "description": description or "",
            "creator_id": creator_id,
            "creator_name": creator_name,
            "pi_user_id": pi_user_id,
            "date_created": date_created.strftime("%Y-%m-%d") if date_created else None,
            "join_code": format_join_code(join_code) if manages else None,
            "can_manage": manages,
            "is_creator": creator_id == user.id,
            "is_member": False,
            "members": [],
            "items": [],
        })

    if not groups:
        return groups

    by_id = {g["id"]: g for g in groups}
    group_ids = list(by_id)

    cursor.execute(
        f"""SELECT ugm.group_id, u.id, u.user_name, u.email, u.institution
              FROM user_group_membership ugm
                   JOIN guser u ON u.id = ugm.user_id
             WHERE ugm.group_id IN ({_placeholders(group_ids)})
             ORDER BY u.user_name""",
        group_ids,
    )
    for group_id, member_id, name, email, institution in cursor.fetchall():
        group = by_id[group_id]
        group["members"].append({
            "id": member_id,
            "name": name,
            "institution": institution or "",
            "email": email if group["can_manage"] else None,
            "is_creator": member_id == group["creator_id"],
            "is_pi": member_id == group["pi_user_id"],
        })
        if member_id == user.id:
            group["is_member"] = True

    for item_type, info in ITEM_TYPES.items():
        cursor.execute(
            f"""SELECT m.group_id, i.id, i.share_id, i.{info['title_column']}, i.{info['owner_column']}, u.user_name
                  FROM {info['membership_table']} m
                       JOIN {info['table']} i ON i.id = m.{info['membership_column']}
                       LEFT JOIN guser u ON u.id = i.{info['owner_column']}
                 WHERE m.group_id IN ({_placeholders(group_ids)})
                   AND {info['live_clause'].format(a='i')}
                 ORDER BY i.{info['title_column']}""",
            group_ids,
        )
        for group_id, item_id, share_id, title, owner_id, owner_name in cursor.fetchall():
            group = by_id[group_id]
            group["items"].append({
                "type": item_type,
                "id": item_id,
                "share_id": share_id,
                "title": title,
                "owner_id": owner_id,
                "owner_name": owner_name,
                "can_remove": owner_id == user.id or group["can_manage"],
            })

    return groups


def owned_items(cursor, user):
    """
    The user's own shareable items, by kind ("dataset", "collection", "gene_list"), each with the
    ids of the groups it's shared with.
    """
    _require_user(user)
    result = {}
    for item_type, info in ITEM_TYPES.items():
        cursor.execute(
            f"""SELECT i.id, i.share_id, i.{info['title_column']}, m.group_id
                  FROM {info['table']} i
                       LEFT JOIN {info['membership_table']} m ON m.{info['membership_column']} = i.id
                 WHERE i.{info['owner_column']} = %s
                   AND {info['live_clause'].format(a='i')}
                 ORDER BY i.{info['title_column']}""",
            (user.id,),
        )
        items = {}
        for item_id, share_id, title, group_id in cursor.fetchall():
            item = items.setdefault(item_id, {"id": item_id, "share_id": share_id, "title": title,
                                              "group_ids": []})
            if group_id is not None:
                item["group_ids"].append(group_id)
        result[item_type] = list(items.values())
    return result
