"""
SQL visibility clauses for searching datasets, gene lists and collections (#1383).

Each builder returns (clause, params): a parenthesised SQL condition with %s placeholders and
the values for them. The unified search and the older search pages share these rules:

- Datasets: the unified search and www/cgi/search_datasets.cgi (Dataset Explorer).
- Gene lists: the unified search and www/cgi/search_gene_carts.cgi (Gene List Manager).
- Collections (layouts): the unified search. The rules match www/cgi/get_user_layouts.cgi.

The ownership filter is a list of "yours", "shared", "group" and "public". Several values
combine with OR. A filter with no recognized value matches nothing.
"""

# Datasets that were deleted, or never finished loading, are never searchable.
DATASET_LIVE_CLAUSE = "(d.marked_for_removal = 0 AND d.load_status = 'completed')"

# Items shared with one of the groups the user given as the parameter belongs to (lib/gear/groups.py).
#  Being in a group with someone doesn't show you their other items: only what they chose to share.
def _shared_with_my_groups(membership_table, item_column):
    return (f"SELECT sg.{item_column} FROM {membership_table} sg"
            " JOIN user_group_membership my ON my.group_id = sg.group_id WHERE my.user_id = %s")


# Each rule is a SQL condition and whether it needs the user's id as its one parameter.
#  The order of each dict is the order the conditions appear in the clause.
_DATASET_RULES = {
    "yours": ("d.owner_id = %s", True),
    "public": ("d.is_public = 1", False),
    "shared": ("d.id IN (SELECT ds.dataset_id FROM dataset_shares ds"
               " WHERE ds.is_allowed = 1 AND ds.user_id = %s)", True),
    "group": (f"d.id IN ({_shared_with_my_groups('dataset_group_membership', 'dataset_id')})", True),
}

# Sharing gene lists with a user isn't implemented, so there is no "shared" rule
_GENE_CART_RULES = {
    "yours": ("gc.user_id = %s", True),
    "public": ("gc.is_public = 1", False),
    "group": (f"gc.id IN ({_shared_with_my_groups('gene_cart_group_membership', 'gene_cart_id')})", True),
}

# Collections are shared by link only, so there is no "shared" rule. Site-highlighted
#  ("domain") collections are shown to everyone, so they count as public.
_LAYOUT_RULES = {
    "yours": ("l.user_id = %s", True),
    "public": ("l.is_public = 1 OR l.is_domain = 1", False),
    "group": (f"l.id IN ({_shared_with_my_groups('layout_group_membership', 'layout_id')})", True),
}


def _build(rules, wanted, user):
    """OR together the rules named in wanted (in the rules' own order)."""
    conditions = []
    params = []
    for name, (condition, needs_user) in rules.items():
        if name not in wanted:
            continue
        conditions.append(condition)
        if needs_user:
            params.append(user.id)

    if not conditions:
        # An empty "()" would be invalid SQL; match nothing instead
        return "(0 = 1)", []
    return "(" + " OR ".join(conditions) + ")", params


def dataset_visibility(user, ownership):
    """
    Return (clause, params) limiting dataset alias "d" to what the user may see.

    Logged out: public only, and the ownership filter is ignored.
    Logged in, no filter: public, owned, shared with the user, or shared with one of their groups.
    """
    if not user:
        return _build(_DATASET_RULES, {"public"}, user)
    return _build(_DATASET_RULES, set(ownership or ("public", "yours", "shared", "group")), user)


def gene_cart_visibility(user, ownership):
    """
    Return (clause, params) limiting gene list alias "gc" to what the user may see.

    Logged out: public only. Logged in, no filter: public, owned, or shared with one of the user's groups.
    """
    if not user:
        return _build(_GENE_CART_RULES, {"public"}, user)
    return _build(_GENE_CART_RULES, set(ownership or ("public", "yours", "group")), user)


def layout_visibility(user, ownership):
    """
    Return (clause, params) limiting collection alias "l" to what the user may see.

    Logged out: public and domain only. Logged in, no filter: also owned, or in one of the
    user's groups.
    """
    if not user:
        return _build(_LAYOUT_RULES, {"public"}, user)
    return _build(_LAYOUT_RULES, set(ownership or ("public", "yours", "group")), user)
