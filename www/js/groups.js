'use strict';

/*
 * Lab group administration (groups.html). The server side is www/cgi/manage_groups.cgi, and the
 * rules (who can manage, what's shared) are in lib/gear/groups.py.
 *
 * Group names, descriptions and member names are typed by other users, so they are only ever set
 * with textContent, never as HTML.
 */

import {
    closeModal, convertToFormData, copyToClipboard, createToast, getCurrentUser, getRootUrl,
    getUrlParameter, initCommonUI, logErrorInConsole, openModal, registerPageSpecificLoginUIUpdates,
} from "./common.v2.js";

const ITEM_TYPE_LABELS = { dataset: "Dataset", collection: "Collection", gene_list: "Gene list" };

// Where each kind of shared item opens (by its share id)
const ITEM_LINKS = { dataset: "p?s=", collection: "p?l=", gene_list: "p?c=" };

let groups = [];
let isAdmin = false;
let editingGroup = null;
let sharingGroup = null;
let myItems = null;
let shareTab = "dataset";

/**
 * Calls manage_groups.cgi and returns its JSON. Throws an Error whose message is for the user.
 *
 * @param {string} action - The CGI action.
 * @param {Object} params - Other form fields.
 * @returns {Promise<Object>} The response data.
 */
const callGroups = async (action, params = {}) => {
    let data;
    try {
        ({ data } = await axios.post("./cgi/manage_groups.cgi", convertToFormData({
            session_id: getCurrentUser()?.session_id,
            action,
            ...params,
        })));
    } catch (error) {
        logErrorInConsole(error);
        throw new Error("Unable to reach the server. Please try again.");
    }
    if (data?.success !== 1) {
        throw new Error(data?.error || "Something went wrong. Please try again.");
    }
    return data;
};

/**
 * Runs an action, showing its error (if any) as a toast. Returns the data, or null on failure.
 */
const tryAction = async (action, params = {}, buttonElt = null) => {
    buttonElt?.classList.add("is-loading");
    try {
        return await callGroups(action, params);
    } catch (error) {
        createToast(error.message);
        return null;
    } finally {
        buttonElt?.classList.remove("is-loading");
    }
};

const makeTag = (text, classes) => {
    const tag = document.createElement("span");
    tag.className = `tag ${classes}`;
    tag.textContent = text;
    return tag;
};

const makeButton = (text, classes, icon = null) => {
    const button = document.createElement("button");
    button.type = "button";
    button.className = `button ${classes}`;
    if (icon) {
        const iconElt = document.createElement("span");
        iconElt.className = "icon";
        iconElt.innerHTML = `<i class="mdi ${icon}" aria-hidden="true"></i>`;
        button.append(iconElt);
        const textElt = document.createElement("span");
        textElt.textContent = text;
        button.append(textElt);
    } else {
        button.textContent = text;
    }
    return button;
};

/* --- Loading and drawing groups --- */

const loadGroups = async () => {
    const showAll = document.getElementById("show-all-groups").checked;
    try {
        const data = await callGroups("list", showAll ? { all: "1" } : {});
        groups = data.groups;
        isAdmin = data.is_admin;
    } catch (error) {
        createToast(error.message);
        return;
    }
    document.getElementById("show-all-groups-c").classList.toggle("is-hidden", !isAdmin);
    drawGroups();
};

const drawGroups = () => {
    const listElt = document.getElementById("groups-list");
    listElt.replaceChildren();
    document.getElementById("no-groups-msg").classList.toggle("is-hidden", groups.length > 0);

    for (const group of groups) {
        listElt.append(buildGroupCard(group));
    }
};

const buildGroupCard = (group) => {
    const card = document.getElementById("tmpl-group").content.firstElementChild.cloneNode(true);
    card.dataset.groupId = group.id;

    card.querySelector(".js-group-label").textContent = group.label;
    const tagsElt = card.querySelector(".js-group-tags");
    if (group.is_creator) {
        tagsElt.append(makeTag("You created this", "is-primary is-light"));
    } else if (group.is_member) {
        tagsElt.append(makeTag("Member", "is-info is-light"));
    } else if (group.can_manage) {
        tagsElt.append(makeTag("Site admin view", "is-warning is-light"));
    }

    const descriptionElt = card.querySelector(".js-group-description");
    descriptionElt.textContent = group.description;
    descriptionElt.classList.toggle("is-hidden", !group.description);

    const pi = group.members.find((m) => m.is_pi);
    const meta = [`Created by ${group.creator_name || "unknown"}`];
    if (group.date_created) meta.push(`on ${group.date_created}`);
    if (pi) meta.push(`· PI: ${pi.name}`);
    card.querySelector(".js-group-meta").textContent = meta.join(" ");

    // Join code (managers only)
    if (group.can_manage) {
        const codeC = card.querySelector(".js-join-code-c");
        codeC.classList.remove("is-hidden");
        const codeElt = card.querySelector(".js-join-code");
        codeElt.textContent = group.join_code || "none yet";
        card.querySelector(".js-copy-code").classList.toggle("is-hidden", !group.join_code);
        card.querySelector(".js-copy-link").classList.toggle("is-hidden", !group.join_code);
        card.querySelector(".js-new-code-text").textContent = group.join_code ? "New code" : "Make a join code";

        card.querySelector(".js-copy-code").addEventListener("click", async () => {
            const copied = await copyToClipboard(group.join_code);
            createToast(copied ? "Join code copied" : "Couldn't copy. Select the code and copy it instead.",
                        copied ? "is-success" : "is-warning");
        });
        card.querySelector(".js-copy-link").addEventListener("click", async () => {
            const link = `${getRootUrl()}/groups.html?join=${encodeURIComponent(group.join_code)}`;
            const copied = await copyToClipboard(link);
            createToast(copied ? "Invite link copied" : "Couldn't copy the link.", copied ? "is-success" : "is-warning");
        });
        card.querySelector(".js-new-code").addEventListener("click", async (event) => {
            if (group.join_code && !confirm("Make a new join code? The current code will stop working.")) return;
            const data = await tryAction("new_join_code", { group_id: group.id }, event.currentTarget);
            if (data) {
                createToast("New join code made", "is-success");
                await loadGroups();
            }
        });
    }

    // Members
    card.querySelector(".js-member-count").textContent = group.members.length;
    const membersElt = card.querySelector(".js-members");
    for (const member of group.members) {
        membersElt.append(buildMemberRow(group, member));
    }

    // Shared items
    const itemsElt = card.querySelector(".js-items");
    for (const item of group.items) {
        itemsElt.append(buildItemRow(group, item));
    }
    card.querySelector(".js-no-items").classList.toggle("is-hidden", group.items.length > 0);

    if (group.is_member) {
        const shareButton = card.querySelector(".js-share-items");
        shareButton.classList.remove("is-hidden");
        shareButton.addEventListener("click", () => openShareModal(group));
    }

    // Footer actions
    const footerActions = {
        ".js-edit-group": group.can_manage ? () => openEditModal(group) : null,
        ".js-delete-group": group.can_manage ? () => deleteGroup(group) : null,
        ".js-leave-group": group.is_member && !group.is_creator ? () => leaveGroup(group) : null,
    };
    let anyFooterAction = false;
    for (const [selector, handler] of Object.entries(footerActions)) {
        if (!handler) continue;
        anyFooterAction = true;
        const button = card.querySelector(selector);
        button.classList.remove("is-hidden");
        button.addEventListener("click", handler);
    }
    if (!anyFooterAction) card.querySelector(".js-group-actions").remove();

    return card;
};

const buildMemberRow = (group, member) => {
    const row = document.createElement("tr");

    const nameCell = document.createElement("td");
    const name = document.createElement("span");
    name.textContent = member.name;
    nameCell.append(name);
    if (member.is_creator) nameCell.append(" ", makeTag("Creator", "is-primary is-light"));
    if (member.is_pi) nameCell.append(" ", makeTag("PI", "is-success is-light"));
    if (member.email || member.institution) {
        const details = document.createElement("div");
        details.className = "is-size-7 has-text-grey";
        details.textContent = [member.institution, member.email].filter(Boolean).join(" · ");
        nameCell.append(details);
    }
    row.append(nameCell);

    const actionCell = document.createElement("td");
    actionCell.className = "has-text-right";
    if (group.can_manage && !member.is_creator) {
        const button = makeButton("Remove", "is-small is-danger is-light");
        button.setAttribute("aria-label", `Remove ${member.name} from the group`);
        button.addEventListener("click", async () => {
            if (!confirm(`Remove ${member.name} from ${group.label}? Anything they shared with the group will be unshared.`)) return;
            const data = await tryAction("remove_member", { group_id: group.id, member_id: member.id }, button);
            if (data) {
                createToast(`${member.name} was removed`, "is-success");
                await loadGroups();
            }
        });
        actionCell.append(button);
    }
    row.append(actionCell);
    return row;
};

const buildItemRow = (group, item) => {
    const row = document.createElement("tr");

    const typeCell = document.createElement("td");
    typeCell.append(makeTag(ITEM_TYPE_LABELS[item.type], "is-light"));
    row.append(typeCell);

    const titleCell = document.createElement("td");
    const link = document.createElement("a");
    link.href = `./${ITEM_LINKS[item.type]}${encodeURIComponent(item.share_id)}`;
    link.target = "_blank";
    link.textContent = item.title;
    titleCell.append(link);
    const owner = document.createElement("div");
    owner.className = "is-size-7 has-text-grey";
    owner.textContent = `Shared by ${item.owner_name || "unknown"}`;
    titleCell.append(owner);
    row.append(titleCell);

    const actionCell = document.createElement("td");
    actionCell.className = "has-text-right";
    if (item.can_remove) {
        const button = makeButton("Unshare", "is-small is-outlined");
        button.setAttribute("aria-label", `Remove ${item.title} from the group`);
        button.addEventListener("click", async () => {
            const data = await tryAction("unshare", { group_id: group.id, item_type: item.type, item_id: item.id }, button);
            if (data) await loadGroups();
        });
        actionCell.append(button);
    }
    row.append(actionCell);
    return row;
};

/* --- Group actions --- */

const deleteGroup = async (group) => {
    if (!confirm(`Delete ${group.label}? Its members lose access to everything shared with it. This can't be undone.`)) return;
    const data = await tryAction("delete", { group_id: group.id });
    if (data) {
        createToast(`${group.label} was deleted`, "is-success");
        await loadGroups();
    }
};

const leaveGroup = async (group) => {
    if (!confirm(`Leave ${group.label}? Anything you shared with it will be unshared, and you'll need a join code to come back.`)) return;
    const data = await tryAction("leave", { group_id: group.id });
    if (data) {
        createToast(`You left ${group.label}`, "is-success");
        await loadGroups();
    }
};

const openEditModal = (group) => {
    editingGroup = group;
    document.getElementById("edit-label").value = group.label;
    document.getElementById("edit-description").value = group.description;

    const select = document.getElementById("edit-pi");
    select.replaceChildren();
    const none = document.createElement("option");
    none.value = "";
    none.textContent = "No PI";
    select.append(none);
    for (const member of group.members) {
        const option = document.createElement("option");
        option.value = member.id;
        option.textContent = member.name;
        option.selected = member.is_pi;
        select.append(option);
    }
    openModal(document.getElementById("edit-group-modal"));
    document.getElementById("edit-label").focus();
};

document.getElementById("edit-group-save").addEventListener("click", async (event) => {
    const data = await tryAction("update", {
        group_id: editingGroup.id,
        label: document.getElementById("edit-label").value,
        description: document.getElementById("edit-description").value,
        pi_user_id: document.getElementById("edit-pi").value,
    }, event.currentTarget);
    if (data) {
        closeModal(document.getElementById("edit-group-modal"));
        createToast("Group saved", "is-success");
        await loadGroups();
    }
});

/* --- Sharing items --- */

const openShareModal = async (group) => {
    sharingGroup = group;
    document.getElementById("share-items-group-label").textContent = group.label;
    document.getElementById("share-items-filter").value = "";
    myItems = null;
    drawShareList();
    openModal(document.getElementById("share-items-modal"));

    try {
        myItems = (await callGroups("my_items")).items;
    } catch (error) {
        createToast(error.message);
        return;
    }
    drawShareList();
};

const drawShareList = () => {
    for (const tab of document.querySelectorAll("#share-items-tabs li")) {
        tab.classList.toggle("is-active", tab.dataset.type === shareTab);
    }

    const listElt = document.getElementById("share-items-list");
    listElt.replaceChildren();
    const emptyElt = document.getElementById("share-items-empty");

    if (!myItems) {
        listElt.textContent = "Loading…";
        emptyElt.classList.add("is-hidden");
        return;
    }

    const filter = document.getElementById("share-items-filter").value.trim().toLowerCase();
    const items = (myItems[shareTab] || []).filter((item) => !filter || (item.title || "").toLowerCase().includes(filter));
    emptyElt.classList.toggle("is-hidden", items.length > 0);
    emptyElt.textContent = filter ? "Nothing matches the filter." : "You don't have any of these yet.";

    for (const item of items) {
        const field = document.createElement("div");
        field.className = "field mb-1";
        const label = document.createElement("label");
        label.className = "checkbox";
        const checkbox = document.createElement("input");
        checkbox.type = "checkbox";
        checkbox.checked = item.group_ids.includes(sharingGroup.id);
        label.append(checkbox, " ", document.createTextNode(item.title || "(untitled)"));
        field.append(label);

        checkbox.addEventListener("change", async () => {
            checkbox.disabled = true;
            const action = checkbox.checked ? "share" : "unshare";
            const data = await tryAction(action, { group_id: sharingGroup.id, item_type: shareTab, item_id: item.id });
            if (data) {
                item.group_ids = checkbox.checked
                    ? [...item.group_ids, sharingGroup.id]
                    : item.group_ids.filter((id) => id !== sharingGroup.id);
            } else {
                checkbox.checked = !checkbox.checked;
            }
            checkbox.disabled = false;
        });
        listElt.append(field);
    }
};

for (const tab of document.querySelectorAll("#share-items-tabs li")) {
    tab.addEventListener("click", (event) => {
        event.preventDefault();
        shareTab = tab.dataset.type;
        drawShareList();
    });
}
document.getElementById("share-items-filter").addEventListener("input", drawShareList);

/* --- Modals --- */

for (const modal of document.querySelectorAll(".modal")) {
    for (const closer of modal.querySelectorAll(".js-modal-close")) {
        closer.addEventListener("click", async () => {
            closeModal(modal);
            // Sharing changes what the group cards show
            if (modal.id === "share-items-modal") await loadGroups();
        });
    }
}

/* --- Join and create --- */

document.getElementById("join-form").addEventListener("submit", async (event) => {
    event.preventDefault();
    const input = document.getElementById("join-code");
    const data = await tryAction("join", { join_code: input.value }, document.getElementById("join-submit"));
    if (!data) return;

    input.value = "";
    createToast(data.already_member ? `You're already in ${data.group_label}` : `You joined ${data.group_label}`, "is-success");
    // Don't leave the code in the address bar of an invite link
    const url = new URL(window.location);
    if (url.searchParams.has("join")) {
        url.searchParams.delete("join");
        history.replaceState(null, "", url);
    }
    await loadGroups();
});

document.getElementById("create-form").addEventListener("submit", async (event) => {
    event.preventDefault();
    const data = await tryAction("create", {
        label: document.getElementById("create-label").value,
        description: document.getElementById("create-description").value,
    }, document.getElementById("create-submit"));
    if (!data) return;

    document.getElementById("create-label").value = "";
    document.getElementById("create-description").value = "";
    createToast("Group created. Send its join code to the people you want in it.", "is-success");
    await loadGroups();
});

document.getElementById("show-all-groups").addEventListener("change", loadGroups);

/* --- Entry point --- */

const handlePageSpecificLoginUIUpdates = async () => {
    document.getElementById("page-header-label").textContent = "Groups";
    for (const elt of document.querySelectorAll("#primary-nav .menu-list a.is-active")) {
        elt.classList.remove("is-active");
    }

    if (!getCurrentUser()?.session_id) {
        document.getElementById("not-logged-in-msg").classList.remove("is-hidden");
        document.getElementById("groups-c").classList.add("is-hidden");
        return;
    }

    document.getElementById("not-logged-in-msg").classList.add("is-hidden");
    document.getElementById("groups-c").classList.remove("is-hidden");

    // An invite link (groups.html?join=CODE) fills in the code; the user still clicks Join
    const joinCode = getUrlParameter("join");
    if (joinCode) {
        document.getElementById("join-code").value = joinCode;
        document.getElementById("join-code").focus();
    }

    await loadGroups();
};
registerPageSpecificLoginUIUpdates(handlePageSpecificLoginUIUpdates);

await initCommonUI();
