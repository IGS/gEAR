'use strict';

/*
 * "Share with groups" dialog: lets the owner of a dataset, collection or gene list choose which of
 * their lab groups can see it. Site admins can use it on anyone's item, with every group listed. Used by Dataset Explorer, the expression page tiles and the Gene List
 * Manager. Ticking a group shares the item at once; unticking it unshares it.
 *
 * The server (www/cgi/manage_groups.cgi, rules in lib/gear/groups.py) checks that the user owns the
 * item and belongs to the group, or is a site admin, whatever this page shows. Group names are typed by other users, so
 * they are only set with textContent.
 */

import { closeModal, convertToFormData, createToast, getCurrentUser, logErrorInConsole, openModal } from "./common.v2.js";

const ITEM_TYPE_NOUNS = { dataset: "dataset", collection: "dataset collection", gene_list: "gene list" };
const MODAL_ID = "group-share-modal";

/**
 * Calls manage_groups.cgi and returns its JSON. Throws an Error whose message is for the user.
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
 * The dialog's element, made the first time it is needed.
 */
const getModal = () => {
    let modal = document.getElementById(MODAL_ID);
    if (modal) return modal;

    modal = document.createElement("div");
    modal.id = MODAL_ID;
    modal.className = "modal";
    modal.setAttribute("role", "dialog");
    modal.setAttribute("aria-labelledby", `${MODAL_ID}-title`);
    modal.innerHTML = `
        <div class="modal-background"></div>
        <div class="modal-card">
            <header class="modal-card-head">
                <p id="${MODAL_ID}-title" class="modal-card-title">Share with groups</p>
                <button class="delete js-group-share-close" aria-label="Close"></button>
            </header>
            <section class="modal-card-body">
                <p class="mb-2">Members of the groups you tick can see <strong class="js-group-share-item"></strong>.
                    Changes are saved as soon as you tick or untick a group.</p>
                <p class="js-group-share-admin is-hidden notification is-info is-light py-2 px-3 is-size-7">
                    As a site admin you can share anyone's item with any group.</p>
                <div class="js-group-share-loading has-text-centered py-4">
                    <span class="icon"><i class="mdi mdi-loading mdi-spin mdi-24px"></i></span>
                </div>
                <div class="js-group-share-list"></div>
                <p class="js-group-share-none is-hidden">
                    You aren't in any groups yet. You can create or join one on the
                    <a href="./groups.html">Groups page</a>.
                </p>
            </section>
            <footer class="modal-card-foot is-justify-content-space-between">
                <a href="./groups.html" class="is-size-7">Manage your groups</a>
                <button class="button js-group-share-close">Done</button>
            </footer>
        </div>`;
    document.body.append(modal);

    for (const elt of modal.querySelectorAll(".modal-background, .js-group-share-close")) {
        elt.addEventListener("click", () => closeModal(modal));
    }
    document.addEventListener("keydown", (event) => {
        if (event.key === "Escape") closeModal(modal);
    });
    return modal;
};

/**
 * One group's checkbox row. Ticking shares the item; unticking unshares it.
 */
const buildGroupRow = (group, itemType, itemId) => {
    const label = document.createElement("label");
    label.className = "checkbox is-block py-1";

    const checkbox = document.createElement("input");
    checkbox.type = "checkbox";
    checkbox.className = "mr-2";
    checkbox.checked = group.shared;

    const name = document.createElement("span");
    name.textContent = group.label;

    checkbox.addEventListener("change", async () => {
        const share = checkbox.checked;
        checkbox.disabled = true;
        try {
            await callGroups(share ? "share" : "unshare", { group_id: group.id, item_type: itemType, item_id: itemId });
            createToast(share ? `Shared with ${group.label}` : `No longer shared with ${group.label}`, "is-success");
        } catch (error) {
            checkbox.checked = !share;
            createToast(error.message);
        } finally {
            checkbox.disabled = false;
        }
    });

    label.append(checkbox, name);
    return label;
};

/**
 * Opens the dialog for one of the current user's own items (or any item, for a site admin).
 *
 * @param {string} itemType - "dataset", "collection" or "gene_list".
 * @param {string|number} itemId - The item's id (not its share id).
 * @param {string} title - The item's title, shown in the dialog.
 */
export const openGroupShareModal = async (itemType, itemId, title) => {
    if (!getCurrentUser()?.session_id) {
        createToast("Log in to share with your groups.", "is-warning");
        return;
    }

    const modal = getModal();
    const list = modal.querySelector(".js-group-share-list");
    const loading = modal.querySelector(".js-group-share-loading");
    const none = modal.querySelector(".js-group-share-none");

    modal.querySelector(".js-group-share-admin").classList.toggle("is-hidden", !getCurrentUser()?.is_admin);
    modal.querySelector(".js-group-share-item").textContent = title || `this ${ITEM_TYPE_NOUNS[itemType] || "item"}`;
    list.replaceChildren();
    none.classList.add("is-hidden");
    loading.classList.remove("is-hidden");
    openModal(modal);

    try {
        const { groups } = await callGroups("item_groups", { item_type: itemType, item_id: itemId });
        if (!groups.length) {
            none.classList.remove("is-hidden");
        }
        for (const group of groups) {
            list.append(buildGroupRow(group, itemType, itemId));
        }
    } catch (error) {
        closeModal(modal);
        createToast(error.message);
    } finally {
        loading.classList.add("is-hidden");
    }
};
