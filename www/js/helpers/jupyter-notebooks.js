/**
 * jupyter-notebooks.js - The curated Jupyter notebook browser and launcher, shared by every
 * page that lets users open a dataset in a notebook (expression and projection tiles, the
 * Datasets page).
 *
 * Pages that use it must include /include/jupyter-notebook/notebook-browser.html, which holds
 * the dialog templates. The notebooks come from jupyterhub/notebooks/catalog.json, and portals
 * can turn notebooks off in gear.ini ([jupyterhub] enabled = 0).
 */

import { createToast, getCurrentUser, logErrorInConsole } from "../common.v2.js";

// Most datasets one notebook may include (the launch CGI and hub enforce the same limit)
export const MAX_NOTEBOOK_DATASETS = 10;

const NOTEBOOK_DATA_TYPE_LABELS = { "single-cell": "Single-cell", "bulk": "Bulk / sample-level" };
const NOTEBOOK_LANGUAGE_LABELS = { "python": "Python", "r": "R" };

// Map a gEAR dataset type to the notebook catalog's data types
const notebookDataTypeForDataset = (dtype) => {
    return ["single-cell-rnaseq", "spatial"].includes(dtype) ? "single-cell" : "bulk";
};

// Fetched once per page. Resolves to {enabled, notebooks}; enabled is false when the
// portal turned notebooks off.
let catalogPromise = null;

export const getJupyterNotebookCatalog = () => {
    if (!catalogPromise) {
        catalogPromise = fetch("./cgi/get_jupyter_notebook_catalog.cgi")
            .then((response) => response.json())
            .then((data) => {
                if (data.error) throw new Error(data.error);
                return { enabled: data.enabled !== false, notebooks: data.notebooks || [] };
            })
            .catch((error) => {
                catalogPromise = null;    // allow a retry next time
                throw error;
            });
    }
    return catalogPromise;
};

/**
 * Hides an element (a menu item or button that opens notebooks) if this portal has notebooks
 * turned off. If the catalog can't be loaded the element stays, and the browser explains the error.
 *
 * @param {HTMLElement} element - The element to hide.
 */
export const hideIfNotebooksOff = (element) => {
    getJupyterNotebookCatalog()
        .then(({ enabled }) => { if (!enabled) element.classList.add("is-hidden"); })
        .catch(() => {});
};

// Unique ids for the dialogs on the page
let dialogCount = 0;

/**
 * Opens a browser of curated Jupyter notebooks (Python and R) for a dataset, with search,
 * language and topic filters. If the user is not logged in, shows a login required message instead.
 *
 * @param {object} options
 * @param {object} options.dataset - The dataset to open: {id, share_id, title, dtype}.
 * @param {object[]} [options.otherDatasets] - Datasets the user may add to the notebook, in the same
 *     shape (has_h5ad === 0 marks one without a data file). The dataset itself is skipped if present.
 * @param {string} [options.otherDatasetsSource] - Where otherDatasets come from, e.g. "this profile".
 * @param {string} [options.moreDatasetsHint] - How to get more datasets when a notebook needs them.
 */
export const openNotebookBrowser = async ({ dataset, otherDatasets = [], otherDatasetsSource = "this profile",
    moreDatasetsHint = "Open it from a profile with more datasets." }) => {
    if (!getCurrentUser()?.session_id) {
        showNotebookLoginRequired();
        return;
    }

    const shareId = dataset.share_id;
    const menuTemplate = document.getElementById('tmpl-jupyter-notebook-modal');
    const itemTemplate = document.getElementById('tmpl-jupyter-notebook-item');
    const menuHTML = menuTemplate.content.cloneNode(true);

    const modalDiv = menuHTML.querySelector('.modal');
    modalDiv.id = `jupyter-notebook-modal-${++dialogCount}`;

    const searchInput = modalDiv.querySelector('.js-notebook-search');
    const languageButtons = modalDiv.querySelectorAll('.js-notebook-language-filter button');
    const suitedOnlyCheckbox = modalDiv.querySelector('.js-notebook-suited-only');
    const tagFilter = modalDiv.querySelector('.js-notebook-tag-filter');
    const countLabel = modalDiv.querySelector('.js-notebook-count');
    const list = modalDiv.querySelector('.js-notebook-list');

    const datasetType = notebookDataTypeForDataset(dataset.dtype);
    modalDiv.querySelector('.js-notebook-dataset-title').textContent = dataset.title;
    modalDiv.querySelector('.js-notebook-dataset-type').textContent = `${NOTEBOOK_DATA_TYPE_LABELS[datasetType]} data`;
    modalDiv.querySelector('.js-notebook-dataset-source').textContent = otherDatasetsSource;

    const filters = { text: "", language: "all", suitedOnly: false, tag: null };

    // Other datasets that can be included in the notebook
    const choices = [];
    const seenIds = new Set([dataset.id]);
    for (const other of otherDatasets) {
        if (!other?.share_id || seenIds.has(other.id) || other.has_h5ad === 0) continue;
        seenIds.add(other.id);
        choices.push(other);
    }
    const extraShareIds = new Set();
    const datasetCount = () => 1 + extraShareIds.size;

    const closeBrowser = () => {
        document.removeEventListener("keydown", closeOnEscape);
        modalDiv.remove();
    };
    const closeOnEscape = (event) => {
        if (event.key === "Escape") closeBrowser();
    };
    modalDiv.querySelector('.modal-background').addEventListener("click", closeBrowser);
    modalDiv.querySelector('.delete').addEventListener("click", closeBrowser);
    document.addEventListener("keydown", closeOnEscape);

    document.body.append(menuHTML);
    modalDiv.classList.add("is-active");
    searchInput.focus();

    let notebooks;
    try {
        ({ notebooks } = await getJupyterNotebookCatalog());
    } catch (error) {
        logErrorInConsole(error);
        list.textContent = "The notebook list could not be loaded. Please try again later.";
        return;
    }

    const isSuited = (nb) => (nb.data_types || []).includes(datasetType);

    // Suited notebooks first, then by language, keeping catalog order otherwise
    notebooks = notebooks
        .map((nb, index) => ({ nb, index }))
        .sort((a, b) => (isSuited(b.nb) - isSuited(a.nb)) || a.nb.language.localeCompare(b.nb.language) || (a.index - b.index))
        .map(({ nb }) => nb);

    const searchableText = (nb) => [nb.title, nb.summary, nb.description, NOTEBOOK_LANGUAGE_LABELS[nb.language],
        ...(nb.tags || []), ...(nb.tools || [])].join(" ").toLowerCase();

    const matches = (nb) => {
        if (filters.language !== "all" && nb.language !== filters.language) return false;
        if (filters.suitedOnly && !isSuited(nb)) return false;
        if (filters.tag && !(nb.tags || []).includes(filters.tag)) return false;
        const words = filters.text.toLowerCase().split(/\s+/).filter(Boolean);
        const haystack = searchableText(nb);
        return words.every((word) => haystack.includes(word));
    };

    const renderItem = (nb) => {
        const item = itemTemplate.content.cloneNode(true);
        const article = item.querySelector('article');
        item.querySelector('.js-title').textContent = nb.title;

        const languageTag = item.querySelector('.js-language');
        languageTag.textContent = NOTEBOOK_LANGUAGE_LABELS[nb.language] || nb.language;
        languageTag.classList.add(nb.language === "r" ? "is-success" : "is-info", "is-light");

        item.querySelector('.js-level').textContent = nb.level || "";
        item.querySelector('.js-summary').textContent = nb.summary;
        item.querySelector('.js-description').textContent = nb.description;

        if (!isSuited(nb)) {
            article.classList.add("is-unsuited");
            const designedFor = (nb.data_types || []).map((t) => NOTEBOOK_DATA_TYPE_LABELS[t] || t).join(" or ");
            item.querySelector('.js-suitability-text').textContent =
                `Designed for ${designedFor.toLowerCase()} data; results on this dataset may be limited.`;
            item.querySelector('.js-suitability').classList.remove("is-hidden");
        }

        // Notebooks that need more datasets than are chosen can't be opened yet
        const needed = nb.min_datasets || 1;
        const missingDatasets = needed - datasetCount();
        if (missingDatasets > 0) {
            article.classList.add("is-unsuited");
            let hint = `Needs ${needed} or more datasets: `;
            if (choices.length >= needed - 1) {
                hint += `include ${missingDatasets} more under "Include other datasets from ${otherDatasetsSource}" above.`;
            } else {
                hint += `there aren't enough other datasets in ${otherDatasetsSource}. ${moreDatasetsHint}`;
            }
            item.querySelector('.js-needs-datasets-text').textContent = hint;
            item.querySelector('.js-needs-datasets').classList.remove("is-hidden");
        }

        const tools = item.querySelector('.js-tools');
        for (const tool of nb.tools || []) {
            const tag = document.createElement("span");
            tag.className = "tag is-light";
            tag.textContent = tool;
            tools.append(tag);
        }

        const openButton = item.querySelector('.js-open');
        openButton.setAttribute("aria-label", `Open ${nb.title} (${NOTEBOOK_LANGUAGE_LABELS[nb.language]})`);
        if (missingDatasets > 0) {
            openButton.disabled = true;
            openButton.title = `Choose ${needed} or more datasets to open this notebook`;
        }
        openButton.addEventListener("click", async () => {
            openButton.classList.add("is-loading");
            const launched = await launchNotebook(shareId, nb.language, nb.id, [...extraShareIds]);
            openButton.classList.remove("is-loading");
            if (launched) closeBrowser();
        });
        return item;
    };

    const render = () => {
        const visible = notebooks.filter(matches);
        list.replaceChildren(...visible.map(renderItem));
        countLabel.textContent = `${visible.length} of ${notebooks.length} notebooks`;
        if (!visible.length) {
            const empty = document.createElement("p");
            empty.className = "has-text-grey";
            empty.textContent = "No notebooks match these filters. Try a different search or clear the filters.";
            list.append(empty);
        }
    };

    // Checkboxes for including other datasets
    if (choices.length) {
        const datasetsSection = modalDiv.querySelector('.js-notebook-datasets');
        const datasetList = modalDiv.querySelector('.js-notebook-dataset-list');
        const datasetSummary = modalDiv.querySelector('.js-notebook-dataset-summary');
        modalDiv.querySelector('.js-notebook-dataset-limit').textContent =
            `Up to ${MAX_NOTEBOOK_DATASETS - 1} more can be included. They are available in the notebook alongside this dataset, read-only.`;

        const checkboxes = [];
        const updateDatasets = () => {
            const full = datasetCount() >= MAX_NOTEBOOK_DATASETS;
            for (const box of checkboxes) box.disabled = full && !box.checked;
            datasetSummary.textContent = extraShareIds.size
                ? `(${datasetCount()} datasets chosen)`
                : "(optional)";
            render();
        };

        for (const other of choices) {
            const label = document.createElement("label");
            label.className = "checkbox is-size-7 is-flex is-align-items-center";
            const box = document.createElement("input");
            box.type = "checkbox";
            box.className = "mr-2";
            box.addEventListener("change", () => {
                if (box.checked) extraShareIds.add(other.share_id);
                else extraShareIds.delete(other.share_id);
                updateDatasets();
            });
            const title = document.createElement("span");
            title.textContent = other.title;
            const type = document.createElement("span");
            type.className = "tag is-light is-small ml-2";
            type.textContent = NOTEBOOK_DATA_TYPE_LABELS[notebookDataTypeForDataset(other.dtype)];
            label.append(box, title, type);
            datasetList.append(label);
            checkboxes.push(box);
        }
        datasetsSection.classList.remove("is-hidden");
        datasetSummary.textContent = "(optional)";
    }

    // Topic filter chips: every tag used by more than one notebook
    const tagCounts = {};
    for (const nb of notebooks) {
        for (const tag of nb.tags || []) tagCounts[tag] = (tagCounts[tag] || 0) + 1;
    }
    const topicTags = Object.keys(tagCounts).filter((tag) => tagCounts[tag] > 1).sort();
    for (const tag of topicTags) {
        const chip = document.createElement("button");
        chip.type = "button";
        chip.className = "tag is-rounded";
        chip.textContent = tag;
        chip.setAttribute("aria-pressed", "false");
        chip.addEventListener("click", () => {
            filters.tag = filters.tag === tag ? null : tag;
            for (const other of tagFilter.querySelectorAll('.tag')) {
                const active = other.textContent === filters.tag;
                other.classList.toggle("is-primary", active);
                other.setAttribute("aria-pressed", String(active));
            }
            render();
        });
        tagFilter.append(chip);
    }

    searchInput.addEventListener("input", () => {
        filters.text = searchInput.value;
        render();
    });
    for (const button of languageButtons) {
        button.addEventListener("click", () => {
            filters.language = button.dataset.language;
            for (const other of languageButtons) {
                const active = other === button;
                other.classList.toggle("is-selected", active);
                other.classList.toggle("is-primary", active);
            }
            render();
        });
    }
    suitedOnlyCheckbox.addEventListener("change", () => {
        filters.suitedOnly = suitedOnlyCheckbox.checked;
        render();
    });

    render();
};

/**
 * Displays a modal indicating the user must log in to use Jupyter notebooks.
 */
export const showNotebookLoginRequired = () => {
    const loginTemplate = document.getElementById('tmpl-jupyter-notebook-login-required-modal');
    if (!loginTemplate) {
        return;
    }
    const loginHTML = loginTemplate.content.cloneNode(true);

    const modalDiv = loginHTML.querySelector('.modal');
    modalDiv.id = `jupyter-login-required-modal-${++dialogCount}`;

    const closeOnEscape = (event) => {
        if (event.key === "Escape" && modalDiv.classList.contains("is-active")) {
            closeLogin();
        }
    };
    const closeLogin = () => {
        document.removeEventListener("keydown", closeOnEscape);
        modalDiv.remove();
    };
    loginHTML.querySelector('.modal-background').addEventListener("click", closeLogin);
    loginHTML.querySelector('.delete').addEventListener("click", closeLogin);

    const loginLink = loginHTML.querySelector('.js-trigger-navbar-login');
    if (loginLink) {
        loginLink.addEventListener("click", (event) => {
            event.preventDefault();
            closeLogin();

            // Open the navbar login dropdown
            const navbarLoginControls = document.getElementById("navbar-login-controls");
            if (navbarLoginControls) {
                navbarLoginControls.classList.remove("is-hidden");
                navbarLoginControls.querySelector('.not-logged-in')?.classList.add('is-active');
            }

            // Put the cursor in the E-mail address field of the login form
            setTimeout(() => document.querySelector("#user-email")?.focus(), 100);
        });
    }

    document.body.append(loginHTML);
    modalDiv.classList.add("is-active");
    document.addEventListener("keydown", closeOnEscape);
};

/**
 * Launches a curated Jupyter notebook for a dataset in a new tab.
 *
 * @param {string} shareId - The share ID of the dataset.
 * @param {string} language - The notebook language ('python' or 'r').
 * @param {string} notebookId - The catalog id of the notebook to open.
 * @param {string[]} extraShareIds - Share IDs of other datasets to include.
 * @returns {Promise<boolean>} True if the notebook was opened.
 */
export const launchNotebook = async (shareId, language, notebookId = "getting_started", extraShareIds = []) => {
    // Open the tab now, while we still have the click's user gesture, so
    // popup blockers allow it. It is pointed at the hub once the URL is ready.
    const newTab = window.open("", "_blank");
    try {
        const sessionId = getCurrentUser()?.session_id || '';
        const params = new URLSearchParams({ share_id: shareId, language, notebook_id: notebookId, session_id: sessionId });
        if (extraShareIds.length) params.set("extra_share_ids", extraShareIds.join(","));
        const response = await fetch(`./cgi/get_jupyter_notebook_launch_url.cgi?${params}`);
        const data = await response.json();

        if (data.error || !data.url) {
            newTab?.close();
            createToast(`Error launching Jupyter Notebook: ${data.error || "no launch URL returned"}`, "is-danger");
            return false;
        }

        if (newTab) {
            newTab.opener = null;
            newTab.location.href = data.url;
        } else {
            window.open(data.url, "_blank", "noopener");
        }
        return true;
    } catch (error) {
        newTab?.close();
        logErrorInConsole(error);
        createToast("Error launching Jupyter Notebook. Please try again.", "is-danger");
        return false;
    }
};
