'use strict';

// Stepper Functions
// Functions to reduce redundancy in common actions for stepper components
// This is for https://github.com/octoshrimpy/bulma-o-steps/tree/master
// Used by the single-cell workbench and the dataset uploader.

// States
// Completed steps
// parent.is-dashed: The past steps that have been completed
// i.mdi-check: The icon for the completed steps

// Active step
// parent.is-active: Line marker up to the current step
// is-light: The current step
// i.mdi-pencil: The icon for the active step

// Failed step
// is-danger: Failed step
// parent.is-active: Line marker up to the failed step

// Irreversible (blocked) steps
// is-dark: The blocked step
// i.mdi-lock: The icon for the irreversible steps
// parent.is-dashed turned off

// Each function works on a step's marker element (.steps-marker), whose parent is the step's
// .steps-segment and which holds the step's <i> icon. The "...WithHref" versions find the marker
// by its href, for steppers whose markers are links (the single-cell workbench). Steppers whose
// steps can't be clicked (the dataset uploader) pass the marker elements themselves.

// The href lookups use `.steps:not(.is-hidden)` to avoid selecting hidden steps:
// in the single-cell workbench, there are two steppers that have the same hrefs, but one is hidden.
const VISIBLE_STEPPER = ".steps:not(.is-hidden)";

/**
 * Finds the marker of a step in the visible stepper by its href.
 * @param {string} selectorHref - The href of the step, e.g. "#primary-filter-s".
 * @returns {HTMLElement} The step's marker.
 */
const markerWithHref = (selectorHref) => document.querySelector(`${VISIBLE_STEPPER} a[href='${selectorHref}']`);

/**
 * Removes every state from a step, leaving it not yet reached.
 * @param {HTMLElement} marker - The step's marker.
 */
const clearStep = (marker) => {
    marker.classList.remove("is-light", "is-danger", "is-dark");
    marker.parentElement.classList.remove("is-active", "is-dashed");
    marker.querySelector("i").classList.remove("mdi-pencil", "mdi-check", "mdi-lock");
}

/**
 * Blocks a step (it can't be gone back to).
 * @param {HTMLElement} marker - The step's marker.
 */
export const blockStep = (marker) => {
    marker.parentElement.classList.remove("is-dashed", "is-active", "is-light");
    marker.classList.add("is-dark");
    marker.querySelector("i").classList.remove("mdi-check", "mdi-pencil");
    marker.querySelector("i").classList.add("mdi-lock");
}

/**
 * Blocks a step with the specified href.
 * @param {string} selectorHref - The href of the step to be blocked.
 */
export const blockStepWithHref = (selectorHref) => blockStep(markerWithHref(selectorHref));

/**
 * Marks a step as failed.
 * @param {HTMLElement} marker - The step's marker.
 */
export const failStep = (marker) => {
    marker.parentElement.classList.add("is-active");
    marker.classList.remove("is-light");
    marker.classList.add("is-danger");
    marker.querySelector("i").classList.remove("mdi-check");
}

/**
 * Marks a step as failed by adding appropriate CSS classes to the step element.
 * @param {string} selectorHref - The href attribute value of the step element to mark as failed.
 */
export const failStepWithHref = (selectorHref) => failStep(markerWithHref(selectorHref));

/**
 * Marks a step as passed (completed).
 * @param {HTMLElement} marker - The step's marker.
 */
export const passStep = (marker) => {
    marker.parentElement.classList.remove("is-active");
    marker.parentElement.classList.add("is-dashed");
    marker.classList.remove("is-danger", "is-light");
    marker.querySelector("i").classList.remove("mdi-pencil");
    marker.querySelector("i").classList.add("mdi-check");
}

/**
 * Marks a step as passed by adding appropriate CSS classes to the step element.
 * @param {string} selectorHref - The href attribute value of the step element to mark as passed.
 */
export const passStepWithHref = (selectorHref) => passStep(markerWithHref(selectorHref));

/**
 * Opens a step so it can be worked on.
 * @param {HTMLElement} marker - The step's marker.
 * @param {boolean} isActive - Also make it the active step (the line is drawn up to it). Defaults to false.
 */
export const openStep = (marker, isActive=false) => {
    marker.classList.add("is-light");
    marker.querySelector("i").classList.add("mdi-pencil");
    if (isActive) {
        marker.parentElement.classList.add("is-active");
    }
}

/**
 * Opens the next step hrefs and applies appropriate classes to the elements.
 * @param {string[]} selectorHrefs - An array of hrefs for the selectors.
 * @param {string|null} activeSelectorHref - The href of the active selector. Defaults to null.
 * @param {boolean} clickActive - Specifies whether to click the active step. Defaults to false.
 */
export const openNextStepWithHrefs = (selectorHrefs, activeSelectorHref=null, clickActive=false) => {

    // if length of selectorHrefs is 1, then the step is the active step
    if (selectorHrefs.length === 1) {
        activeSelectorHref = selectorHrefs[0]
    }

    for (const href of selectorHrefs) {
        openStep(markerWithHref(href));
    }

    if (activeSelectorHref) {
        const activeMarker = markerWithHref(activeSelectorHref);
        activeMarker.parentElement.classList.add("is-active");
        // click the active step
        if (clickActive) {
            activeMarker.click();
        }
    }
}

/**
 * Shows the stepper at a step: the steps before it are passed, it is the active step, and the
 * steps after it are not reached yet. Any earlier state (failed, blocked) is cleared.
 *
 * @param {HTMLElement[]} markers - Every step's marker, in order.
 * @param {HTMLElement} activeMarker - The marker of the step to show as active.
 */
export const goToStep = (markers, activeMarker) => {
    if (!markers.includes(activeMarker)) {
        throw new Error("goToStep: the active step's marker is not one of the stepper's markers");
    }

    let activeReached = false;
    for (const marker of markers) {
        clearStep(marker);
        if (marker === activeMarker) {
            openStep(marker, true);
            activeReached = true;
        } else if (!activeReached) {
            passStep(marker);
        }
    }
}

/**
 * Resets the stepper by removing classes and icons from each step element.
 * Optionally, sets a specific step as active based on the provided href.
 *
 * @param {string|null} activeSelectorHref - The href of the step to set as active. Default is null.
 */
export const resetStepperWithHrefs = (activeSelectorHref=null) => {
    const markers = Array.from(document.querySelectorAll(`${VISIBLE_STEPPER} .steps-marker`));

    if (!activeSelectorHref) {
        markers.forEach(clearStep);
        // make the first step active
        markers[0].parentElement.classList.add("is-active");
        return;
    }

    const activeMarker = markers.find((marker) => marker.getAttribute("href") === activeSelectorHref);
    if (!activeMarker) {
        markers.forEach(clearStep);
        return;
    }
    goToStep(markers, activeMarker);
}
