'use strict';

import { apiCallsMixin, convertToFormData, createToast, getCurrentUser, guid, initCommonUI, openModal } from "./common.v2.js";
import { HubContainer, TrackContainer, TRACK_STATUS_COLORS } from "./classes/trackhub.js";
import { failStep, goToStep } from "./helpers/stepper-fxns.js";

/* --- constants and variables --- */

let datasetUid = null;
let shareUid = null;
let datasetFormat = null;   // set when user chooses a dataset type
let spatialFormat = null;   // set when user chooses a spatial platform (if applicable)
let performPrimaryAnalysis = true

// TrackHub stuff
let hubContainer;
let trackContainer;

let processingStatus = null;
const processingStatusCheckInterval = 10; // seconds
let processingStatusTimer = null;   // the interval polling the processing status, while on that step

// Metadata template field rules, built from lib/gear/metadata_fields.py by bin/build_metadata_templates.py
let metadataFields = [];
let maxKeywords = null;
let maxKeywordLength = null;
let annotationReleaseMaxLength = null;
let geoIdMaxLength = null;
let deviceRoot = null;   // term saved as the device when the user names one that has no term

// Device suggestions shown in the device search box: lowercased name -> term ID, and term ID -> name
let deviceIdsByLabel = new Map();
let deviceLabelsById = new Map();

// A device term ID on its own, e.g. "OBI:0002630" (or "obi_0002630", as some spreadsheets give it)
const DEVICE_TERM_ID = /^(?:OBI|EFO|COB)[:_]\d{7}$/i;

// Share of genes left without an Ensembl ID at which the gene ID notice becomes a warning (#1420)
const UNMAPPED_GENES_WARNING_SHARE = 0.2;

// Template fields entered through a different visible control than their own (hidden) input
const VISIBLE_CONTROLS = {
    device: 'metadata-device-search',
    device_description: 'metadata-device-search',
};

/* --- Functions and Classes --- */

/**
 * Returns the form element for a metadata template field, e.g. 'contact_name' -> #metadata-contact-name
 *
 * @param {string} fieldName - The template field name.
 * @returns {HTMLElement} The form element.
 */
const metadataElement = (fieldName) => {
    return document.getElementsByName(`metadata-${fieldName.replaceAll('_', '-')}`)[0];
}

/**
 * Returns the control the user sees for a metadata template field, to mark it when it has an error.
 *
 * @param {string} fieldName - The template field name.
 * @returns {HTMLElement} The visible form element.
 */
const visibleMetadataElement = (fieldName) => {
    const controlId = VISIBLE_CONTROLS[fieldName];
    return controlId ? document.getElementById(controlId) : metadataElement(fieldName);
}

/**
 * Returns the form value for a metadata template field. Yes/No fields shown as checkboxes give 'Yes' or 'No'.
 *
 * @param {string} fieldName - The template field name.
 * @returns {string} The field's value.
 */
const getMetadataValue = (fieldName) => {
    const element = metadataElement(fieldName);
    if (element.type === 'checkbox') return element.checked ? 'Yes' : 'No';
    return element.value;
}

/**
 * Sets the form value for a metadata template field. A checkbox is checked for 'Yes' (any case).
 *
 * @param {string} fieldName - The template field name.
 * @param {string} value - The value to set.
 */
const setMetadataValue = (fieldName, value) => {
    const element = metadataElement(fieldName);
    if (element.type === 'checkbox') {
        element.checked = String(value).trim().toLowerCase() === 'yes';
        return;
    }
    element.value = value;
}

/**
 * Returns true if a metadata field is required, given the values currently in the form.
 *
 * @param {Object} field - A field from metadata_fields.json.
 * @returns {boolean}
 */
const isMetadataFieldRequired = (field) => {
    if (field.required) return true;
    if (Object.keys(field.required_unless ?? {}).length) {
        return !Object.entries(field.required_unless).some(([other, unwanted]) => getMetadataValue(other) === unwanted);
    }
    return Object.entries(field.required_if).some(([other, wanted]) => getMetadataValue(other) === wanted);
}

/**
 * Shows the required marker (*) of a field that is only sometimes required, such as the log
 * transformation (not asked for with epigenome datasets), only while the field is required.
 */
const updateConditionalRequiredMarkers = () => {
    for (const field of metadataFields) {
        const isConditional = Object.keys(field.required_if).length || Object.keys(field.required_unless ?? {}).length;
        if (field.required || !isConditional) continue;

        const label = document.querySelector(`label[for="${metadataElement(field.name).id}"]`);
        label?.querySelector('.js-required-marker')?.classList.toggle('is-hidden', !isMetadataFieldRequired(field));
    }
}

/**
 * Loads the metadata template field rules used to validate the metadata form.
 */
const loadMetadataFields = async () => {
    const {data} = await axios.get('./user_templates/metadata_fields.json');
    metadataFields = data.fields;
    maxKeywords = data.max_keywords;
    maxKeywordLength = data.max_keyword_length;
    annotationReleaseMaxLength = data.annotation_release_max_length;
    geoIdMaxLength = data.geo_id_max_length;
    deviceRoot = data.device_root;
    updateConditionalRequiredMarkers();

    // Stop typing past the database column widths (GitHub #1323). Values filled in from a
    // spreadsheet can still be longer, and validateMetadataForm reports those.
    for (const field of metadataFields) {
        const element = metadataElement(field.name);
        if (field.max_length && field.max_length < 65535 && element && 'maxLength' in element) {
            element.maxLength = field.max_length;
        }
    }
}

/**
 * The microarray hybridization protocol is only asked for with microarray datasets.
 */
const toggleMicroarrayFields = () => {
    const isMicroarray = metadataElement('dataset_type').value === 'microarray';
    document.getElementById('metadata-microarray-hybridization-protocol-c').classList.toggle('is-hidden', !isMicroarray);
}

/**
 * Spatial uploads of raw counts are normalized and logged by gEAR (#1407), so the log
 * transformation field explains that when the dataset type is spatial.
 */
const toggleSpatialLogHelp = () => {
    const isSpatial = metadataElement('dataset_type').value === 'spatial';
    document.getElementById('metadata-log-transformation-spatial-help').classList.toggle('is-hidden', !isSpatial);
}

/**
 * Fills the principal investigator suggestions with PI names already in gEAR, so a PI is chosen
 * instead of typed again with a different spelling. Each is shown with its institute, to tell
 * apart PIs who share a name. The field still takes a new name.
 */
const loadPiNameOptions = async () => {
    let piNames = [];
    try {
        const {data} = await axios.post('./cgi/get_pi_name_suggestions.cgi', convertToFormData({
            session_id: getCurrentUser()?.session_id
        }));
        piNames = data.pi_names || [];
    } catch (error) {
        // Suggestions are a convenience; the field works without them
        console.error('Could not load PI names', error);
        return;
    }

    const datalist = document.getElementById('metadata-pi-name-options');
    datalist.replaceChildren(...piNames.map(({name, institute}) => {
        const option = document.createElement('option');
        option.value = name;
        option.label = institute ? `${name} (${institute})` : name;
        return option;
    }));
}

/**
 * Fills the suggestions for the free-text experimental method fields (library construction, RNA
 * extraction, microarray hybridization) with values other gEAR datasets use, most used first, so the
 * same kit or protocol is chosen instead of typed again with a different spelling. The fields still
 * take any text.
 */
const loadMethodOptions = async () => {
    let methods = {};
    try {
        const {data} = await axios.post('./cgi/get_method_suggestions.cgi', convertToFormData({
            session_id: getCurrentUser()?.session_id
        }));
        methods = data.methods || {};
    } catch (error) {
        // Suggestions are a convenience; the fields work without them
        console.error('Could not load experimental method suggestions', error);
        return;
    }

    for (const [fieldName, values] of Object.entries(methods)) {
        const datalist = document.getElementById(`metadata-${fieldName.replaceAll('_', '-')}-options`);
        if (!datalist) continue;
        datalist.replaceChildren(...values.map((value) => {
            const option = document.createElement('option');
            option.value = value;
            return option;
        }));
    }
}

/**
 * Fills the device suggestions once: devices other gEAR datasets use, then EFO's spatial instruments
 * and the OBI devices gEAR data come from. The browser filters them as the user types. Each
 * suggestion reads "name (term ID)".
 */
const loadDeviceOptions = async () => {
    let devices = [];
    try {
        const {data} = await axios.post('./cgi/get_device_suggestions.cgi', convertToFormData({
            session_id: getCurrentUser()?.session_id
        }));
        devices = data.devices || [];
    } catch (error) {
        // Suggestions are a convenience; a typed name is still passed to the curators
        console.error('Could not load device suggestions', error);
        return;
    }

    for (const {id, label} of devices) {
        deviceIdsByLabel.set(label.toLowerCase(), id);
        deviceLabelsById.set(id, label);
    }
    const datalist = document.getElementById('metadata-device-options');
    datalist.replaceChildren(...devices.map(({id, label}) => {
        const option = document.createElement('option');
        option.value = describeDevice(id);
        return option;
    }));

    // A term ID filled in from a spreadsheet before the suggestions arrived can now get its name
    const searchBox = document.getElementById('metadata-device-search');
    if (DEVICE_TERM_ID.test(searchBox.value.trim())) {
        searchBox.value = describeDevice(normalizeDeviceId(searchBox.value));
    }
}

/**
 * "OBI:0002630" -> "Illumina NovaSeq 6000 (OBI:0002630)" if it is one of the suggestions; otherwise
 * the ID as it is.
 *
 * @param {string} termId - A device term ID.
 * @returns {string} The text to show for the device.
 */
const describeDevice = (termId) => {
    const label = deviceLabelsById.get(termId);
    return label && label !== termId ? `${label} (${termId})` : termId;
}

/**
 * "obi_0002630 " -> "OBI:0002630"
 *
 * @param {string} text - A device term ID as typed or given in a spreadsheet.
 * @returns {string} The term ID in its standard form.
 */
const normalizeDeviceId = (text) => text.trim().toUpperCase().replace('_', ':');

/**
 * Sets the submitted device fields from the device search box:
 *  - a chosen suggestion ("Illumina NovaSeq 6000 (OBI:0002630)"), a bare term ID, or the exact name
 *    of a suggestion gives that term
 *  - any other text (a device with no term, or several devices) gives the root term, with the text
 *    in device_description for the curators
 */
const resolveDevice = () => {
    const text = document.getElementById('metadata-device-search').value.trim();
    let device = '';
    let description = '';

    if (text) {
        const termIdText = text.match(/\b(?:OBI|EFO|COB)[:_]\d{7}(?=\)?$)/i)?.[0];
        const termId = termIdText ? normalizeDeviceId(termIdText) : null;
        device = termId || deviceIdsByLabel.get(text.toLowerCase()) || deviceRoot;
        if (!termId && device === deviceRoot) {
            description = text;
        }
    }
    setMetadataValue('device', device);
    setMetadataValue('device_description', description);
}

/**
 * Shows the submitted device fields in the device search box, e.g. after filling in the form from
 * a spreadsheet. A term ID is shown with its name when it is one of the suggestions.
 */
const showDeviceInSearchBox = () => {
    const description = getMetadataValue('device_description');
    const device = getMetadataValue('device').trim();
    let shown = description;
    if (!shown && device) {
        const termId = DEVICE_TERM_ID.test(device) ? normalizeDeviceId(device) : device;
        shown = termId === deviceRoot ? '' : describeDevice(termId);
    }
    document.getElementById('metadata-device-search').value = shown;
}

/**
 * Checks the current processing status of the dataset by making an asynchronous request
 * to the server. Updates the UI elements to reflect the current status, message, and progress.
 * If processing is complete, enables the dataset processing submit button.
 *
 * @async
 * @function checkDatasetProcessingStatus
 * @returns {Promise<void>} Resolves when the status check and UI updates are complete.
 */
const checkDatasetProcessingStatus = async () => {

    const payload = {
        "dataset_format": datasetFormat
    }

    const {data} = await axios.post(
        `./api/import/dataset/${shareUid}/status`,
        payload  // Empty JSON so that it doesn't think it's FormData
    );

    processingStatus = data.status;
    const message = data.message;
    document.getElementById('step-process-dataset-status').textContent = processingStatus.charAt(0).toUpperCase() + processingStatus.slice(1);
    document.getElementById('step-process-dataset-status-message').textContent = message;
    document.getElementById('dataset-processing-progress').value = data.progress;

    // Only enable next button when both dataset processing AND primary analysis are complete
    if (processingStatus === 'complete') {
        document.getElementById('dataset-processing-submit').disabled = false;
    } else if (processingStatus === 'error') {
        document.getElementById('step-process-dataset-status-message').textContent = `Error during processing: ${message}`;
        failStep(document.querySelector('#step-process-dataset .steps-marker'));
    }
    // A failed upload can be replaced with a corrected file, keeping the metadata (#1400)
    document.getElementById('dataset-processing-retry-c').classList.toggle('is-hidden', processingStatus !== 'error');
}

/**
 * Clears a failed upload on the server (keeping its metadata) and returns to the "Upload dataset"
 * step, so the user can upload a corrected file, or the data in another format (#1400).
 *
 * @async
 * @function retryUpload
 * @returns {Promise<void>} Resolves when the upload has been cleared, or the problem shown.
 */
const retryUpload = async () => {
    const button = document.getElementById('dataset-processing-retry');
    button.disabled = true;
    button.classList.add('is-loading');
    try {
        await axios.post(`./api/import/dataset/${shareUid}/reset`);
    } catch (error) {
        const problem = error.response?.data?.problem ?? 'Unknown error occurred';
        createToast(`Could not clear the failed upload: ${problem}`);
        return;
    } finally {
        button.disabled = false;
        button.classList.remove('is-loading');
    }

    resetUploadSteps();
    stepTo('upload-dataset');
}

/**
 * Returns the "Upload dataset" and "Dataset processing" steps to how they look before an upload.
 * The chosen format stays selected, and can be changed.
 */
const resetUploadSteps = () => {
    processingStatus = null;

    document.getElementById('dataset-file-input').value = '';
    document.getElementById('dataset-file-name').textContent = 'No file chosen';
    document.getElementById('dataset-upload-submit').disabled = true;
    document.getElementById('dataset-upload-back').disabled = false;
    document.getElementById('dataset-upload-progress').value = 0;
    document.getElementById('dataset-upload-status-message').textContent = '';
    document.getElementById('dataset-upload-status').classList.add('is-hidden');
    if (datasetFormat) {
        selectDatasetFormat(datasetFormat);
    }

    document.getElementById('step-process-dataset-status').textContent = 'Checking ...';
    document.getElementById('step-process-dataset-status-message').textContent = '';
    document.getElementById('dataset-processing-progress').value = 0;
    document.getElementById('dataset-processing-submit').disabled = true;
    document.getElementById('dataset-processing-retry-c').classList.add('is-hidden');
}

/**
 * Checks the status of the track hub processing.
 *
 * @async
 * @function checkTrackhubStatus
 * @returns {Promise<string>} Resolves to the current status of the track hub processing.
 */
const checkTrackhubStatus = async() => {
    const payload = {
        "dataset_format": datasetFormat
    }

    const {data} = await axios.post(
        `./api/import/dataset/${shareUid}/status`,
        payload  // Empty JSON so that it doesn't think it's FormData
    );

    const {status, progress, completed_tracks, total_tracks, message, track_statuses} = data;


    processingStatus = status
    document.getElementById('step-process-dataset-status').textContent = status.charAt(0).toUpperCase() + status.slice(1);

    // Update status of entire hub
    let statusMessage = `Status: ${status || 'Unknown'}. `;
    if (completed_tracks !== undefined && total_tracks !== undefined) {
        statusMessage += ` (${completed_tracks}/${total_tracks} tracks completed)`;
    }

    document.getElementById('step-process-dataset-status-message').textContent = statusMessage;
    document.getElementById('dataset-processing-progress').value = progress;

    // Update track status badges
    if (trackContainer) {
        updateAllTrackStatusesInProcessStep(trackContainer, track_statuses || {});
    }

    if (status === 'complete') {
        createToast('Track hub processed successfully!', 'is-success');
        document.getElementById('dataset-processing-submit').disabled = false
    } else if (status === 'error') {
        createToast("Track hub processing failed", 'is-danger');
        document.getElementById('step-process-dataset-status-message').textContent = statusMessage;
        failStep(document.querySelector('#step-process-dataset .steps-marker'));
    }

    return status;
}


/**
 * Deletes an upload in progress for a given share and dataset.
 *
 * Sends a POST request to the server to delete the specified upload in progress.
 * On success, reloads the list of uploads in progress. On failure, displays a warning toast.
 *
 * @async
 * @function
 * @param {string} shareUid - The unique identifier for the share.
 * @param {string} datasetId - The unique identifier for the dataset.
 * @returns {Promise<void>} Resolves when the operation is complete.
 */
const deleteUploadInProgress = async (shareUid, datasetId) => {
    const {data} = await axios.post('./cgi/delete_upload_in_progress.cgi', convertToFormData({
        share_uid: shareUid,
        dataset_id: datasetId,
        session_id: getCurrentUser()?.session_id
    }));

    if (data.success) {
        loadUploadsInProgress();
    } else {
        createToast(`Error deleting upload in progress: ${data.message}`, 'is-warning');
    }
}

/**
 * Finalizes the dataset upload process by sending form data to the server,
 * updating UI elements to reflect the status of metadata loading, h5ad migration,
 * and user data migration, and enabling the next step if successful.
 *
 * @async
 * @function finalizeUpload
 * @returns {Promise<void>} Resolves when the upload finalization process is complete.
 */
const finalizeUpload = async () => {

    const payload = {
        dataset_uid: datasetUid,
        share_uid: shareUid,
        session_id: getCurrentUser()?.session_id,
        dataset_format: datasetFormat,
        perform_analysis_migration: performPrimaryAnalysis ? 1 : 0,
        dataset_visibility: document.querySelector('input[name=dataset-visibility]:checked').value
    }

    const data = await apiCallsMixin.finalizeExpressionUpload(payload);

    if (data['metadata_loaded']) {
        document.getElementById('finalize-storing-metadata').classList.remove('mdi-checkbox-blank-outline');
        document.getElementById('finalize-storing-metadata').classList.add('mdi-checkbox-marked');
    } else {
        document.getElementById('finalize-storing-metadata').classList.remove('mdi-checkbox-blank-outline');
        document.getElementById('finalize-storing-metadata').classList.add('mdi-skull-scan');
    }

    if (data['h5ad_migrated']) {
        document.getElementById('finalize-migrating-h5ad').classList.remove('mdi-checkbox-blank-outline');
        document.getElementById('finalize-migrating-h5ad').classList.add('mdi-checkbox-marked');
    } else {
        document.getElementById('finalize-migrating-h5ad').classList.remove('mdi-checkbox-blank-outline');
        document.getElementById('finalize-migrating-h5ad').classList.add('mdi-skull-scan');
    }

    if (data['userdata_migrated']) {
        document.getElementById('finalize-migrating-userdata').classList.remove('mdi-checkbox-blank-outline');
        document.getElementById('finalize-migrating-userdata').classList.add('mdi-checkbox-marked');
    } else {
        document.getElementById('finalize-migrating-userdata').classList.remove('mdi-checkbox-blank-outline');
        document.getElementById('finalize-migrating-userdata').classList.add('mdi-skull-scan');
    }

    if (data['primary_analysis_migrated']) {
        document.getElementById('finalize-migrating-primary-analysis').classList.remove('mdi-checkbox-blank-outline');
        document.getElementById('finalize-migrating-primary-analysis').classList.add('mdi-checkbox-marked');
    } else {
        document.getElementById('finalize-migrating-primary-analysis').classList.remove('mdi-checkbox-blank-outline');
        document.getElementById('finalize-migrating-primary-analysis').classList.add('mdi-skull-scan');
    }

    if (data.success) {
        // Not actually doing anything further with access rights after the initial insert,
        // so can set it as successful here
        document.getElementById('finalize-setting-access').classList.remove('mdi-checkbox-blank-outline');
        document.getElementById('finalize-setting-access').classList.add('mdi-checkbox-marked');
        document.getElementById('dataset-finalize-next-step').disabled = false;
        return;
    }
    const msg = data.message || 'Error finalizing dataset upload';

    console.error(`ERROR: ${msg}`);
    document.getElementById('dataset-finalize-status-message').innerText = msg;
    document.getElementById('dataset-finalize-status-message-c').classList.remove('is-hidden');
}

/**
 * Shows the result of filling in the metadata form from a spreadsheet, with a green check or a red alert icon.
 *
 * @param {string} message - The message to show.
 * @param {boolean} succeeded - Whether the form was filled in.
 */
const showMetadataUploadStatus = (message, succeeded) => {
    const icon = document.getElementById('metadata-upload-status-icon');
    icon.className = `mdi ${succeeded ? 'mdi-check-circle' : 'mdi-alert-circle'}`;
    icon.parentElement.className = `icon ${succeeded ? 'has-text-success-dark' : 'has-text-danger-dark'}`;
    document.getElementById('metadata-upload-status-message').textContent = message;
    document.getElementById('metadata-upload-status').classList.remove('is-hidden');
}

/**
 * Fills the metadata form, then updates what depends on the values: the device search box, and
 * the fields shown for the dataset type.
 *
 * @param {Object} values - Template field name -> value.
 * @param {Object} [options]
 * @param {boolean} [options.skipBlanks=false] - Leave a field as it is when its value is missing or blank.
 *   Otherwise a missing value clears the field.
 */
const fillMetadataForm = (values, {skipBlanks = false} = {}) => {
    for (const field of metadataFields) {
        const value = values[field.name];
        const isBlank = value === undefined || value === null || value === '';
        if (isBlank && skipBlanks) continue;
        setMetadataValue(field.name, isBlank ? '' : value);
    }
    showDeviceInSearchBox();

    // Fire the change listener so spatial gets auto-checked/enabled same as a manual selection
    metadataElement('dataset_type').dispatchEvent(new Event('change'));
}

/**
 * Goes back to the metadata step from the upload step ("Back to metadata", #1400), with the form
 * filled in from the metadata saved for this upload. The saved copy is used even when the form is
 * still filled in, because after "View / resume" in the submissions list the form starts empty.
 * Submitting the form again saves the changes and returns to the upload step.
 */
const backToMetadata = async () => {
    const button = document.getElementById('dataset-upload-back');
    button.classList.add('is-loading');
    try {
        const {data} = await axios.get(`./api/import/dataset/${shareUid}/metadata`);
        fillMetadataForm(data.metadata);
        document.getElementById('metadata-no-pii').checked = data.user_pii_affirmed;
        stepTo('enter-metadata');
    } catch (error) {
        const problem = error.response?.data?.problem || error.message;
        createToast(`Could not load the saved metadata: ${problem}`, 'is-warning');
    } finally {
        button.classList.remove('is-loading');
    }
}

/**
 * Asynchronously populates the metadata form fields with values parsed from an uploaded metadata file.
 * Utilizes the `apiCallsMixin.parseMetadataFile` method to extract metadata from the uploaded file,
 * and fills the corresponding form fields if parsing is successful. Handles both success and error states,
 * updating the UI accordingly (form fields, status messages, and button states).
 *
 * @async
 * @function populateMetadataFormFromFile
 * @returns {Promise<void>} Resolves when the form has been populated or an error message has been displayed.
 */
const populateMetadataFormFromFile = async () => {
    const formData = new FormData(document.getElementById('metadata-upload-form'));
    const data = await apiCallsMixin.parseMetadataFile(formData);
    const button = document.getElementById('metadata-upload-submit');

    // Fill out the form with the data
    if (data.success) {
        const values = Object.fromEntries(
            Object.entries(data.metadata).map(([name, cell]) => [name, cell?.value])
        );
        // Leave fields the spreadsheet doesn't have (or has blank) as they are
        fillMetadataForm(values, {skipBlanks: true});

        showMetadataUploadStatus("Form populated with uploaded metadata", true);
        button.disabled = false;

    } else {
        // Display error message, and clear out the file selected
        showMetadataUploadStatus(data.message, false);
        document.getElementById('metadata-file-name').textContent = 'No file selected';
    }

    // change spinner back to submit button
    button.classList.remove('is-loading');
}

/**
 * Asynchronously populates hub and track containers from a track hub URL or file.
 *
 * Retrieves hub configuration and track definitions from a provided UCSC-format track hub URL or file,
 * validates that the selected assembly exists in the hub, and populates Track objects for each
 * discovered track. Handles both single-file hub mode (tracks defined in hub.txt) and multi-file
 * mode (tracks defined in separate trackDb.txt file referenced from genomes.txt).
 *
 * For file-based hubs, tracks are only prepopulated if useOneFile="on" and track bigDataUrl values are URLs.
 * Local file references in file-based hubs require manual user configuration.
 *
 * @async
 * @function populateHubAndTracks
 * @param {HubContainer} hubContainer - Container object for managing hub metadata and configuration.
 * @param {TrackContainer} trackContainer - Container object for managing track definitions.
 * @returns {Promise<void>} Resolves when hub and track data have been populated or early-returned
 *                          on validation/initialization failure. Errors are logged as warnings and
 *                          displayed as warning toasts (non-fatal).
 *
 * @description
 * Execution flow:
 * 1. Validates that an assembly was previously selected via DOM element 'trackhub-assembly-select'.
 * 2. Retrieves hub URL/file and assembly value from DOM inputs.
 * 3. Returns early if neither hub URL nor file is provided.
 * 4. Parses hub source (file or URL) to populate hub metadata.
 * 5. For URL-based hubs: Checks hub mode and parses tracks accordingly (oneFile or trackDb.txt).
 * 6. For file-based hubs: Only parses tracks if oneFile mode AND tracks have URL-based bigDataUrl values.
 * 7. Displays warning toasts for any parsing errors encountered.
 *
 * @see {@link HubContainer#parseHubFile}
 * @see {@link HubContainer#parseHubUrl}
 * @see {@link HubContainer#retrieveTrackDbPath}
 * @see {@link TrackContainer#parseHubTracks}
 * @see {@link TrackContainer#parseTrackDbUrl}
 */
const populateHubAndTracks = async (hubContainer, trackContainer) => {
    // If an assembly genome was selected in the previous step, set it as the default for the hub
    const assemblySelect = document.getElementById('trackhub-assembly-select');
    if (!assemblySelect) {
        // If assembly wasn't provided, then hub URL wasn't provided either.
        return;
    }

    // If a hub.txt file was previously provided
    // 1) populate the Hub object with its contents
    // 2) Ensure the selected assembly exists in the hub, otherwise add a warning and leave tracks empty
    // 3) If trackDb files exist, parse them for the parameters we need and create Track objects for each track found.

    const hubUrl = document.getElementById("trackhub-url-input").value
    const fileInput = document.getElementById("trackhub-file-input");
    const assembly = assemblySelect.value;

    // Don't bother if no URL or file provided.
    if (!hubUrl && !fileInput.files.length) {
        return;
    }

    try {

        const isFileSource = fileInput.files.length > 0;
        const file = isFileSource ? fileInput.files[0] : null;

        // Parse hub from file or URL
        if (isFileSource) {
            await hubContainer.parseHubFile(file, assembly);
        } else {
            await hubContainer.parseHubUrl(hubUrl, assembly);
        }

        // Attempt to populate tracks based on hub mode and source
        await populateTracks(hubContainer, trackContainer, isFileSource, hubUrl);

    } catch (error) {
        console.warn(error);
        createToast(`Error parsing track hub URL... initializing empty form.`, 'is-warning');
        return;
    }
}

/**
 * Helper function to populate tracks based on hub configuration and source type.
 * For URL sources: fetches tracks from hub.txt (oneFile) or trackDb.txt.
 * For file sources: only populates tracks if oneFile mode is enabled and bigDataUrl values are URLs; otherwise, shows warnings about local file references and manual configuration.
 *
 * @async
 * @private
 * @param {HubContainer} hubContainer - The hub container with parsed hub metadata.
 * @param {TrackContainer} trackContainer - The track container to populate.
 * @param {boolean} isFileSource - Whether the hub came from a file upload.
 * @returns {Promise<void>}
 */
const populateTracks = async (hubContainer, trackContainer, isFileSource, hubUrl=null) => {
    const hubContent = hubContainer.hubContent

    // If oneFile mode, tracks should be defined in the hub.txt file, so attempt to parse them directly from the hub content (regardless of source)
    if (hubContainer.oneFileMode) {
        try {
            await trackContainer.parseHubTracksFromContent(hubContent);
        } catch (error) {
            console.warn(error);
            createToast(`Error parsing hub "oneFile" tracks... cannot populate tracks.`, 'is-warning');
        }
        return;
    }

    // If not oneFile mode, then we need to retrieve and parse the trackDb.txt file to get track information.
    // For file-based hubs, this is not possible because we cannot resolve local file references, so we return early with a warning.
    if (isFileSource) {
        createToast(`Hub is in file-based multi-file mode, which cannot be prepopulated. Please configure tracks manually, or try again using useOneFile mode in the hub.txt file.`, 'is-warning');
        return;
    }

    if (!hubUrl) {
        createToast(`Hub URL is required to retrieve trackDb.txt information for non-oneFile hubs.`, 'is-warning');
        return;
    }

    // Find the trackDb file in genomes.txt and parse it
    try {
        await hubContainer.retrieveTrackDbPath(hubUrl);
    } catch (error) {
        console.warn(error);
        createToast(`Error retrieving trackDb.txt path from genomes.txt in hub URL... cannot populate tracks.`, 'is-warning');
        return;
    }

    try {
        await trackContainer.parseTrackDbUrl(hubContainer.getTrackDbUrl());
    } catch (error) {
        console.warn(error);
        createToast(`Error parsing trackDb.txt... cannot populate tracks.`, 'is-warning');
    }
};

/**
 * Asynchronously fetches GEO metadata based on the user-provided GEO ID and populates
 * corresponding form fields with the retrieved data. If no data is found, displays a status message.
 * Also manages the loading state of the GEO lookup button.
 *
 * @async
 * @function getGeoData
 * @returns {Promise<void>} Resolves when the GEO data has been fetched and the form updated.
 */
const getGeoData = async () => {
    // Accept 'GEO:GSEnnnn' or a bare 'GSEnnnn'
    const geoId = metadataElement('repository_accession').value.trim().replace(/^GEO:\s*/i, '');
    const geoData = await apiCallsMixin.fetchGeoData(geoId);

    if (Object.keys(geoData).length === 0) {
        document.getElementById('metadata-geo-lookup-status').classList.remove('is-hidden');
    } else {
        document.getElementById('metadata-geo-lookup-status').classList.add('is-hidden');
        metadataElement('repository_accession').value = `GEO:${geoId}`;

        const geoValues = {
            contact_name: geoData.contact_name,
            contact_email: geoData.contact_email,
            contact_institute: geoData.contact_institute,
            sample_taxid: geoData.taxid_ch1 ? `NCBI:txid${geoData.taxid_ch1}` : null,
            pubmed_id: geoData.pubmed_id ? `PMID:${geoData.pubmed_id}` : null
        };
        for (const [fieldName, value] of Object.entries(geoValues)) {
            if (value) metadataElement(fieldName).value = value;
        }
    }

    const button = document.getElementById('metadata-geo-lookup');
    button.disabled = false;
    button.classList.remove('is-loading');
}

const updateConfigureTrackHubButtonState = (urlInput, fileInput, assemblySelect) => {
    const submitButton = document.getElementById('configure-trackhub-submit');
    const statusMessage = document.getElementById('trackhub-upload-status-message');
    const statusContainer = document.getElementById('trackhub-upload-status');

    // If neither URL nor file is provided, enable the submit button and hide the status message
    if (!urlInput.value && !fileInput.value) {
        submitButton.disabled = false;
        statusContainer.classList.add('is-hidden');
        return
    }

    // If both URL and file are provided, show an error message
    if (urlInput.value && fileInput.value) {
        statusMessage.textContent = 'Please provide either a URL or a file, not both.';
        statusContainer.classList.remove('is-hidden');
        submitButton.disabled = true;
        return;
    }

    // Disable the submit button by default
    submitButton.disabled = true;

    if (!assemblySelect.value) {
        // If no assembly is selected, show an error message
        statusMessage.textContent = 'Please select an assembly.';
        statusContainer.classList.remove('is-hidden');
        return;
    }

    // url should be in HTTP or HTTPS format and have no spaces (basic validation)
    if (urlInput.value) {
        const isUrl = urlInput.value.startsWith("http://") || urlInput.value.startsWith("https://");
        if (isUrl && !urlInput.value.includes(' ')) {
            // Valid URL, enable the submit button and hide the status message
            submitButton.disabled = false;
            statusContainer.classList.add('is-hidden');
        } else {
            // Invalid URL, show an error message
            statusMessage.textContent = 'Please enter a valid HTTP or HTTPS URL.';
            statusContainer.classList.remove('is-hidden');
        }
    } else {
        // If a file is provided, enable the submit button and hide the status message
        submitButton.disabled = false;
        statusContainer.classList.add('is-hidden');
    }
}

/**
 * Fetches the content of an HTML file from the specified URL.
 *
 * @param {string} url - The URL of the HTML file to fetch.
 * @returns {Promise<string>} - A promise that resolves with the content of the HTML file as a string.
 */
const includeHtml = async (url) => {
    const preResponse = await fetch(url, {cache: "reload"});
    return await preResponse.text();
}

/**
 * Navigates to a specific step in the dataset upload process, updating the UI to reflect the current step.
 * Updates the stepper (with the shared stepper-fxns.js helpers), manages step content visibility,
 * and triggers dataset processing status checks when appropriate.
 *
 * @param {string} step - The label of the step to navigate to. Must be one of:
 *   'enter-metadata', 'upload-dataset', 'process-dataset', 'post-process-dataset', 'finalize-dataset', 'curate-dataset'.
 */
const stepTo = (step) => {
    // Steps before this one show as done, this one as active, and later ones as not reached yet
    const stepMarkers = Array.from(document.querySelectorAll('#step-graphic-c .steps-marker'));
    goToStep(stepMarkers, document.querySelector(`#step-${step} .steps-marker`));

    // Render the post-processing options if we're on that step, as if the person had clicked "submit".
    if (step === "post-process-dataset") {
        renderPostProcessingOptions();
    }

    // Some steps require polling for status, so set that up if we're on one of those steps.
    //  Stop any earlier poller first, e.g. from a processing run that was retried (#1400).
    clearInterval(processingStatusTimer);
    processingStatusTimer = null;
    let pollingFn = null;
    if (step === 'process-dataset') {
        pollingFn = datasetFormat === 'gosling' ? checkTrackhubStatus : checkDatasetProcessingStatus;

        // For Gosling, render track status list once on entry (works for both new and resumed uploads)
        // TODO: this will never execute when resuming.  Need to revise.
        if (datasetFormat === 'gosling' && trackContainer) {
            renderTrackStatusList(trackContainer);
        }

    }

    if (pollingFn) {
        // Check the status immediately (to establish the initial UI state), then set an interval to keep doing it.
        pollingFn();

        processingStatusTimer = setInterval(() => {
            if (processingStatus !== 'complete' && processingStatus !== 'error') {
                pollingFn();
            }
        }, processingStatusCheckInterval * 1000);
    }

    // Inactivate all step contents, then display the one we want
    document.querySelectorAll('.step-c').forEach((item) => {
        item.classList.add('is-hidden');
    });

    document.getElementById(`step-${step}-c`).classList.remove('is-hidden');

    // Scroll to the top of the page
    window.scrollTo(0, 0);
}

/**
 * Loads the list of uploads currently in progress for the current user and updates the UI accordingly.
 *
 * - Fetches uploads in progress from the server using the user's session ID.
 * - Populates the submissions-in-progress table with the retrieved uploads.
 * - Adds event listeners to handle resuming or deleting uploads.
 * - Shows or hides relevant UI sections based on whether uploads are present.
 * - Displays a warning toast if an error occurs during the fetch.
 *
 * @async
 * @function loadUploadsInProgress
 * @returns {Promise<void>} Resolves when the uploads in progress have been loaded and the UI updated.
 */
const loadUploadsInProgress = async () => {
    const {data} = await axios.post('./cgi/get_uploads_in_progress.cgi', convertToFormData({
        session_id: getCurrentUser()?.session_id
    }));

    if (data.success) {
        const tableBody = document.getElementById('submissions-in-progress-table-tbody');

        if (data.uploads.length > 0) {
            const template = document.getElementById('submission-history-row');
            tableBody.innerHTML = '';

            for (const upload of data.uploads) {
                const clone = template.content.cloneNode(true);
                clone.querySelector('tr').dataset.shareId = upload.share_id;
                clone.querySelector('tr').dataset.datasetId = upload.dataset_id;
                clone.querySelector('tr').dataset.loadStep = upload.load_step;
                clone.querySelector('tr').dataset.performPrimaryAnalysis = upload.perform_primary_analysis; // true/false assigned as string
                clone.querySelector('tr').dataset.datasetFormat = upload.dataset_format;

                clone.querySelector('.submission-share-id').textContent = upload.share_id;
                clone.querySelector('.submission-status').textContent = upload.status;
                clone.querySelector('.submission-title').textContent = upload.title;
                clone.querySelector('.submission-dataset-type').textContent = upload.dataset_type == "gosling" ? "epigenome" : upload.dataset_type;
                tableBody.appendChild(clone);
            };

            // Add click listeners for submissions-in-progress-table-tbody rows we just added
            // First, the resume button
            for (const row of document.querySelectorAll('.submission-history-row .submission-resume')) {
                row.addEventListener('click', (event) => {
                    const row = event.target.closest('tr');

                    shareUid = row.dataset.shareId;
                    const step = row.dataset.loadStep;

                    if (row.dataset.datasetId) {
                        datasetUid = row.dataset.datasetId;
                    }

                    performPrimaryAnalysis = row.dataset.performPrimaryAnalysis;
                    if (performPrimaryAnalysis) {
                        document.getElementById('finalize-migrating-primary-analysis-li').classList.add("is-hidden");
                    }

                    datasetFormat = row.dataset.datasetFormat;
                    // processingStatus will be updated in initial polling again

                    adjustUIForGosling()

                    // Do we want to dynamically load the next step or page refresh for it?
                    //  If dynamic we have to reset all the forms.
                    stepTo(step);

                    document.getElementById('submissions-in-progress').classList.add('is-hidden');
                    document.getElementById('submission-c').classList.remove('is-hidden');
                });
            };

            // Now the delete button
            for (const row of document.querySelectorAll('.submission-history-row .submission-delete')) {
                row.addEventListener('click', (event) => {
                    // reset row to be the parent tr element
                    const row = event.target.closest('tr');

                    shareUid = row.dataset.shareId;
                    const dataset_id = row.dataset.datasetId;
                    deleteUploadInProgress(shareUid, dataset_id);
                });
            };

            document.getElementById('submissions-in-progress').classList.remove('is-hidden');
        } else {
            // remove the last row of the table and hide the submissions in progress section
            tableBody.innerHTML = '';
            document.getElementById('submissions-in-progress').classList.add('is-hidden');

            document.getElementById('submission-c').classList.remove('is-hidden');
        }

    } else {
        createToast(`Error loading uploads in progress: ${data.message}`, 'is-warning');
    }
}

/**
 * Converts a field name by removing the 'metadata-' prefix, replacing hyphens with spaces,
 * and capitalizing the first letter.
 *
 * @param {string} field - The field name to prettify.
 * @returns {string} The prettified field name.
 */
const prettifyMetadataFieldName = (field) => {
    field = field.replace('metadata-', '');
    field = field.replaceAll('-', ' ');
    return field.charAt(0).toUpperCase() + field.slice(1);
}

/**
 * Lists metadata form errors next to the submit button.
 *
 * @param {Object} erroredFields - Form element names mapped to error messages.
 */
const showMetadataFormErrors = (erroredFields) => {
    const erroredFieldsUl = document.getElementById('errored-field-list');
    erroredFieldsUl.innerHTML = '';

    // iterate over the errored fields and display them
    for (const field in erroredFields) {
        const fieldLabel = prettifyMetadataFieldName(field);
        const fieldMsg = erroredFields[field];

        const li = document.createElement('li');
        li.textContent = `${fieldLabel}: ${fieldMsg}`;
        erroredFieldsUl.appendChild(li);
    };

    document.getElementById('errored-field-list-c').classList.remove('is-hidden');
}

/**
 * Asynchronously collects metadata from form fields, sends it to the server for storage,
 * and updates the UI based on the server response.
 *
 * Sends a POST request with dataset metadata to the backend CGI script.
 * On success, advances the UI to the next step and scrolls to the top of the page.
 * On failure, displays an error toast notification.
 *
 * @async
 * @function storeMetadata
 * @returns {Promise<void>} Resolves when the operation is complete.
 */
const storeMetadata = async () => {
    resolveDevice();
    const payload = {
        dataset_uid: datasetUid,
        share_uid: shareUid,
        session_id: getCurrentUser()?.session_id,
        user_pii_affirmed: document.getElementsByName('metadata-no-pii')[0].checked ? 1 : 0
    };
    for (const field of metadataFields) {
        payload[field.name] = getMetadataValue(field.name);
    }

    const {data} = await axios.post('./cgi/store_expression_metadata.cgi', convertToFormData(payload));

    if (data.success) {
        // Things the gEAR team will follow up on, like a reference annotation that isn't loaded yet
        for (const message of Object.values(data.warnings || {})) {
            createToast(message, 'is-warning', true);
        }

        stepTo('upload-dataset');

        // Scroll to the top of the page
        window.scrollTo(0, 0);

    } else if (data.errors && Object.keys(data.errors).length) {
        const erroredFields = {};
        for (const [fieldName, message] of Object.entries(data.errors)) {
            visibleMetadataElement(fieldName)?.classList.add('is-danger');
            erroredFields[`metadata-${fieldName.replaceAll('_', '-')}`] = message;
        }
        showMetadataFormErrors(erroredFields);
    } else {
        // Show error with a toast
        createToast(`Error saving metadata: ${data.error || data.message || 'unknown error'}`, 'is-warning');
    }
}

/**
 * Asynchronously builds and populates the trackhub interface for Gosling dataset uploads.
 *
 * Fetches HTML templates for hub and track sections, initializes Hub and Track container objects,
 * populates them with data from a provided trackhub URL, and navigates the UI to the build-trackhub step.
 *
 * The function performs the following operations:
 * 1. Loads HTML template for the hub section and injects it into the DOM
 * 2. Loads HTML template for the track section and injects it into the DOM
 * 3. Creates new HubContainer and TrackContainer instances to manage hub and track data
 * 4. Parses hub configuration and track definitions from the provided trackhub URL
 * 5. Advances the UI stepper to the build-trackhub step
 *
 * @async
 * @function buildTrackhub
 * @returns {Promise<void>} Resolves when the trackhub interface has been fully populated and the UI step has been updated.
 *
 * @description
 * This function is called when a user selects the Gosling format and provides a trackhub URL.
 * It assumes the presence of DOM elements with IDs 'hub-section' and 'track-section'.
 * Error handling is performed by `populateHubAndTracks()`, which displays warning toasts if parsing fails.
 *
 * @see {@link populateHubAndTracks} for details on hub/track population and error handling
 * @see {@link stepTo} for navigation logic
 */
const buildTrackhub = async () => {
    const hubSection = document.getElementById("hub-section")
    hubSection.innerHTML = await includeHtml("../include/trackhub/hub.html");
    const trackSection = document.getElementById("track-section")
    trackSection.innerHTML = await includeHtml("../include/trackhub/track.html");

    // Manipulates the contents in the section inner HTML and also creates new Hub and Track objects.
    hubContainer = new HubContainer();
    trackContainer = new TrackContainer();
    hubContainer.setTrackContainer(trackContainer);
    trackContainer.setHubContainer(hubContainer);

    await populateHubAndTracks(hubContainer, trackContainer);

    // Register a listener to enable "Build track hub" button if there is at least 1 track with a data file provided
    trackContainer.registerTrackDataFileListener(() => {
        const submitButton = document.getElementById('build-trackhub-submit');
        submitButton.disabled = trackContainer.hasAtLeastOneTrackWithDataFile() ? false : true;
    });

    stepTo("build-trackhub");
}

/**
 * Shows a message below the "Upload dataset" button. The progress bar is shown while the file is
 * uploading and once it has finished, but not with error messages. The icon reflects the state
 * (rather than reusing the "i" icon used for tooltips).
 *
 * @param {string} message - The message to show.
 * @param {'uploading'|'success'|'error'} state - What the message is about.
 */
const showDatasetUploadStatus = (message, state) => {
    const icons = {uploading: 'mdi-progress-upload', success: 'mdi-check-circle', error: 'mdi-alert-circle'};
    const colors = {uploading: '', success: 'has-text-success-dark', error: 'has-text-danger-dark'};

    const icon = document.getElementById('dataset-upload-status-icon');
    icon.className = `mdi ${icons[state]}`;
    icon.parentElement.className = `icon ${colors[state]}`.trim();

    document.getElementById('dataset-upload-status-message').textContent = message;
    document.getElementById('dataset-upload-progress-c').classList.toggle('is-hidden', state === 'error');
    document.getElementById('dataset-upload-status').classList.remove('is-hidden');
}

/**
 * Hides the message and progress bar below the "Upload dataset" button.
 */
const hideDatasetUploadStatus = () => {
    document.getElementById('dataset-upload-status').classList.add('is-hidden');
}

/**
 * Handles uploading a dataset file to the server using XMLHttpRequest.
 * Collects form data including dataset identifiers, user session, format, and file input,
 * then sends it to the backend endpoint. Updates the UI to reflect upload progress,
 * handles server response, and initiates dataset processing upon successful upload.
 *
 * Side Effects:
 * - Updates progress bar and status messages in the DOM.
 * - Disables/enables submit button and toggles loading/status classes.
 * - Calls `processDataset()` and advances UI steps on success.
 *
 * Dependencies:
 * - Assumes existence of global variables: `datasetUid`, `shareUid`, `datasetFormat`.
 * - Requires DOM elements with IDs: 'dataset-file-input', 'dataset-upload-progress',
 *   'dataset-upload-status-message', 'dataset-upload-submit', 'dataset-upload-status'.
 * - Requires functions: `getCurrentUser()`, `processDataset()`, `stepTo()`.
 * @async
 * @function uploadDataset
 * @returns {Promise<void>} Resolves when the upload process is complete.
 */
const uploadDataset = () => {
    const datasetFile = document.getElementById('dataset-file-input').files[0];

    const formData = new FormData();
    formData.append('share_uid', shareUid);
    formData.append('session_id', getCurrentUser()?.session_id);
    formData.append('dataset_format', datasetFormat);
    if (spatialFormat) {
        formData.append('spatial_format', spatialFormat);
    }
    // Lets the server confirm the whole file arrived (a dropped connection can otherwise
    // leave a silently-truncated file on the server with no error surfaced).
    formData.append('expected_size', datasetFile.size);
    formData.append('dataset_file', datasetFile);

    const xhr = new XMLHttpRequest();
    xhr.open('POST', './cgi/store_expression_dataset.cgi', true);

    xhr.upload.onprogress = (event) => {
        if (event.lengthComputable) {
            const percentComplete = (event.loaded / event.total) * 100;
            document.getElementById('dataset-upload-progress').value = percentComplete;
        }
    };

    xhr.onload = () => {
        const response = JSON.parse(xhr.responseText);

        document.getElementById('dataset-upload-submit').classList.remove('is-loading');

        if (response.success) {
            showDatasetUploadStatus('Dataset uploaded successfully. Processing beginning momentarily ...', 'success');

            processDataset();

            // Wait a few seconds, then move to the next step. The process script
            // (called above) will run for a long time and be monitored separately
            setTimeout(() => {
                stepTo('process-dataset');
            }, 3000);
            return;

        }
        showDatasetUploadStatus(response.message, 'error');
        document.getElementById('dataset-upload-submit').disabled = false;
        document.getElementById('dataset-upload-back').disabled = false;
    };

    xhr.onerror = () => {
        document.getElementById('dataset-upload-submit').classList.remove('is-loading');
        document.getElementById('dataset-upload-submit').disabled = false;
        document.getElementById('dataset-upload-back').disabled = false;
        showDatasetUploadStatus('The upload was interrupted. Please check your connection and try again.', 'error');
    };

    document.getElementById('dataset-upload-progress').value = 0;
    // The metadata can't be changed while its file is on the way
    document.getElementById('dataset-upload-back').disabled = true;
    showDatasetUploadStatus(`Uploading ${datasetFile.name} ...`, 'uploading');
    xhr.send(formData);
}

/**
 * Processes the uploaded dataset by sending form data to the server.
 * Appends share UID, dataset format, and current user session ID to the form data,
 * then sends a POST request to the server endpoint for processing.
 * Handles the server response, but relies on external status checking for further actions.
 *
 * @async
 * @function
 * @returns {Promise<void>} Resolves when the request is complete.
 */
const processDataset = async () => {
    const formData = new FormData();
    formData.append('share_uid', shareUid);
    formData.append('dataset_format', datasetFormat);
    if (spatialFormat) {
        formData.append('spatial_format', spatialFormat);
    }
    formData.append('session_id', getCurrentUser()?.session_id);

    try {
        const response = await fetch('./cgi/process_uploaded_expression_dataset.cgi', {
            method: 'POST',
            body: formData,
        });
        const data = await response.json();

        if (data.success) {
            // Nothing really to do here since status checking happens elsewhere
        }
    } catch (error) {
        // axios throws on non-2xx status codes
        const message = error.response?.data?.message ?? 'Unknown error occurred';
        console.error(`Error ${error.response?.status}: ${message}`);
        createToast('Error processing dataset');
    }
}

// Catch-all for any post-processing steps that need to be done before finalizing the dataset.
const renderPostProcessingOptions = async() => {

    // One request returns the results for every review substep
    const data = await fetchPostProcessingReview();

    // doSomething should be true if any "doSomething" substeps are true.
    // The primary variable picker goes after the ambiguous columns, since it reads their selects.
    const doSomething = data
        ? [renderGeneMappingNotice(data), renderAmbiguousObsColumns(data), renderSampleMetadataReview(data), renderPrimaryVariablePicker(data)].some(Boolean)
        : false;

    if (!doSomething) {
        stepTo("finalize-dataset");
        return;
    }
}

/**
 * Fetches what the processor wrote to metadata.json for the post-processing review: ambiguous
 * obs columns, sample metadata warnings, ontology terms and how genes were matched to Ensembl IDs.
 * Returns null on failure.
 *
 * @returns {Promise<Object|null>} The get_ambiguous_obs_columns.cgi response.
 */
const fetchPostProcessingReview = async () => {
    const formData = new FormData();
    formData.append('share_uid', shareUid);
    formData.append('session_id', getCurrentUser()?.session_id);

    try {
        const response = await fetch('./cgi/get_ambiguous_obs_columns.cgi', {
            method: 'POST',
            body: formData,
        });
        const data = await response.json();
        if (!data?.success) {
            throw new Error(data?.message || 'Unknown error');
        }
        return data;
    } catch (error) {
        console.error(error);
        createToast('Error processing dataset');
        return null;
    }
}

/**
 * Shows how processing matched the dataset's genes to Ensembl IDs, when the file didn't already
 * use them as its gene index (#1420): the Ensembl ID column used, or for gene symbols the Ensembl
 * release used and how many genes matched. It becomes a warning when many genes have no match.
 * Returns true if there is something to show.
 *
 * @param {Object} data - The get_ambiguous_obs_columns.cgi response.
 * @returns {boolean}
 */
const renderGeneMappingNotice = (data) => {
    const mapping = data.gene_mapping;
    const container = document.getElementById('gene-mapping-review-c');
    if (!mapping) {
        container.classList.add('is-hidden');
        return false;
    }

    const count = (n) => Number(n).toLocaleString();
    let summary;
    let unmapped = 0;
    if (mapping.method === 'ensembl_column') {
        summary = `Your genes were identified by the Ensembl IDs in the "${mapping.column}" column.`;
    } else {
        unmapped = mapping.unmapped;
        const source = mapping.ensembl_release
            ? `Ensembl release ${mapping.ensembl_release}`
            : 'MyGene.info, since gEAR has no Ensembl annotations matching them';
        const parts = [
            `Your genes are listed by symbol, so they were matched to Ensembl IDs using ${source}.`,
            `${count(mapping.genes - unmapped)} of ${count(mapping.genes)} genes matched`,
        ];
        if (mapping.ensembl_release && mapping.mapped_by_mygene) {
            parts[1] += ` (${count(mapping.mapped_by_mygene)} of them through MyGene.info)`;
        }
        parts[1] += unmapped ? `; ${count(unmapped)} had no match.` : '.';
        summary = parts.join(' ');
    }

    const warn = mapping.genes > 0 && unmapped / mapping.genes >= UNMAPPED_GENES_WARNING_SHARE;
    // textContent, so the column name from the uploaded file is never treated as HTML
    document.getElementById('gene-mapping-summary').textContent = summary;
    document.getElementById('gene-mapping-unmapped').classList.toggle('is-hidden', !unmapped);
    document.getElementById('gene-mapping-advice').classList.toggle('is-hidden', !warn);
    const notice = document.getElementById('gene-mapping-notice');
    notice.classList.toggle('is-info', !warn);
    notice.classList.toggle('is-warning', warn);
    container.classList.remove('is-hidden');
    return true;
}

/**
 * Shows the ontology terms found in the sample metadata and any warnings about it (missing
 * recommended columns, unknown terms). Returns true if there is something to show.
 *
 * @param {Object} data - The get_ambiguous_obs_columns.cgi response.
 * @returns {boolean}
 */
const renderSampleMetadataReview = (data) => {
    const warnings = data.sample_metadata_warnings || [];
    const terms = data.ontology_terms || {};

    const summaryParts = [];
    if (terms.tissue_type?.length) summaryParts.push(`${terms.tissue_type.length} tissue term(s)`);
    if (terms.cell_type?.length) summaryParts.push(`${terms.cell_type.length} cell type term(s)`);
    document.getElementById('sample-metadata-terms-summary').textContent = summaryParts.length
        ? `Found ${summaryParts.join(' and ')}. Their names were added to your observations, and the dataset will be searchable by them.`
        : 'No tissue or cell type ontology terms were found in your observations.';

    const warningsList = document.getElementById('sample-metadata-warnings');
    warningsList.innerHTML = '';
    for (const warning of warnings) {
        const li = document.createElement('li');
        // Column names are wrapped in backticks (see gear.ontology); show them in bold.
        // Built with text nodes, so nothing in the message is treated as HTML.
        warning.split('`').forEach((part, i) => {
            if (!part) return;
            if (i % 2) {
                const strong = document.createElement('strong');
                strong.textContent = part;
                li.appendChild(strong);
            } else {
                li.appendChild(document.createTextNode(part));
            }
        });
        warningsList.appendChild(li);
    }
    document.getElementById('sample-metadata-warnings-c').classList.toggle('is-hidden', !warnings.length);

    const doSomething = warnings.length > 0;
    document.getElementById('sample-metadata-review-c').classList.toggle('is-hidden', !doSomething);
    return doSomething;
}

/**
 * Shows the obs columns that may have the wrong data type, with a choice for each.
 * Returns true if there is something for the user to review.
 *
 * @param {Object} data - The get_ambiguous_obs_columns.cgi response.
 * @returns {boolean}
 */
const renderAmbiguousObsColumns = (data) => {
    // If the dataset has already been reviewed or has nothing questionable, we can skip this step
    const doSomething = !data.reviewed;

    if (!doSomething) {
        document.getElementById("ambiguous-cols-dtypes-c").classList.add("is-hidden");
        return doSomething;
    }

    // Render the ambiguous columns for user review
    const ambiguousColumns = data.questionable_columns;
    if (!ambiguousColumns) {
        console.error('No ambiguous columns found');
        createToast('Error processing dataset');
        return false;
    }

    /* Example key
            Keyed by column name, e.g.:
        {
          "replicate": {
              "current_dtype": "int64",
              "n_unique": 3,
              "sample_values": [1, 2, 3],
              "suggested_type": "categorical",
          }
        }
    */

    document.getElementById("ambiguous-cols-dtypes-c").classList.remove("is-hidden");

    const reviewContainer = document.getElementById('ambiguous-cols-review-c');
    reviewContainer.innerHTML = '';

    // Column names and values come from the user's file, so the boxes are built without innerHTML
    const textElement = (tag, text, className = '') => {
        const el = document.createElement(tag);
        el.textContent = text;
        if (className) el.className = className;
        return el;
    };

    for (const [colName, colInfo] of Object.entries(ambiguousColumns)) {
        const colDiv = document.createElement('div');
        colDiv.className = 'box mb-4 column is-4';

        const suggested = document.createElement('p');
        suggested.className = 'mb-2';
        suggested.append(textElement('strong', 'Suggested data type:'), ` ${colInfo.suggested_type}`);

        // The column name is read back from data-column (see ambiguousColumnName)
        const select = document.createElement('select');
        select.dataset.column = colName;
        select.dataset.nUnique = colInfo.n_unique;
        for (const [value, label] of [['categorical', 'Categorical'], ['continuous', 'Continuous']]) {
            const option = textElement('option', label);
            option.value = value;
            option.selected = colInfo.suggested_type === value;
            select.appendChild(option);
        }
        const selectWrapper = document.createElement('div');
        selectWrapper.className = 'select';
        selectWrapper.appendChild(select);
        const control = document.createElement('div');
        control.className = 'control';
        control.appendChild(selectWrapper);
        const field = document.createElement('div');
        field.className = 'field';
        field.appendChild(control);

        colDiv.append(
            textElement('h5', `Column: ${colName}`, 'subtitle is-5'),
            textElement('p', `Current data type: ${colInfo.current_dtype}`),
            textElement('p', `Number of unique values: ${colInfo.n_unique}`),
            textElement('p', `Sample values: ${colInfo.sample_values.join(', ')}`),
            document.createElement('br'),
            suggested,
            field,
        );
        reviewContainer.appendChild(colDiv);
    }

    return doSomething;
}

/**
 * Returns the obs column name an ambiguous-column type select is for.
 *
 * @param {HTMLSelectElement} select - A select in #ambiguous-cols-review-c.
 * @returns {string}
 */
const ambiguousColumnName = (select) => select.dataset.column;

// Primary variable candidates from the last review response (#435), keyed by column name
let primaryVariableCandidates = {};
let primaryVariableReviewed = false;
// The most values a primary variable can have (gear.utils.obs.MAX_CATEGORIES)
let primaryVariableMaxValues = Infinity;

/**
 * Shows a choice of the column the dataset is mainly about (its primary variable), used to build
 * default displays. Offers the categorical columns the processor found, plus any ambiguous columns
 * the user marks categorical. Returns true if there is something to choose from.
 *
 * @param {Object} data - The get_ambiguous_obs_columns.cgi response.
 * @returns {boolean}
 */
const renderPrimaryVariablePicker = (data) => {
    // Nothing to offer once the choice has been saved (e.g. the user came back to this upload)
    primaryVariableReviewed = Boolean(data.primary_variable_reviewed);
    primaryVariableCandidates = data.primary_variable_candidates || {};
    primaryVariableMaxValues = data.primary_variable_max_values ?? Infinity;
    document.getElementById('primary-variable-select').value = '';
    return refreshPrimaryVariableOptions();
}

/**
 * Rebuilds the primary variable options from the candidates and the ambiguous columns currently
 * marked categorical, keeping the current choice if it is still offered. Hides the picker when
 * there is nothing to offer. Returns true if the picker is shown.
 *
 * @returns {boolean}
 */
const refreshPrimaryVariableOptions = () => {
    const container = document.getElementById('primary-variable-c');
    const select = document.getElementById('primary-variable-select');
    const current = select.value;

    const columns = primaryVariableReviewed ? []
        : Object.entries(primaryVariableCandidates).map(([name, info]) => [name, info.n_unique]);
    // Ambiguous numeric columns can be chosen once the user marks them categorical, if they have
    // few enough values (columns named like "cluster" are flagged even with more)
    if (!primaryVariableReviewed && !document.getElementById('ambiguous-cols-dtypes-c').classList.contains('is-hidden')) {
        for (const ambiguousSelect of document.getElementById('ambiguous-cols-review-c').querySelectorAll('select')) {
            const colName = ambiguousColumnName(ambiguousSelect);
            const nUnique = Number(ambiguousSelect.dataset.nUnique);
            if (ambiguousSelect.value === 'categorical' && !(colName in primaryVariableCandidates)
                && !(nUnique > primaryVariableMaxValues)) {
                columns.push([colName, nUnique]);
            }
        }
    }

    // Column names come from the user's file, so options are built without innerHTML
    const noneOption = document.createElement('option');
    noneOption.value = '';
    noneOption.textContent = 'None';
    const options = [noneOption];
    for (const [name, nUnique] of columns) {
        const option = document.createElement('option');
        option.value = name;
        option.textContent = Number.isFinite(nUnique) ? `${name} (${nUnique} values)` : name;
        options.push(option);
    }
    select.replaceChildren(...options);
    select.value = columns.some(([name]) => name === current) ? current : '';

    const show = columns.length > 0;
    container.classList.toggle('is-hidden', !show);
    return show;
}

/**
 * Saves the post-processing choices (column types and primary variable) in one request, so only
 * one process writes the staged dataset file, then moves on to finalizing. Stays on the step if
 * the choices can't be saved.
 */
const applyPostProcessingOptions = async () => {
    // The step may be shown only for sample metadata warnings, with nothing to save
    const showsColumnTypes = !document.getElementById('ambiguous-cols-dtypes-c').classList.contains('is-hidden');
    const showsPrimaryVariable = !document.getElementById('primary-variable-c').classList.contains('is-hidden');
    if (!showsColumnTypes && !showsPrimaryVariable) {
        stepTo('finalize-dataset');
        return;
    }

    const formData = new FormData();
    formData.append('share_uid', shareUid);
    formData.append('session_id', getCurrentUser()?.session_id);

    if (showsColumnTypes) {
        // Get the user-selected choices for each ambiguous column
        const choices = {};
        const reviewContainer = document.getElementById('ambiguous-cols-review-c');
        for (const select of reviewContainer.querySelectorAll('select')) {
            const colName = ambiguousColumnName(select);
            choices[colName] = select.value;
        }
        formData.append('choices', JSON.stringify(choices));
    }
    if (showsPrimaryVariable) {
        formData.append('primary_variable', document.getElementById('primary-variable-select').value);
    }

    try {
        const response = await fetch('./cgi/apply_obs_dtype_choices.cgi', {
            method: 'POST',
            body: formData,
        });
        const data = await response.json();

        if (!data?.success) {
            createToast(data?.message || 'Error saving the post-processing choices');
            return;
        }
    } catch (error) {
        console.error(error);
        createToast('Error saving the post-processing choices');
        return;
    }

    stepTo('finalize-dataset');
}

const stageTrackHub = async (hubContainer, trackContainer) => {
    const hubValidation = hubContainer.validateHub();
    const trackValidation = trackContainer.validateTracks();

    if (hubValidation.errors.length > 0) {
        createToast("Validation issues with hub metadata. Please correct the fields marked with * and submit again");
        // log errors
        console.warn("Hub validation errors:", hubValidation.errors);
        return;
    }

    if (trackValidation.errors.length > 0) {
        createToast("Validation issues with one or more tracks. Please correct the fields marked with * and submit again.");
        // log errors
        console.warn("Track validation errors:", trackValidation.errors);
        return;
    }

    const hubJson = hubContainer.generateHubJson();
    const trackStanzas = trackContainer.generateTrackDbEntries();

    if (!hubJson || trackStanzas.length === 0) {
        return;
    }

    // Build main FormData
    const formData = new FormData();
    formData.append('hub_json', JSON.stringify(hubJson));
    formData.append('tracks', JSON.stringify(trackStanzas));
    formData.append('assembly', hubContainer.getAssembly());
    formData.append('dry_run', false);

    // Append files separately
    const trackFilesFormData = trackContainer.buildTrackFilesFormData();
    for (const [key, value] of trackFilesFormData.entries()) {
        formData.append(key, value);
    }

    try {
        const {data} = await axios.post(
            `./api/import/trackhub/${shareUid}/copy`,
            formData
        );

        if (!data?.success) {
            throw new Error(data?.message || 'Unknown error');
        }

        stepTo('process-dataset');

    } catch (error) {
        createToast(`Error staging trackhub data: ${error.message}`);
    }
};

/**
 * Renders a list of track statuses in the Process Dataset step.
 * Called when transitioning from Build Track Hub to Process Dataset for Gosling uploads.
 *
 * @param {TrackContainer} trackContainer - The container with track information.
 * @returns {void}
 */
const renderTrackStatusList = (trackContainer) => {
    const trackStatusContainer = document.getElementById('track-status-container');
    const trackStatusList = document.getElementById('track-status-list');

    if (!trackContainer || Object.keys(trackContainer.tracks).length === 0) {
        trackStatusContainer.classList.add('is-hidden');
        return;
    }

    // Clear the list
    trackStatusList.innerHTML = '';

    // Create list item for each track
    for (const trackId in trackContainer.tracks) {
        const track = trackContainer.tracks[trackId];
        const trackName = track.identifier || `Track ${trackId}`;

        const listItem = document.createElement('li');
        listItem.className = 'mb-2';
        listItem.id = `track-status-item-${trackId}`;
        listItem.innerHTML = `
            <span class="icon-text">
                <span class="icon">
                    <i class="mdi mdi-checkbox-blank-outline js-track-status-icon"></i>
                </span>
                <span class="js-track-status-name">${trackName}</span>
                <span class="tag is-light js-track-status-badge" style="display: none; margin-left: 0.5rem;"></span>
            </span>
        `;

        trackStatusList.appendChild(listItem);
    }

    trackStatusContainer.classList.remove('is-hidden');
};

/**
 * Updates the track status in the Process Dataset step.
 * Called during polling to update individual track statuses.
 *
 * @param {number} trackId - The ID of the track to update.
 * @param {string} status - The current status of the track (e.g., 'downloading', 'completed').
 * @returns {void}
 */
const updateTrackStatusInProcessStep = (trackId, status) => {
    const trackStatusItem = document.getElementById(`track-status-item-${trackId}`);
    if (!trackStatusItem) return;

    const statusInfo = TRACK_STATUS_COLORS[status];
    if (!statusInfo) return;

    const statusBadge = trackStatusItem.querySelector('.js-track-status-badge');
    const statusIcon = trackStatusItem.querySelector('.js-track-status-icon');

    // Update badge
    statusBadge.className = `tag is-light js-track-status-badge ${statusInfo.color}`;
    statusBadge.textContent = statusInfo.label;
    statusBadge.style.display = 'inline-block';

    // Update icon based on status
    statusIcon.className = 'mdi mdi-checkbox-blank-outline js-track-status-icon';
    if (status === 'completed') {
        statusIcon.classList.remove('mdi-checkbox-blank-outline');
        statusIcon.classList.add('mdi-check-circle');
    } else if (status === 'failed') {
        statusIcon.classList.remove('mdi-checkbox-blank-outline');
        statusIcon.classList.add('mdi-alert-circle');
    }
};

/**
 * Updates all track statuses in the Process Dataset step based on the provided status object.
 * Called during polling to reflect the current state of all tracks.
 *
 * @param {TrackContainer} trackContainer - The container with track information.
 * @param {Object} trackStatuses - Object mapping track names to their current status.
 * @returns {void}
 */
const updateAllTrackStatusesInProcessStep = (trackContainer, trackStatuses) => {
    if (!trackContainer) return;

    for (const trackId in trackContainer.tracks) {
        const track = trackContainer.tracks[trackId];
        const trackName = track.shortLabel;
        const status = trackStatuses[trackName];

        if (status) {
            updateTrackStatusInProcessStep(trackId, status);
        }
    }
};

/**
 * Validates the metadata form by checking required fields for values and enforcing SQL character length limits.
 * Highlights fields with errors by adding the 'is-danger' class.
 *
 * @returns {Object} An object mapping field names to error messages for fields that failed validation.
 */
const validateMetadataForm = () => {
    const erroredFields = {};
    resolveDevice();

    for (const field of metadataFields) {
        // Errors are reported under the field's own name, but marked on the control the user sees
        const element = visibleMetadataElement(field.name);
        const name = metadataElement(field.name).name;
        const value = getMetadataValue(field.name).trim();
        element.classList.remove('is-danger');

        if (!value) {
            if (isMetadataFieldRequired(field)) {
                element.classList.add('is-danger');
                erroredFields[name] = 'Requires a value';
            }
            continue;
        }

        // Column length limits in the database (create_schema.sql). Prefix/format checks are done by the server.
        if (field.max_length && value.length > field.max_length) {
            element.classList.add('is-danger');
            erroredFields[name] = `Exceeds ${field.max_length} character limit`;
        }
    }

    // Each keyword is saved as a tag
    const keywords = metadataElement('keywords').value.split(',').map((k) => k.trim()).filter((k) => k);
    if (maxKeywords && keywords.length > maxKeywords) {
        metadataElement('keywords').classList.add('is-danger');
        erroredFields['metadata-keywords'] = `Provide at most ${maxKeywords} keywords`;
    } else if (maxKeywordLength && keywords.some((k) => k.length > maxKeywordLength)) {
        metadataElement('keywords').classList.add('is-danger');
        erroredFields['metadata-keywords'] = `Each keyword must be ${maxKeywordLength} characters or fewer`;
    }

    // Parts of these values are saved in their own, narrower database columns (GitHub #1323)
    const partAfterPrefix = (value) => value.slice(value.indexOf(':') + 1).trim();

    const referenceAnnotation = getMetadataValue('reference_annot_id').trim();
    if (annotationReleaseMaxLength && !erroredFields['metadata-reference-annot-id'] && referenceAnnotation.includes(':')
        && partAfterPrefix(referenceAnnotation).length > annotationReleaseMaxLength) {
        metadataElement('reference_annot_id').classList.add('is-danger');
        erroredFields['metadata-reference-annot-id'] = `The version after the source must be ${annotationReleaseMaxLength} characters or fewer`;
    }

    // GEO accessions may be given without the "GEO:" prefix
    const repositoryAccession = getMetadataValue('repository_accession').trim();
    if (geoIdMaxLength && !erroredFields['metadata-repository-accession'] && /^(GEO:|GSE)/i.test(repositoryAccession)
        && partAfterPrefix(repositoryAccession).length > geoIdMaxLength) {
        metadataElement('repository_accession').classList.add('is-danger');
        erroredFields['metadata-repository-accession'] = `GEO accessions must be ${geoIdMaxLength} characters or fewer`;
    }

    // Check that the personal data affirmation checkbox is checked
    const piiAffirmed = document.getElementsByName('metadata-no-pii')[0].checked;
    if (!piiAffirmed) {
        document.getElementsByName('metadata-no-pii')[0].classList.add('is-danger');
        erroredFields['metadata-no-pii'] = 'You must affirm that the dataset contains no personally identifiable information';
    } else {
        document.getElementsByName('metadata-no-pii')[0].classList.remove('is-danger');
    }

    return erroredFields;
}

/**
 * Adjusts the UI elements on the upload dataset page based on the selected dataset format, specifically for Gosling uploads.
 * Hides or shows relevant sections and inputs to guide the user through the appropriate upload process for Gosling track hubs.
 */

const adjustUIForGosling = () => {
    // Gosling has special uploader
    if (datasetFormat === "gosling") {
        document.getElementById("dataset-upload-c").classList.add("is-hidden");
        hideDatasetUploadStatus();
        document.getElementById("dataset-curate-div").classList.add("is-hidden");

        document.getElementById("step-build-trackhub").classList.remove("is-hidden");
        document.getElementById("trackhub-upload-c").classList.remove("is-hidden");
        document.getElementById("dataset-no-curate-div").classList.remove("is-hidden");

        document.getElementById("dataset-file-input").value = "";
        document.getElementById("dataset-url-input").value = "";
        return;
    }
    document.getElementById("dataset-upload-c").classList.remove("is-hidden");
    hideDatasetUploadStatus();
    document.getElementById("dataset-curate-div").classList.remove("is-hidden");

    document.getElementById("step-build-trackhub").classList.add("is-hidden");
    document.getElementById("trackhub-upload-c").classList.add("is-hidden");
    document.getElementById("dataset-no-curate-div").classList.add("is-hidden");

    document.getElementById("trackhub-file-input").value = "";
    document.getElementById("trackhub-file-name").textContent = "";
    document.getElementById("trackhub-url-input").value = "";
}

/**
 * Selects a dataset format, mirroring the UI/state changes of clicking its format-selector button.
 * Used so other controls (metadata dataset type, spatial platform select) can drive the same
 * selection without requiring a direct click on a (possibly disabled) button.
 */
const selectDatasetFormat = (format) => {
    // Reset each as selectable
    for (const element of document.getElementsByClassName('format-selector')) {
        if (element.disabled) {
            continue;
        }
        // set the classList on this button to only be 'mdi' and 'mdi-cancel'
        const icon = element.querySelector('span.icon i');
        icon.classList.remove(...icon.classList);
        icon.classList.add('mdi', 'mdi-checkbox-blank-outline');
        element.querySelector('span.format-status').textContent = 'Choose';
    }

    // Now set things for the one actually clicked
    const btn = document.querySelector(`.format-selector[data-format="${format}"]`);
    if (!btn) {
        return;
    }
    btn.querySelector('span.icon i').classList.remove('mdi', 'mdi-checkbox-blank-outline');
    btn.querySelector('span.icon i').classList.add('mdi', 'mdi-checkbox-outline');
    btn.querySelector('span.format-status').textContent = 'Selected';
    datasetFormat = format;

    // If the format is "special", update the text in the finalize step.
    const migrateH5adSpan = document.getElementById("finalize-migrating-h5ad-text");
    migrateH5adSpan.textContent = 'Migrating H5AD file';
    if (datasetFormat === 'spatial') {
        migrateH5adSpan.textContent = 'Migrating Zarr store';
    } else if (datasetFormat == 'gosling') {
        migrateH5adSpan.textContent = 'Migrating track hub and files';
    }

    adjustUIForGosling();
}

/**
 * Initializes the upload dataset page by:
 * - Checking if the user is logged in and displaying the appropriate UI elements.
 * - Loading uploads in progress for logged-in users.
 * - Setting the page header label.
 * - Generating unique identifiers for the dataset and sharing.
 *
 * Assumes the existence of global functions `getCurrentUser()`, `loadUploadsInProgress()`, and `guid()`,
 * as well as global variables `datasetUid` and `shareUid`.
 */
const initPage = () => {
    if (getCurrentUser()?.session_id) {
        document.getElementById('logged-in-c').classList.remove('is-hidden');
        loadUploadsInProgress();
    } else {
        document.getElementById('not-logged-in-c').classList.remove('is-hidden');
    }

    // Set the page title
    document.getElementById('page-header-label').textContent = 'Upload an expression dataset';

    // Generate the UID that will be used for this submission
    datasetUid = guid('long');
    shareUid = guid('short');
}

/* --- Initialization logic --- */

await initCommonUI();
await initPage();
await loadMetadataFields();
toggleMicroarrayFields();
toggleSpatialLogHelp();
loadPiNameOptions();   // not awaited; the form doesn't need the suggestions to load
loadMethodOptions();
loadDeviceOptions();

/* --- Event listeners --- */

// Add click listeners for all buttons of class 'format-selector'
const formatSelectorElts = document.getElementsByClassName('format-selector');
for (const btn of formatSelectorElts) {
    btn.addEventListener('click', (event) => {
        selectDatasetFormat(btn.dataset.format);
    });
};

document.getElementById('new-submission-toggle').addEventListener('click', (event) => {
    event.preventDefault();

    document.getElementById('submissions-in-progress').classList.add('is-hidden');
    document.getElementById('submission-c').classList.remove('is-hidden');
});

document.getElementById('dataset-processing-submit').addEventListener('click', (event) => {
    event.preventDefault();
    stepTo('post-process-dataset');
});

// Marking an ambiguous column categorical or continuous changes which columns can be the primary variable
document.getElementById('ambiguous-cols-review-c').addEventListener('change', refreshPrimaryVariableOptions);

document.getElementById('dataset-processing-retry').addEventListener('click', (event) => {
    event.preventDefault();
    retryUpload();
});

document.getElementById('dataset-upload-back').addEventListener('click', (event) => {
    event.preventDefault();
    backToMetadata();
});

document.getElementById('dataset-post-processing-submit').addEventListener('click', (event) => {
    event.preventDefault();
    applyPostProcessingOptions();
});

document.getElementById('dataset-curate-submit').addEventListener('click', (event) => {
    event.preventDefault();

    const url = `/dataset_curator.html?dataset_id=${datasetUid}`;
    window.open(url, '_blank');
});

document.getElementById('dataset-explorer-redirect').addEventListener('click', (event) => {
    event.preventDefault();
    window.open(`./p?s=${shareUid}&gsem=1`, '_blank');
});


document.getElementById('metadata-form-submit').addEventListener('click', (event) => {
    event.preventDefault();
    const erroredFields = validateMetadataForm();

    if (erroredFields && Object.keys(erroredFields).length === 0) {
        // Form looks good!
        document.getElementById('errored-field-list-c').classList.add('is-hidden');
        storeMetadata();
        return;

    }
    showMetadataFormErrors(erroredFields);
});

document.getElementById('dataset-file-input').addEventListener('change', (event) => {
    // Was a file selected?
    if (event.currentTarget.files.length > 0) {
        document.getElementById('dataset-upload-submit').disabled = false;
        const file = event.currentTarget.files[0];
        document.getElementById('dataset-file-name').textContent = file.name;
        return;
    }
    document.getElementById('dataset-upload-submit').disabled = true;
    document.getElementById('dataset-file-name').textContent = 'No file selected';
});

// Enable 'Upload dataset' button if a URL is entered and an assembly is selected.
const hubUrlInput = document.getElementById('trackhub-url-input');
const hubFileInput = document.getElementById('trackhub-file-input');
const hubAssemblySelect = document.getElementById('trackhub-assembly-select');
hubUrlInput.addEventListener('input', (event) => {
    document.getElementById('trackhub-validation-warnings').classList.add('is-hidden');
    document.getElementById("use-one-file-warning").classList.add('is-hidden');
    updateConfigureTrackHubButtonState(hubUrlInput, hubFileInput, hubAssemblySelect);
})
hubFileInput.addEventListener('change', async (event) => {
    document.getElementById('trackhub-validation-warnings').classList.add('is-hidden');
    document.getElementById("use-one-file-warning").classList.add('is-hidden');
    updateConfigureTrackHubButtonState(hubUrlInput, hubFileInput, hubAssemblySelect);

    // Validate hub file for local references
    if (event.target.files.length > 0) {
        try {
            const file = event.target.files[0];
            const fileContent = await file.text();

            document.getElementById("trackhub-file-name").textContent = file.name;

            // Check for local file references and show warnings if found
            if (HubContainer.hasLocalFileReferences(fileContent)) {
                document.getElementById('trackhub-validation-warnings').classList.remove('is-hidden');
                if (!HubContainer.hasUseOneFileMode(fileContent)) {
                    document.getElementById("use-one-file-warning").classList.remove('is-hidden');
                }
            }
        } catch (error) {
            console.warn('Error reading hub file:', error);
            createToast('Error reading hub file for validation. Please ensure the file is a valid text file.', 'is-warning');
        }
    }

})
hubAssemblySelect.addEventListener('change', (event) => {
    updateConfigureTrackHubButtonState(hubUrlInput, hubFileInput, hubAssemblySelect);
})

document.getElementById('dataset-finalize-submit').addEventListener('click', (event) => {
    event.preventDefault();
    event.currentTarget.disabled = true;
    document.getElementById('finalize-dataset-status-c').classList.remove('is-hidden');

    finalizeUpload();
});

document.getElementById('dataset-finalize-next-step').addEventListener('click', (event) => {
    event.preventDefault();

    // Move to the next step
    stepTo('curate-dataset');
});

document.getElementById('metadata-file-input').addEventListener('change', (event) => {
    const metadataUploadSubmit = document.getElementById('metadata-upload-submit');
    // Was a file selected?
    if (event.currentTarget.files.length > 0) {
        metadataUploadSubmit.disabled = false;
        const file = event.currentTarget.files[0];
        document.getElementById('metadata-file-name').textContent = file.name;
        document.getElementsByName('metadata-dataset-id')[0].value = datasetUid;
        return;
    }
    metadataUploadSubmit.disabled = true;
    document.getElementById('metadata-file-name').textContent = 'No file selected';
});

document.getElementById('dataset-upload-submit').addEventListener('click', (event) => {
    event.preventDefault();
    // make sure they chose a format (sanity check)
    if (!datasetFormat) {
        showDatasetUploadStatus('Please choose a format above first.', 'error');
        return;
    }

    if (datasetFormat === "spatial") {
        const spatialFormatSelect = document.getElementById('select-spatial-platform');
        if (spatialFormatSelect.value === '') {
            showDatasetUploadStatus('Please choose a spatial platform above first.', 'error');
            return;
        }
        spatialFormat = spatialFormatSelect.value;
    } else {
        spatialFormat = null;   // safeguard
    }

    // change submit button to spinner
    const button = event.currentTarget;
    button.disabled = true;
    button.classList.add('is-loading');
    hideDatasetUploadStatus();

    if (datasetFormat === "gosling") {
        throw new Error("Gosling should be handled separately and should not reach this point. Please contact a gEAR developer.");
    }
    uploadDataset();
});

document.getElementById('configure-trackhub-submit').addEventListener('click', (event) => {
    event.preventDefault();
    // make sure they chose a format (sanity check)
    if (datasetFormat !== "gosling") {
        showDatasetUploadStatus('Please choose the Gosling format above first.', 'error');
        return;
    }

    spatialFormat = null;   // safeguard since gosling doesn't use spatial formats

    // change submit button to spinner
    const button = event.currentTarget;
    button.disabled = true;
    button.classList.add('is-loading');
    hideDatasetUploadStatus();

    buildTrackhub();
});

document.getElementById("build-trackhub-submit").addEventListener("click", async (event) => {
    event.preventDefault();

    if (!hubContainer || !trackContainer) {
        showDatasetUploadStatus('Error: Hub and track information not found. Please try again.', 'error');
        return;
    }

    const button = event.currentTarget;  // ← Store reference BEFORE async call
    button.classList.add('is-loading');

    try {
        await stageTrackHub(hubContainer, trackContainer);
    } finally {
        // Now safely remove the loading class
        if (button?.parentElement) {  // ← Verify button still exists in DOM
            button.classList.remove('is-loading');
        }
    }

})

document.getElementById('metadata-upload-submit').addEventListener('click', (event) => {
    // change submit button to spinner
    event.preventDefault();
    const button = event.currentTarget;
    button.disabled = true;
    button.classList.add('is-loading');
    document.getElementById('metadata-upload-status').classList.add('is-hidden');
    populateMetadataFormFromFile();
});

document.getElementById('metadata-geo-lookup').addEventListener('click', (event) => {
    event.preventDefault();
    const button = event.currentTarget
    button.disabled = true;
    button.classList.add('is-loading');
    const getData = getGeoData();
});

document.getElementById('metadata-device-search').addEventListener('change', resolveDevice);

document.getElementById('metadata-pi-name-use-contact').addEventListener('click', (e) => {
    e.preventDefault();
    setMetadataValue('pi_name', getMetadataValue('contact_name').trim());
});

metadataElement('dataset_type').addEventListener('change', (e) => {
    toggleMicroarrayFields();
    toggleSpatialLogHelp();
    updateConditionalRequiredMarkers();
    document.getElementById("btn-spatial-format-selector").disabled = true;
    if (e.target.value === 'spatial') {
        document.getElementById("btn-spatial-format-selector").disabled = false;
        selectDatasetFormat('spatial');
    }
});

document.getElementById('select-spatial-platform').addEventListener('change', (e) => {
    const platform = e.target.value;
    const reqsSpan = document.getElementById('spatial-requirements');

    if (platform === '') {
        reqsSpan.classList.add('is-hidden');
        document.getElementById("btn-spatial-format-selector").disabled = true;
        return;
    }
    reqsSpan.classList.remove('is-hidden');
    document.getElementById("btn-spatial-format-selector").disabled = false;
    if (datasetFormat !== 'spatial') {
        selectDatasetFormat('spatial');
    }
});

// Show modal of spatial requirements if clicked
document.getElementById("spatial-requirements").addEventListener("click", (e) => {
    e.preventDefault();
    const modalId = e.target.dataset.target;
    const modalElt = document.getElementById(modalId);
    openModal(modalElt);

    const platform = document.getElementById("select-spatial-platform").value;
    // Get the text content for the selected option
    const platformText = document.querySelector(`#select-spatial-platform option[value="${platform}"]`).textContent;
    // populate the modal
    document.querySelector(`#${modalId} .modal-card-body .content`).innerHTML =
        document.getElementById(`${platform}-spatial-reqs`).innerHTML;

    document.querySelector(`#${modalId} .modal-card-title`).textContent = platformText;
});



/*  From Shaun, used to toggle element's stickiness */
// if scrolling makes #summar-s go above top of screen, make it sticky
/*
window.addEventListener("scroll", (event) => {
    const summary = document.querySelector("<<whatever you want here>>");
    summary.classList.remove("stick-to-top");
    if (summary.getBoundingClientRect().top < 0) {
        summary.classList.add("stick-to-top");
    }
});
*/

const testing = document.getElementById("testing");
if (testing && testing.value === "true") {
    stepTo('upload-dataset');
}
