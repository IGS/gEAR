'use strict';

// This doesn't work unless we refactor everything to use ES modules
import { apiCallsMixin, closeModal, createToast, downloadWithMetadata, getCurrentUser, logErrorInConsole, openModal, setDisplayCardText, triggerUrlDownload } from "../common.v2.js";
import { attachAxisLabelTooltips, postPlotlyConfig } from "../helpers/plot-display-config.js";
import { getPlotTypeFamily, getPlotTypeLabel, normalizePlotType } from "../helpers/plot-types.js";
import { colorSVG } from "../helpers/dataset-svg-fxns.js";
import { fetchDatasetGeneSymbols, findSimilarGenes, getDatasetGeneListUrl, getGeneSearchUrl, hasGeneList } from "../helpers/dataset-genes.js";
import { buildGoslingSessionConfig, clearGoslingTile, describeGoslingSession, loadGoslingEmbed, renderGoslingPlot, resolveGoslingSession, saveGoslingSession } from "../helpers/gosling-fxns.js";
import { clearSpatialViewState, downloadSpatialHTML, renderSpatialPanel } from "../helpers/spatial-fxns.js";
import { Citation } from "./citation.js";
import { openGroupShareModal } from "../group_share.js";

/* Given a passed-in layout_id, genereate a 2-dimensional tile-based grid object.
A TileGrid "type" of "dataset" shows a single dataset share ID, and "datasets" arranges a comma-separated
list of dataset share IDs on the fly using the viewing user's default display for each dataset (or the owner's default).
This uses Bulma CSS for stylings (https://bulma.io/documentation/layout/tiles/)
For the given layout, a single-gene grid and a multi-gene grid are generated.
*/


// Most similar genes suggested in a gene-not-found message (one row of tags in a narrow tile)
const MAX_SIMILAR_GENES = 5;

// Auto-arranged tile widths on the 12-column grid, used when a display has no usual width: 3 tiles per row for single-gene, 2 for multi-gene
const AUTO_LAYOUT_SINGLE_WIDTH = 4;
const AUTO_LAYOUT_MULTI_WIDTH = 6;

// Curated Jupyter notebooks (jupyterhub/notebooks/catalog.json), fetched once per page.
// Resolves to {enabled, notebooks}; enabled is false when the portal turned notebooks
// off in gear.ini ([jupyterhub] enabled = 0).
let jupyterNotebookCatalogPromise = null;

const getJupyterNotebookCatalog = () => {
    if (!jupyterNotebookCatalogPromise) {
        jupyterNotebookCatalogPromise = fetch("./cgi/get_jupyter_notebook_catalog.cgi")
            .then((response) => response.json())
            .then((data) => {
                if (data.error) throw new Error(data.error);
                return { enabled: data.enabled !== false, notebooks: data.notebooks || [] };
            })
            .catch((error) => {
                jupyterNotebookCatalogPromise = null;    // allow a retry next time
                throw error;
            });
    }
    return jupyterNotebookCatalogPromise;
};

// Map a gEAR dataset type to the notebook catalog's data types
const notebookDataTypeForDataset = (dtype) => {
    return ["single-cell-rnaseq", "spatial"].includes(dtype) ? "single-cell" : "bulk";
};

const NOTEBOOK_DATA_TYPE_LABELS = { "single-cell": "Single-cell", "bulk": "Bulk / sample-level" };
const NOTEBOOK_LANGUAGE_LABELS = { "python": "Python", "r": "R" };
// Most datasets one notebook may include (the launch CGI and hub enforce the same limit)
const MAX_NOTEBOOK_DATASETS = 10;

export class TileGrid {

    constructor(shareId, type="layout", selector ) {
        this.shareId = shareId;
        this.type = type;
        this.datasets = []; // this.getDatasets();
        this.layout = {};   // this.getLayout();

        this.tiles = [];
        this.selector = selector;

        this.zoomId = null; // The tile ID of the zoomed display, if any
    }

    /**
     * Adds all displays to the tile grid.
     * @returns {Promise<void>} A promise that resolves when all displays are added.
     */
    async addAllDisplays() {
        if (!this.datasets || !this.datasets.length) {
            console.warn("Not rendering displays because no datasets were found.");
            return;
        }

        for (const dataset of this.datasets) {
            dataset.userDisplays = [];
            dataset.ownerDisplays = [];

            const {user: userDisplays, owner: ownerDisplays} = await apiCallsMixin.fetchDatasetDisplays(dataset.id);
            dataset.userDisplays = userDisplays;
            dataset.ownerDisplays = ownerDisplays;
        }
    }

    /**
     * Applies the tile grid layout to the specified selector element.
     *
     * @param {boolean} [isMulti=false] - Indicates whether the grid layout supports multiple tiles per grid slot.
     */
    applyTileGrid(isMulti=false) {
        const selector = this.selector;

        // Clear selector element
        const selectorElt = document.querySelector(selector);
        selectorElt.replaceChildren();

        // Drop the single-tile layout applySingleTileGrid() may have set on this element earlier (e.g. a share_id
        // view before switching to a collection), so collections get the stylesheet's 12-column grid
        selectorElt.classList.remove("is-single-tile");

        // clear any no-displays message
        const noDisplaysElt = selectorElt.querySelector(".no-displays");
        if (noDisplaysElt) {
            noDisplaysElt.remove();
        }

        if (this.type === "dataset") {
            if (!(this.datasets?.length)) {
                console.error("No datasets found.");
                // Create notification element to say no datasets found
                const noDatasets = document.createElement("div");
                noDatasets.classList.add("no-displays", "notification", "is-warning", "has-text-centered", "p-2", "m-2", "has-text-weight-bold");
                noDatasets.style.gridColumn = "1 / 12";
                noDatasets.style.height = "50px";
                noDatasets.textContent = "The dataset for this shared ID cannot be found or has been deleted.";
                selectorElt.append(noDatasets);
                return;
            }

            const datasetTile = new DatasetTile(this, null, this.datasets[0], isMulti); // default display will be currentDisplayId
            this.applySingleTileGrid(datasetTile, selectorElt);
            this.tiles = [datasetTile];
            return;
        }

        const tiles = [];

        const layout = isMulti ? this.layout.multi : this.layout.single;

        if (!(layout?.length)) {
            // create element to say this dataset collection has no saved displays.
            const noDisplays = document.createElement("div");
            noDisplays.classList.add("no-displays", "notification", "is-warning", "has-text-centered", "p-2", "m-2", "has-text-weight-bold");
            noDisplays.style.gridColumn = "1 / 12";
            noDisplays.style.height = "50px";
            const keyword = isMulti ? "multi" : "single";
            noDisplays.textContent = `No ${keyword}-gene displays were saved for this dataset collection. Add some in the Dataset Explorer.`;
            selectorElt.append(noDisplays);
            return;
        }

        for (const memberString of layout) {
            const member = JSON.parse(memberString);

            const dataset = this.datasets.find(d => d.id === member.dataset_id);
            if (!dataset) {
                console.warn(`Dataset with ID ${member.dataset_id} not found.`);
                continue;
            }
            const datasetTile = new DatasetTile(this, member, dataset, isMulti, false);
            tiles.push(datasetTile);
        }
        this.tiles = tiles;

        // sort by grid position
        this.tiles.sort((a, b) => a.tile.gridPosition - b.tile.gridPosition);

        // Build the CSS grid using the startRow, startCol, endRow, and endCol properties of each tile
        for (const datasetTile of this.tiles) {
            // Get HTML for the tile
            const tile = datasetTile.tile;
            const tileChildHTML = tile.html;

            // Add the tile to the selector element
            selectorElt.append(tileChildHTML);

            createCardMessage(tile.tileId, "info", `Initializing...`);

            // Set the grid-area property of the tile. Must be added after the tile is appended to the DOM
            const tileElement = document.getElementById(`tile-${tile.tileId}`);
            tileElement.style.gridArea = `${tile.startRow} / ${tile.startCol} / ${tile.endRow} / ${tile.endCol}`;
        }
    }

    /**
     * Applies a single tile grid layout to the specified selector element.
     *
     * @param {Object} datasetTile - The DatasetTile object to apply the grid layout to.
     * @param {HTMLElement} selectorElt - The selector element to apply the grid layout to.
     * @param {boolean} [isZoomed=false] - Indicates whether the grid layout is a zoomed dataset.
     * @returns {void}
     */
    async applySingleTileGrid(datasetTile, selectorElt, isZoomed=false, projectROpts={}) {

        selectorElt.classList.add("is-single-tile");  // one full-width column; see expression.css and projection.css

        // if zoomed, create new DatasetTile object with zoomed flag
        // SAdkins - I tried to use a "clone node and change ids" approach, but it was not working.
        const createZoomedTile = () => {
            const zoomedDatasetTile = new DatasetTile(this, datasetTile.display, datasetTile.dataset, datasetTile.type === "multi", true);
            // add gene symbol to zoomed tile
            zoomedDatasetTile.geneInput = datasetTile.geneInput;
            zoomedDatasetTile.currentDisplayId = datasetTile.currentDisplayId;
            zoomedDatasetTile.svgScoringMethod = datasetTile.svgScoringMethod;
            zoomedDatasetTile.projectR = projectROpts;  // Ensure these are preserved so we do not have to run again.
            return zoomedDatasetTile;
        }

        const zoomedDatasetTile = createZoomedTile();

        const tile = isZoomed ? zoomedDatasetTile.tile : datasetTile.tile;

        const tileChildHTML = tile.html;

        // Add the tile to the selector element
        selectorElt.append(tileChildHTML);
        createCardMessage(tile.tileId, "info", `Initializing...`);

        // Set the grid-area property of the tile. Must be added after the tile is appended to the DOM
        const tileElement = document.getElementById(`tile-${tile.tileId}`);
        tileElement.style.gridArea = "auto";

        if (isZoomed) {
            await zoomedDatasetTile.renderDisplay(zoomedDatasetTile.geneInput, zoomedDatasetTile.currentDisplayId, zoomedDatasetTile.svgScoringMethod);
        }
    }

    /**
     * Retrieves the datasets associated with the tile grid.
     * @returns {Promise<Array>} A promise that resolves to an array of datasets.
     * @throws {Error} If there is an error fetching the dataset list information.
     */
    async getDatasets() {
        let args = {layout_share_id: this.shareId};
        if (this.type === "dataset") {
            args = {permalink_share_id: this.shareId};
        } else if (this.type === "datasets") {
            args = {permalink_share_ids: this.shareId};   // comma-separated
        }

        try {
            const data = await apiCallsMixin.fetchDatasetListInfo(args);
            return data['datasets'];
        } catch (error) {
            throw error;
        }
    }

    /**
     * Retrieves the layout of the tile grid.
     * @returns {Promise<Array>} A promise that resolves to an array representing the layout of the tile grid.
     * @throws {Error} If there is an error while fetching the layout.
     */
    async getLayout() {
        if (this.type === "datasets") {
            return this.buildAutoLayout();
        }

        try {
            const data = await apiCallsMixin.fetchDatasetCollectionMembers(this.shareId);
            return data["layout_members"];
        } catch (error) {
            throw error;
        }
    }

    /**
     * Arranges this.datasets on the fly, with no saved dataset collection behind it.
     * Each dataset uses the viewing user's default display if they set one, otherwise the dataset owner's,
     * falling back to the owner's first display when no default exists. Tile widths come from the server
     * (geardb.get_auto_layout_width): embedding plots are full width, otherwise the widest width used by a
     * meaningful share of saved collections.  Anything without a suggested width uses the defaults above.  Datasets with no usable display are skipped.
     * @returns {Promise<{single: string[], multi: string[]}>} A layout in the same shape as a saved collection's members.
     */
    async buildAutoLayout() {
        const layout = {single: [], multi: []};

        // Returns the display to use and its usual width, which is null when it isn't known
        const getDisplay = async (dataset, isMulti) => {
            try {
                const {default_display_id: displayId, grid_width: gridWidth, width_counts: widthCounts, width_rule: widthRule} = await apiCallsMixin.fetchDefaultDisplay(dataset.id, isMulti ? 1 : 0);
                if (displayId) {
                    return {displayId, gridWidth, widthCounts, widthRule, source: "default display"};
                }
            } catch (error) {
                console.warn(`Could not fetch default display for dataset ${dataset.id}`);
            }

            const {owner: ownerDisplays} = await apiCallsMixin.fetchDatasetDisplays(dataset.id);
            const filterKey = isMulti ? "gene_symbols" : "gene_symbol";
            const fallback = ownerDisplays?.find((d) => d.plotly_config?.hasOwnProperty(filterKey));
            return {displayId: fallback?.id, gridWidth: null, widthCounts: {}, widthRule: null, source: "owner's first display (no default set)"};
        };

        const members = await Promise.all(this.datasets.map(async (dataset) => ({
            dataset,
            single: await getDisplay(dataset, false),
            multi: await getDisplay(dataset, true),
        })));

        for (const [type, defaultWidth] of [["single", AUTO_LAYOUT_SINGLE_WIDTH], ["multi", AUTO_LAYOUT_MULTI_WIDTH]]) {
            let position = 0;
            let row = 1;
            let col = 1;    // next free column in the current row
            for (const member of members) {
                const {displayId, gridWidth, widthCounts, widthRule, source} = member[type];
                if (!displayId) {
                    console.warn(`No ${type}-gene display found for dataset '${member.dataset.title}'. Skipping.`);
                    continue;
                }

                // Use the width this display is usually given in collections, kept within the 12-column grid
                const width = Math.min(Math.max(parseInt(gridWidth) || defaultWidth, 1), 12);

                // Uncomment to explain how each tile's width was chosen
                // const reason = gridWidth
                //     ? `${widthRule}; widths used in saved collections: ${JSON.stringify(widthCounts)}`
                //     : `${widthRule || "no width information"}, so the ${type} default of ${defaultWidth} was used`;
                // console.info(`[auto-layout:${type}] '${member.dataset.title}' (share_id=${member.dataset.share_id}): display ${displayId} from ${source}; width=${width} (server grid_width=${gridWidth}); ${reason}`);

                // Start a new row if the tile doesn't fit in what remains of this one
                if (col + width > 13) {
                    row++;
                    col = 1;
                }

                position++;
                layout[type].push(JSON.stringify({
                    dataset_id: member.dataset.id,
                    display_id: displayId,
                    grid_position: position,
                    grid_width: width,
                    grid_height: 1,
                    start_row: row,
                    start_col: col,
                }));
                // console.info(`[auto-layout:${type}]   -> placed at row ${row}, col ${col}-${col + width - 1}`);
                col += width;
            }
        }

        return layout;
    }

    /**
     * Renders the displays for the given gene symbols in the tile grid.
     *
     * @param {string|string[]} geneSymbols - The gene symbol or an array of gene symbols to render displays for.
     * @param {boolean} [isMultigene=false] - Indicates whether the gene symbols represent multiple genes.
     * @param {string} [svgScoringMethod="user_defined"] - The SVG scoring method to use for rendering the displays.
     * @param {number|null} [minclip=null] - The minimum clip value for rendering the displays.
     * @param {object} [projectionOpts={}] - The options for performing projection.
     * @param {string} [projectionOpts.patternSource] - The pattern source for projection.
     * @param {string} [projectionOpts.algorithm] - The algorithm for projection.
     * @param {string} [projectionOpts.gctype] - The gene correlation type for projection.
     * @param {boolean} [projectionOpts.zscore] - If zscore is enabled for projection.
     * @returns {Promise<void>} - A promise that resolves when all displays have been rendered.
     * @throws {Error} - If geneSymbols is not provided or if an error occurs during rendering.
     */
    async renderDisplays(geneSymbols, isMultigene=false, svgScoringMethod="user_defined", minclip=null, projectionOpts={}) {
        if (!geneSymbols) {
            throw new Error("Gene symbol or symbols are required to render displays.");
        }

        // Adapt geneSymbols to an array if it is not already
        let geneSymbolInput = geneSymbols;
        if (!isMultigene) {
            geneSymbolInput = Array.isArray(geneSymbols) ? geneSymbols : [geneSymbols];
        }

        // sort tiles by height, ascending.  This should help cases where taller plots render as same height as shorter plots
        this.tiles.sort((a, b) => a.tile.height - b.tile.height);

        await Promise.all(
            // Sometimes fails to render due to OOM errors, so we want to try each tile individually
            // Orthology mapping also seems to fail due to file locking as well.
            this.tiles.map(tile =>
                tile.processTileForRenderingDisplay(projectionOpts, geneSymbolInput, svgScoringMethod, minclip)
            )
        );

        if (this.zoomId) {
            // If one of the tiles was zoomed in when the gene was selected, we need to preserve that zoom
            const tileElement = document.getElementById(`tile-${this.zoomId}`);
            tileElement.querySelector('.js-expand-display').click();
        }
    }

    /**
     * Checks whether any tile in the grid is currently showing an SVG display.
     * @returns {boolean} True if at least one tile's current display is an SVG.
     */
    hasSvgDisplay() {
        return this.tiles.some((tile) => tile.currentPlotType === "svg");
    }

    /**
     * Shows every tile that the searched gene(s) are not in the annotation database,
     * with links to the genes each dataset does have.
     * @param {string[]} [searchedGenes=[]] - The searched gene symbol(s), used to suggest similar dataset genes.
     */
    warnGeneAnnotationNotFound(searchedGenes = []) {
        const warningMessage = "Searched gene(s) not found in our annotation database. Please search for another gene.";
        for (const tile of this.tiles) {
            tile.renderGeneNotFoundHelp("warning", warningMessage, searchedGenes);
        }
    }

};

class DatasetTile {
    constructor(thisTileGrid, display, dataset, isMulti=true, isZoomed=false) {
        this.display = display; // has the layout member info (null if single dataset view)
        this.dataset = dataset; // Has dataset metadata info

        this.type = isMulti ? 'multi' : 'single';
        this.typeAsInt = isMulti ? 1 : 0;

        this.tile = this.generateTile();

        this.isZoomed = isZoomed;
        if (this.isZoomed) {
            this.tile.tileId = `zoomed-${this.tile.tileId}`;
        }

        this.parentTileGrid = thisTileGrid;

        // Set the end row and end col based on the startow and startCol
        this.tile.endRow = this.tile.startRow + this.tile.height,
        this.tile.endCol = this.tile.startCol + this.tile.width,

        this.tile.html = this.generateTileHTML();

        this.controller = new AbortController(); // Create new controller for new set of frames

        this.geneInput = null;
        this.orthologs = null;  // Mapping of all orthologs for all gene symbol inputs for this dataset
        this.orthologsToPlot = null;    // A flattened list of all orthologs to plot

        if (this.display?.display_id) {
            this.currentDisplayId = this.display.display_id;
        } else {
            this.addDefaultDisplay().then((displayId) => {
                this.currentDisplayId = displayId;
            });
        }

        this.svg = null; // The SVG element for the plot
        this.currentPlotType = null;    // plot_type of the display currently rendered in this tile (e.g. "svg")

        // Projection information
        // modeEnabled: boolean - Indicates whether projection mode is enabled for this tile
        // projectionId: string - The ID of the projection returned
        // projectionInfo: string - The information about the projection (like common genes, etc.)
        // performingProjection: Promise - The promise that resolves when the projection is performed
        // success: boolean - Indicates whether the projection was successful
        this.projectR = {modeEnabled: false, projectionId: null, projectionInfo: null, performingProjection: null, success: false};
    }

    /**
     * Generates a tile object based on the current dataset and tile type.
     * @returns {Object} The generated tile object.
     */
    generateTile() {
        if (this.display) {
            const { display_id, grid_position, grid_width, grid_height, start_row, start_col } = this.display;
            return {
                gridPosition: grid_position,
                width: grid_width,
                // Heights are not bound by the 12-spaced grid, so just use 1, 2, 3, etc.
                height: grid_height,
                startRow: start_row,
                startCol: start_col,
                tileId: `${display_id}-${grid_position}-${this.type}`,  // Alternatively could use "id" which is layout_displays.id
            };
        }

        // This was a single dataset, so use dataset ID instead tile ID
        return {
            gridPosition: 1,
            width: 12,
            height: 12,
            startRow: 1,
            startCol: 1,
            tileId: `${this.dataset.id}-1-${this.type}`,
        };

    }

    /**
     * Generates the HTML representation of a tile.
     *
     * @returns {DocumentFragment} The generated HTML fragment.
     */
    generateTileHTML() {
        const tile = this.tile;

        const template = document.getElementById('tmpl-tile-grid-tile');
        const tileHTML = template.content.cloneNode(true);

        // Set tile id & title
        const tileElement = tileHTML.querySelector('.js-tile');
        tileElement.id = `tile-${tile.tileId}`;

        const tileTitle = tileHTML.querySelector('.card-header-title');
        tileTitle.textContent = this.dataset.title;

        this.addDropdownInformation(tileElement, tileElement.id, this.dataset);

        return tileHTML;
    }

    /**
     * Enables the Project R mode.
     */
    enableProjectR() {
        this.projectR.modeEnabled = true;
    }

    /**
     * Adds a default display to the tile grid.
     * @returns {Promise<void>} A promise that resolves when the default display is added.
     */
    async addDefaultDisplay() {

        const dataset = this.dataset;
        try {
            const {default_display_id: defaultDisplayId} = await apiCallsMixin.fetchDefaultDisplay(dataset.id, this.typeAsInt);
            return defaultDisplayId;
        } catch (error) {
            //pass
            console.warn("Could not fetch default display for dataset", dataset.id);
        }
    }

    /**
     * Processes a tile for rendering display.
     * @param {Object} projectionOpts - The projection options.
     * @param {string} geneSymbolInput - The gene symbol input.
     * @param {string} [svgScoringMethod="user_defined"] - The SVG scoring method.
     * @param {number|null} [minclip=null] - The mininum expression value to clip to, if applicable
     * @returns {Promise<void>} - A promise that resolves when the rendering is complete.
     */
    async processTileForRenderingDisplay(projectionOpts, geneSymbolInput, svgScoringMethod="user_defined", minclip=null) {
        const tileId = this.tile.tileId;
        const tileElement = document.getElementById(`tile-${tileId}`);

        // If projection mode is enabled, then perform projection
        if (this.projectR.modeEnabled) {

            if (["epiviz", "gosling"].includes(this.dataset.dtype)) {
                // If the dataset type is epiviz or gosling, cannot run projectR
                createCardMessage(tileId, "danger", `Project R mode is not supported for ${this.dataset.dtype} datasets.`);
                return;
            }

            if (!this.projectR.projectionId) {
                const {patternSource, algorithm, gctype, zscore} = projectionOpts;
                await this.getProjection(patternSource, algorithm, gctype, zscore);
            }

            if (!this.projectR.success) {
                return;
            }
        }

        // Clear the tile content so ortholog dropdown does not duplicate
        const optionContent = tileElement.querySelector('.content');
        optionContent.replaceChildren();

        if (this.projectR.modeEnabled) {
            if (this.projectR.projectionInfo) {
                this.renderProjectionInfo();
            }

            this.resizeCardImage();

            // Plot and render the display
            await this.renderDisplay(geneSymbolInput, null, svgScoringMethod, minclip);
            return;
        }

        // Resize the card image (plots) to accomodate the title header
        this.resizeCardImage();

        // If the dataset type is epiviz, then give warning that it hasn't been implemented yet
        if (this.dataset.dtype === "epiviz") {
            createCardMessage(tileId, "warning", "Epiviz datasets no longer supported. Contact the gEAR team to migrate it to the Gosling viewer.");
            return;
        }

        // If the dataset type is gosling, there is no dataset to collect orthologs
        // So just render using the original gene input(s)
        if (this.dataset.dtype === "gosling") {
            await this.renderDisplay(geneSymbolInput, null, svgScoringMethod);
            return;
        }

        // fail fast if no h5ad file
        if (!this.dataset.has_h5ad && !this.dataset.type === "spatial") {
            createCardMessage(tileId, "danger", "No file found for this dataset. Please contact the gEAR team.");
            return;
        }

        // Not projection mode, so get orthologs
        try {
            const geneName = this.type === "single" ? geneSymbolInput[0] : "these genes";
            createCardMessage(tileId, "info", `Finding ortholog mapping for ${geneName}...`);
            await this.getOrthologs(geneSymbolInput);
        }
        catch (error) {
            const msg = error?.response?.data?.message || "An error occurred while fetching orthologs. Please try again or contact the gEAR team.";
            createCardMessage(tileId, "danger", msg);
            return;
        }

        // Make a flattened list of all orthologs to plot
        this.orthologsToPlot = Object.keys(this.orthologs).map(g => this.orthologs[g].sort()).flat();

        if (this.orthologsToPlot.length === 0) {
            const message = "Neither the given gene symbol(s) nor corresponding orthologs were found in this dataset.";
            // Fill in card-image with error message, plus links to the genes this dataset does have
            // Warning, not danger: a gene missing from a dataset is expected (e.g. small Xenium panels), not a failure
            this.renderGeneNotFoundHelp("warning", message, geneSymbolInput);
            // skip to the next tile
            return;
        }

        // Get the first ortholog for each gene (needed for multigene plots, and initial single-gene plots).
        const orthologs = Object.keys(this.orthologs).map(g => this.orthologs[g].sort()[0]).flat();

        // Render ortholog dropdown if in single-gene view and there is more than one ortholog for the gene
        if (this.type === "single" && this.orthologsToPlot.length > 1) {
            this.renderOrthologDropdown();
        }

        // Plot and render the display
        await this.renderDisplay(orthologs, null, svgScoringMethod, minclip);
    }


    /**
     * Retrieves orthologs for the given gene symbols.
     * @param {Array<string>} geneSymbols - The gene symbols to retrieve orthologs for.
     * @returns {Promise<void>} - A promise that resolves when the orthologs are fetched.
     */
    async getOrthologs(geneSymbols) {
        if (this.orthologs) {
            this.orthologs = null;
        }

        const geneOrganismId = getCurrentUser()?.default_org_id || null;

        try {
            const data = await apiCallsMixin.fetchOrthologs(this.dataset.id, geneSymbols, geneOrganismId);

            if (!(data?.success === 1)) {
                createCardMessage(this.tile.tileId, "danger", `Error computing orthologs: ${data.message}`);
                throw new Error(data?.message || "Unknown error fetching orthologs.");
            }

            this.orthologs = data.mapping;

            // If no genes were found, then raise an error
            // This should never happen as geneSymbolInput should be a key in the orthologs object
            if (!this.orthologs || Object.keys(this.orthologs).length === 0) {

                createCardMessage(this.tile.tileId, "danger", "No orthologs were mapped for this dataset. This should not have happened.");
                throw new Error("Should never happen. Please contact the gEAR team.");
            }


        } catch (error) {
            logErrorInConsole(error);
            throw error;
        }
    }

    /**
     * Computes or retrieves a projection for the current tile's dataset, ensuring that
     * projections are only computed once per dataset even if multiple tiles share the same dataset.
     * If another tile with the same dataset is already computing or has computed the projection,
     * this method waits for or reuses that result.
     *
     * @async
     * @param {string} patternSource - The source pattern for the projection.
     * @param {string} algorithm - The algorithm to use for the projection.
     * @param {string} gctype - The gene category type for the projection.
     * @param {number} zscore - The z-score threshold for the projection.
     * @returns {Promise<void>} Resolves when the projection is available or reused.
     */
    async getProjection(patternSource, algorithm, gctype, zscore) {
        this.resetAbortController();
        const otherOpts = {}
        if (this.controller) {
            otherOpts.signal = this.controller.signal;
        }

        createCardMessage(this.tile.tileId, "info", `Checking for existing projection...`);

        const parentTileGrid = this.parentTileGrid;
        // check if any tiles share this tile's datasetId
        const datasetId = this.dataset.id
        const otherTiles = parentTileGrid.tiles.filter(t => t.dataset.id === datasetId);
        // if the earliest tile in parentTileGrid.tiles array, run projection
        // otherwise wait for that tile to have a projectionId
        const earliestTile = otherTiles.reduce((earliest, current) => {
            return current.tile.gridPosition < earliest.tile.gridPosition ? current : earliest;
        }, otherTiles[0]);

        if (earliestTile.tile.tileId !== this.tile.tileId) {
            // Wait for the earliest tile to have a projectionId

            if (earliestTile.projectR.projectionId) {
                this.projectR.projectionId = earliestTile.projectR.projectionId;
                this.projectR.projectionInfo = earliestTile.projectR.projectionInfo;
                this.projectR.success = earliestTile.projectR.success;
                this.projectR.performingProjection = null;
                return;
            }
            // If the earliest tile is performing a projection, wait for it to finish
            if (earliestTile.projectR.performingProjection) {
                console.info(`Waiting for tile ${earliestTile.tile.tileId} to finish projection...`);
                createCardMessage(this.tile.tileId, "info", `Waiting for projection to finish for another display using the same dataset...`);
                await earliestTile.projectR.performingProjection;

                if (!earliestTile.projectR.success) {
                    createCardMessage(this.tile.tileId, "danger", "Projection failed on this dataset for another display.");
                    this.projectR.performingProjection = null;
                    return;
                }

                this.projectR.projectionId = earliestTile.projectR.projectionId;
                this.projectR.projectionInfo = earliestTile.projectR.projectionInfo;
                this.projectR.success = earliestTile.projectR.success;
                this.projectR.performingProjection = null;
                return;
            }
        }

        this.projectR.performingProjection = (async () => {
            try {
                const data = await apiCallsMixin.checkForProjection(this.dataset.id, patternSource, algorithm, zscore);
                // If file was not found, put some loading text in the plot
                if (! data.projection_id) {
                    createCardMessage(this.tile.tileId, "info", "Creating projection. This may take a few minutes.");
                }
                const projectionId = data.projection_id || null;

                const fetchData = await apiCallsMixin.fetchProjection(this.dataset.id, projectionId, patternSource, algorithm, gctype, zscore, otherOpts);
                if (fetchData.status === "failed") {
                    // throw error with message
                    throw new Error(fetchData?.error || "Something went wrong with creating a projection.");
                }

                const fetchResult = fetchData.result;
                this.projectR.projectionId = fetchResult.projection_id;

                if (fetchData.status === "complete") {
                    const message = fetchResult?.message || null;
                    this.projectR.projectionId = fetchResult.projection_id;
                    this.projectR.projectionInfo = message;
                    this.projectR.success = true;
                    return;
                }

                while (["running", "pending"].includes(fetchData.status)) {
                    // Run the polling API call to get a status.
                    // If status is "complete" it will delete the JSON job log off the server.
                    // If status is "failed", then we need to handle on the client.
                    // If status is "pending" or "running" let it do its thing.

                    const pollData = await apiCallsMixin.pollProjectRStatus(this.projectR.projectionId);
                    if (pollData.status === "failed") {
                        throw new Error(pollData?.error || "Something went wrong with creating a projection.");
                    } else if (pollData.status === "complete") {
                        // The job status holds the "Found N common genes" message under "result"
                        this.projectR.projectionInfo = pollData?.result?.message || null;
                        this.projectR.success = true;
                        return;
                    }

                    // Timeout for a bit before starting the while loop again
                    await new Promise(resolve => setTimeout(resolve, 10000)); // 10 seconds
                }

            } catch (error) {
                if (error.name == "CanceledError") {
                    console.info("display draw canceled for previous request");
                    return;
                }

                const data = error?.response?.data;
                if (data?.success < 1) {
                    createCardMessage(this.tile.tileId, "danger", `Error computing projections: ${data.message}`);
                } else {
                    createCardMessage(this.tile.tileId, "danger", error);
                }

                logErrorInConsole(error);
            } finally {
                this.projectR.performingProjection = null;
            }
        })();

        await this.projectR.performingProjection;

    }

    /**
     * Adds the dataset title to the modal.
     *
     * @param {HTMLElement} modalHTML - The HTML element representing the modal.
     */
    addDatasetTitleToModal(modalHTML) {
        const modalContent = modalHTML.querySelector('.modal-content');
        const datasetTitle = modalContent.querySelector("h5");
        datasetTitle.replaceChildren();
        datasetTitle.textContent = this.dataset.title;
    }

    /**
     * Renders the projection information for the tile.
     */
    renderProjectionInfo() {
        const template = document.getElementById('tmpl-tile-grid-projection-info');
        const projectionInfoHTML = template.content.cloneNode(true);
        projectionInfoHTML.querySelector("p").textContent = this.projectR.projectionInfo;
        const tileElement = document.getElementById(`tile-${this.tile.tileId}`);
        const cardContent = tileElement.querySelector('.js-card-extras');

        cardContent.append(projectionInfoHTML);
    }

    /**
     * Renders the ortholog dropdown for the tile grid.
     */
    renderOrthologDropdown() {
        const orthoTemplate = document.getElementById('tmpl-tile-grid-ortholog-dropdown');
        const orthoHTML = orthoTemplate.content.cloneNode(true);

        const orthoElement = orthoHTML.querySelector('.js-ortholog-dropdown');
        orthoElement.dataset.datasetId = this.dataset.id;

        // Populate the dropdown-items with the orthologs
        const dropdownContent = orthoHTML.querySelector('.dropdown-content');
        dropdownContent.replaceChildren();

        for (const ortholog of this.orthologsToPlot) {
            const orthologItem = document.createElement("a");
            orthologItem.classList.add("dropdown-item");
            orthologItem.textContent = ortholog;

            // If ortholog is clicked, render display using that ortholog
            orthologItem.addEventListener("click", async (event) => {
                // Set clicked item as active
                const allItems = dropdownContent.querySelectorAll('.dropdown-item');
                for (const item of allItems) {
                    item.classList.remove("is-active");
                }
                orthologItem.classList.add("is-active");

                const ortholog = event.currentTarget.textContent;

                // close dropdown
                orthoElement.classList.remove('is-active');

                await this.renderDisplay([ortholog], this.currentDisplayId, this.svgScoringMethod);

            });

            dropdownContent.append(orthologItem);
        }

        // Make first dropdown item active
        const firstItem = dropdownContent.querySelector('.dropdown-item');
        firstItem.classList.add("is-active");

        // Add event listener to dropdown trigger
        orthoElement.querySelector(".dropdown-trigger button").addEventListener("click", (event) => {
            const item = event.currentTarget;
            const triggerElt = item.parentElement;

            // close other dropdowns
            for (const dropdown of document.querySelectorAll('#result-panel-grid .dropdown')) {
                if (triggerElt !== dropdown.querySelector('.dropdown-trigger')) {
                    dropdown.classList.remove('is-active');
                }
            };

            const arrow = item.querySelector('i');

            // Close dropdown if already active
            if (orthoElement.classList.contains('is-active')) {
                orthoElement.classList.remove('is-active');
                arrow.classList.replace('mdi-chevron-up', 'mdi-chevron-down');
                return;
            }

            orthoElement.classList.add('is-active');
            arrow.classList.replace('mdi-chevron-down', 'mdi-chevron-up');

        });

        // Click off dropdown to close
        document.addEventListener('click', (event) => {
            if (!event.target.closest('.dropdown')) {
                for (const dropdown of document.querySelectorAll('#result-panel-grid .dropdown')) {
                    dropdown.classList.remove('is-active');
                }
            }
        });

        // Add dropdown to tile
        const tileElement = document.getElementById(`tile-${this.tile.tileId}`);
        const cardContent = tileElement.querySelector('.js-card-extras');
        cardContent.append(orthoHTML);

        // Adjust height of card image to account for the dropdown
        document.querySelector(`#tile-${this.tile.tileId} .card-image`).style.height = "calc(100% - 80px)";
    }

    /**
     * Shows a gene-not-found message in the tile, followed by help finding genes this dataset does have:
     * a link to the full gene list (plain text, new tab) and, in single-gene view, similar genes in the dataset
     * that each open a new search in a new tab.
     * Datasets without a gene list (e.g. Gosling) only get the message.
     *
     * @param {string} level - Bulma message level (e.g. "warning", "danger").
     * @param {string} message - The gene-not-found message.
     * @param {string[]|string} searchedGenes - The searched gene symbol(s).
     * @returns {Promise<void>}
     */
    async renderGeneNotFoundHelp(level, message, searchedGenes) {
        const tileId = this.tile.tileId;
        const cardImage = document.querySelector(`#tile-${tileId} .card-image`);
        if (!cardImage) return;

        if (!hasGeneList(this.dataset)) {
            createCardMessage(tileId, level, message, "gene-not-found");
            return;
        }

        // Same look as createCardMessage, with the help inside the message box
        const helpHTML = document.getElementById("tmpl-tile-gene-not-found-help").content.cloneNode(true);
        const helpElt = helpHTML.querySelector(".js-gene-not-found-help");
        helpElt.id = `tile-${tileId}-gene-not-found`;
        // Links use the message's text color instead of the bright link color, so they do not stand out
        const textColor = `has-text-${level}-dark`;
        helpElt.classList.add(textColor, `has-background-${level}-light`);
        helpElt.querySelector(".js-gene-not-found-message").textContent = message;
        const geneListLink = helpElt.querySelector(".js-gene-list-link");
        geneListLink.href = getDatasetGeneListUrl(this.dataset.id);
        geneListLink.classList.add(textColor);
        cardImage.replaceChildren(helpHTML);

        // Similar genes are only suggested for a single searched gene
        const genes = Array.isArray(searchedGenes) ? searchedGenes : [searchedGenes];
        if (this.type !== "single" || !genes[0]) return;

        let similarGenes;
        try {
            const datasetGenes = await fetchDatasetGeneSymbols(this.dataset.id);
            similarGenes = findSimilarGenes(datasetGenes, genes[0], MAX_SIMILAR_GENES);
        } catch (error) {
            // The gene list link still works, so only log this
            logErrorInConsole(error);
            return;
        }

        // The tile may have moved on (e.g. a new search) while the genes were loading
        if (!helpElt.isConnected) return;
        if (!similarGenes.length) return;

        const tagsElt = helpElt.querySelector(".js-similar-genes-tags");
        for (const gene of similarGenes) {
            const tag = document.createElement("a");
            tag.classList.add("tag", "is-white", textColor);
            tag.href = getGeneSearchUrl(gene, this.dataset.share_id);
            tag.target = "_blank";
            tag.rel = "noopener";
            tag.dataset.testid = "similar-gene-link";
            tag.textContent = gene;
            tagsElt.append(tag);
        }
        helpElt.querySelector(".js-similar-genes").classList.remove("is-hidden");
    }

    /**
     * Opens a browser of curated Jupyter notebooks (Python and R) for this dataset,
     * with search, language and topic filters. If the user is not logged in,
     * displays a login required message instead.
     *
     * @param {string} shareId - The share ID of the dataset.
     */
    async openJupyterNotebookBrowser(shareId) {
        // Check if user is logged in
        const currentUser = getCurrentUser()?.session_id;
        if (!currentUser) {
            this.showJupyterLoginRequiredModal();
            return;
        }

        const menuTemplate = document.getElementById('tmpl-tile-grid-jupyter-notebook-modal');
        const itemTemplate = document.getElementById('tmpl-tile-grid-jupyter-notebook-item');
        const menuHTML = menuTemplate.content.cloneNode(true);

        const modalDiv = menuHTML.querySelector('.modal');
        modalDiv.id = `jupyter-notebook-modal-${this.tile.tileId}`;

        const searchInput = modalDiv.querySelector('.js-notebook-search');
        const languageButtons = modalDiv.querySelectorAll('.js-notebook-language-filter button');
        const suitedOnlyCheckbox = modalDiv.querySelector('.js-notebook-suited-only');
        const tagFilter = modalDiv.querySelector('.js-notebook-tag-filter');
        const countLabel = modalDiv.querySelector('.js-notebook-count');
        const list = modalDiv.querySelector('.js-notebook-list');

        const datasetType = notebookDataTypeForDataset(this.dataset.dtype);
        modalDiv.querySelector('.js-notebook-dataset-title').textContent = this.dataset.title;
        modalDiv.querySelector('.js-notebook-dataset-type').textContent = `${NOTEBOOK_DATA_TYPE_LABELS[datasetType]} data`;

        const filters = { text: "", language: "all", suitedOnly: false, tag: null };

        // Other datasets in this profile that can be included in the notebook
        const otherDatasets = [];
        const seenIds = new Set([this.dataset.id]);
        for (const dataset of this.parentTileGrid?.datasets || []) {
            if (!dataset?.share_id || seenIds.has(dataset.id) || dataset.has_h5ad === 0) continue;
            seenIds.add(dataset.id);
            otherDatasets.push(dataset);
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
                if (otherDatasets.length >= needed - 1) {
                    hint += `include ${missingDatasets} more under "Include other datasets from this profile" above.`;
                } else {
                    hint += `this profile doesn't have enough other datasets. Open it from a profile with more datasets.`;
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
                const launched = await this.launchJupyterNotebook(shareId, nb.language, nb.id, [...extraShareIds]);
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

        // Checkboxes for including other datasets from this profile
        if (otherDatasets.length) {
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

            for (const dataset of otherDatasets) {
                const label = document.createElement("label");
                label.className = "checkbox is-size-7 is-flex is-align-items-center";
                const box = document.createElement("input");
                box.type = "checkbox";
                box.className = "mr-2";
                box.addEventListener("change", () => {
                    if (box.checked) extraShareIds.add(dataset.share_id);
                    else extraShareIds.delete(dataset.share_id);
                    updateDatasets();
                });
                const title = document.createElement("span");
                title.textContent = dataset.title;
                const type = document.createElement("span");
                type.className = "tag is-light is-small ml-2";
                type.textContent = NOTEBOOK_DATA_TYPE_LABELS[notebookDataTypeForDataset(dataset.dtype)];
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
    }

    /**
     * Displays a modal indicating the user must log in to use Jupyter Notebook.
     */
    showJupyterLoginRequiredModal() {
        // Clone the template
        const loginTemplate = document.getElementById('tmpl-tile-grid-jupyter-notebook-login-required-modal');
        if (!loginTemplate) {
            return;
        }
        const loginHTML = loginTemplate.content.cloneNode(true);

        // Set unique ID for this modal
        const modalDiv = loginHTML.querySelector('.modal');
        modalDiv.id = `jupyter-login-required-modal-${this.tile.tileId}`;

        // Get references to buttons and links
        const modalBackground = loginHTML.querySelector('.modal-background');
        const deleteButton = loginHTML.querySelector('.delete');
        const loginLink = loginHTML.querySelector('.js-trigger-navbar-login');

        // Add event listeners to close modal
        modalBackground.addEventListener("click", () => {
            modalDiv.remove();
        });

        deleteButton.addEventListener("click", () => {
            modalDiv.remove();
        });

        // Add event listener to login link
        if (loginLink) {
            loginLink.addEventListener("click", (event) => {
                event.preventDefault();

                // Hide the modal
                modalDiv.classList.add("is-hidden");

                // Activate the navbar login dropdown
                const navbarLoginControls = document.getElementById("navbar-login-controls");
                if (navbarLoginControls) {
                    navbarLoginControls.classList.remove("is-hidden");

                    // Target the .not-logged-in dropdown and activate it
                    const notLoggedInDropdown = navbarLoginControls.querySelector('.not-logged-in');
                    if (notLoggedInDropdown) {
                        notLoggedInDropdown.classList.add('is-active');
                    }
                }

                // Put the cursor in the E-mail address field of the login form
                setTimeout(() => {
                    const emailInput = document.querySelector("#user-email");
                    if (emailInput) {
                        emailInput.focus();
                    }
                }, 100);
            });
        }

        // Add modal to DOM and make it active
        document.body.append(loginHTML);
        modalDiv.classList.add("is-active");

        // Close modal on escape key
        const closeOnEscape = (event) => {
            if (event.key === "Escape" && modalDiv.classList.contains("is-active")) {
                document.removeEventListener("keydown", closeOnEscape);
                modalDiv.remove();
            }
        };
        document.addEventListener("keydown", closeOnEscape);
    }

    /**
     * Launches a curated Jupyter notebook for the dataset in a new tab.
     *
     * @param {string} shareId - The share ID of the dataset.
     * @param {string} language - The notebook language ('python' or 'r').
     * @param {string} notebookId - The catalog id of the notebook to open.
     * @param {string[]} extraShareIds - Share IDs of other datasets to include.
     * @returns {Promise<boolean>} True if the notebook was opened.
     */
    async launchJupyterNotebook(shareId, language, notebookId = "getting_started", extraShareIds = []) {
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
    }

    /**
     * Adds dropdown information to a tile element.
     *
     * @param {HTMLElement} tileElement - The tile element to add dropdown information to.
     * @param {string} tileId - The ID of the tile.
     * @param {object} dataset - The dataset object containing information for the dropdown items.
     */
    addDropdownInformation(tileElement, tileId, dataset) {

        const dropdownMenu = tileElement.querySelector(`#${tileId} .dropdown-menu`);
        dropdownMenu.id = `dropdown-menu-${tileId}`;
        const dropdownContent = dropdownMenu.querySelector(".dropdown-content");
        const dropdownItems = dropdownContent.querySelectorAll('.dropdown-item');

        const shareId = dataset.share_id;
        const pubmedId = dataset.pubmed_id;
        const geoId = dataset.geo_id;
        const hasTarball = dataset.has_tarball;
        const hasH5ad = dataset.has_h5ad;
        const isDownloadable = dataset.is_downloadable;
        const links = dataset.links;

        for (const item of dropdownItems) {
            switch (item.dataset.tool) {
                case "display":
                    // Add event listener to dropdown item
                    item.addEventListener("click", (event) => {
                        // Create and open modal for all user and owner displays
                        this.renderChooseDisplayModal();    // TODO: Need to add after displays are retrieved
                        const modalElt = document.getElementById(`choose-display-modal-${this.tile.tileId}`);
                        openModal(modalElt);
                    });
                    break;
                case "info":
                    // Modal for dataset information
                    item.addEventListener("click", (event) => {
                        const existingModals = document.querySelectorAll('.js-infobox');
                        for (const modal of existingModals) {
                            modal.remove();
                        }
                        const modalHTML = this.createModalInfobox();
                        // Add modal to DOM
                        document.body.append(modalHTML);
                        const modalElt = document.getElementById(`infobox-modal-${this.tile.tileId}`);
                        openModal(modalElt);
                    });
                    break;
                case "publication":
                    // Link to publication if it exists
                    if (pubmedId) {
                        item.href = `http://www.ncbi.nlm.nih.gov/pubmed/?term=${pubmedId}`;
                    } else {
                        item.classList.add("is-hidden");
                    }
                    break;
                case "cite":
                    item.addEventListener("click", async (event) => {
                        let modalHTML;
                        if (pubmedId) {
                            modalHTML = this.createModalCitation(apiCallsMixin.fetchCitationFromPubmedId(pubmedId));
                        } else {
                            const citation = {
                                apa: Citation.APA(
                                    (dataset.contact_name ?? null) === null ? null : [ dataset.contact_name ], // if contact name is null or undefined, pass null to APA function, otherwise pass as array
                                    new Date(dataset.date_added).getFullYear(),
                                    dataset.title,
                                    dataset.share_id,
                                    new Date(),
                                    dataset.license ?? "AGPL-3" // default to AGPL-3 for now
                                )
                            };

                            modalHTML = this.createModalCitation(new Promise((res) => res(citation)));
                        }

                        // Add modal to DOM
                        document.body.append(modalHTML);
                        const modalElt = document.getElementById(`citation-modal-${this.tile.tileId}`);
                        openModal(modalElt);
                    });
                    break;
                case "geo":
                    // Link to GEO entry if it exists
                    if (geoId) {
                        item.href = `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=${geoId}`;
                    } else {
                        item.classList.add("is-hidden");
                    }
                    break;
                case "notes":
                    // Modal for notes
                    item.addEventListener("click", (event) => {
                        // Create and open modal for all user and owner displays
                        createToast("This feature is not yet implemented.", "is-warning");
                    });
                    break;
                case "share-groups":
                    // Only the dataset's owner or a site admin can share it with groups (the server checks this too)
                    if (dataset.is_owner || getCurrentUser()?.is_admin) {
                        item.addEventListener("click", (event) => {
                            event.preventDefault();
                            openGroupShareModal("dataset", dataset.id, dataset.title);
                        });
                    } else {
                        item.classList.add("is-hidden");
                    }
                    break;
                case "single-cell":
                    // Redirect to single-cell analysis workbench
                    if (hasH5ad) {
                        const url = `./sc_workbench.html?share_id=${shareId}`;
                        //const url = `./sc_workbench.html?dataset_id=${datasetId}`;
                        item.href = url;
                    } else {
                        item.classList.add("is-hidden");
                    }
                    break;
                case "compare":
                    // Redirect to comparison tool
                    if (hasH5ad) {
                        const url = `./compare_datasets.html?share_id=${shareId}`;
                        item.href = url;
                    } else {
                        item.classList.add("is-hidden");
                    }
                    break;
                case "single-gene":
                    // Redirect to single-gene curation tool
                    // TODO: It would be cool to pass in the gene symbol to the curation tool to auto-populate the gene symbol field
                    if (hasH5ad) {
                        const url = `./dataset_curator.html?share_id=${shareId}`;
                        item.href = url;
                    } else {
                        item.classList.add("is-hidden");
                    }
                    break;
                case "multi-gene":
                    // Redirect to multi-gene curation tool
                    // TODO: It would be cool to pass in the gene symbols to the curation tool to auto-populate the gene symbol field
                    if (hasH5ad) {
                        const url = `./multigene_curator.html?share_id=${shareId}`;
                        item.href = url;
                    } else {
                        item.classList.add("is-hidden");
                    }
                    break;
                case "jupyter-notebook":
                    // Open the curated notebook browser
                    if (hasH5ad) {
                        item.dataset.shareId = shareId;
                        item.onclick = (event) => {
                            event.preventDefault();
                            event.stopPropagation();
                            const datasetShareId = event.currentTarget?.dataset?.shareId;
                            if (!datasetShareId) {
                                createToast("Unable to determine dataset for Jupyter Notebook launch.", "is-danger");
                                return;
                            }
                            this.openJupyterNotebookBrowser(datasetShareId);
                        };
                        // Hide the item on portals that turned notebooks off. If the
                        // catalog can't be loaded, keep it; the browser explains the error.
                        getJupyterNotebookCatalog()
                            .then(({ enabled }) => { if (!enabled) item.classList.add("is-hidden"); })
                            .catch(() => {});
                    } else {
                        item.classList.add("is-hidden");
                    }
                    break;
                case "download-bundle":
                    // Download dataset bundle
                    if (hasTarball && isDownloadable) {
                        try {
                            const url = `./cgi/download_source_file.cgi?type=tarball&share_id=${shareId}`;
                            item.href = url;
                        } catch (error) {
                            logErrorInConsole(error);
                            createToast("An error occurred while trying to download the dataset bundle.");
                        }

                    } else {
                        item.classList.add("is-hidden");
                    }
                    break;
                case "download-h5ad":
                    // Download h5ad file
                    if (hasH5ad && isDownloadable) {
                        try {
                            const url = `./cgi/download_source_file.cgi?type=h5ad&share_id=${shareId}`;
                            item.href = url;
                        } catch (error) {
                            logErrorInConsole(error);
                            createToast("An error occurred while trying to download the h5ad file.");
                        }
                    } else {
                        item.classList.add("is-hidden");
                    }
                    break;
                case "download-image":
                    // Handled when plot type is known
                    item.classList.add("is-hidden");
                    break;
                case "download-projection":
                    // Handle if we know this is a projection run
                    item.classList.add("is-hidden");
                    break;
                case "download-metadata":
                    // Download metadata file
                    try {
                        const url = `./cgi/download_source_file.cgi?type=metadata&share_id=${shareId}`;
                        item.href = url;
                    } catch (error) {
                        logErrorInConsole(error);
                        createToast("An error occurred while trying to download the metadata file.");
                    }
                    break;
                default:
                    console.warn(`Unknown dropdown item ${item.dataset.tool} for dataset ${shareId}.`);
                    break;
            }

            // Remove "is-active" after click
            item.addEventListener("click", (event) => {
                const item = event.currentTarget;
                item.classList.remove("is-active");
            });
        }

        // Link downloads (bundle, h5ad, projection) get the metadata first, then the file at the link's current href.
        // ("download-image" handlers are set up when the plot type is known.)
        const metadataFirstTools = ["download-bundle", "download-h5ad", "download-projection"];
        for (const item of dropdownItems) {
            if (!metadataFirstTools.includes(item.dataset.tool)) continue;
            item.addEventListener("click", async (event) => {
                event.preventDefault();
                const url = event.currentTarget.href;
                await downloadWithMetadata(shareId, () => triggerUrlDownload(url));
            });
        }

        // Add links to the dropdown above the download-bundle item
        if (links.length) {
            const downloadBundle = dropdownContent.querySelector('.dropdown-item[data-tool="download-bundle"]');
            // create new download-item for each link
            for (const link of links) {
                const linkTemplate = document.getElementById('tmpl-tile-grid-dropdown-link');
                const linkHTML = linkTemplate.content.cloneNode(true);

                const linkItem = linkHTML.querySelector('.dropdown-item');
                const linkLabel = linkHTML.querySelector('.link-label');
                const linkA = linkHTML.querySelector('a');

                linkItem.classList.add(`dataset-link-${link.resource}`);    // In case there is custom CSS for this link
                linkA.href = link.url;
                linkLabel.textContent = link.label;

                downloadBundle.insertAdjacentElement("beforebegin", linkItem);
            }

            // add divider between links and download items
            const divider = document.createElement("hr");
            divider.classList.add("dropdown-divider");
            downloadBundle.insertAdjacentElement("beforebegin", divider);
        }

        if (this.isZoomed) {
            tileElement.querySelector('.js-expand-display').classList.add("is-hidden");
        } else {
            tileElement.querySelector('.js-shrink-display').classList.add("is-hidden");
        }
        tileElement.querySelector('.js-expand-display').addEventListener("click", async (event) => {
            // Apply a zoomed-in display
            document.getElementById("result-panel-grid").classList.add("is-hidden");
            document.getElementById("zoomed-panel-grid").replaceChildren();
            document.getElementById("zoomed-panel-grid").classList.remove("is-hidden");

            this.parentTileGrid.zoomId = this.tile.tileId; // Set the zoomed display ID in the parent tile grid
            // Apply single tile grid
            await this.parentTileGrid.applySingleTileGrid(this, document.getElementById("zoomed-panel-grid"), true, this.projectR);

        });
        tileElement.querySelector('.js-shrink-display').addEventListener("click", (event) => {
            // Revert back to "#result-panel-grid" display
            document.getElementById("result-panel-grid").classList.remove("is-hidden");
            document.getElementById("zoomed-panel-grid").classList.add("is-hidden");

            this.parentTileGrid.zoomId = null; // Clear the zoomed display ID in the parent tile grid

            // Trigger resize event for Plotly plots.
            // Resizing in the "expanded" view will also resize the "condensed" plots.
            window.dispatchEvent(new Event('resize'));

        });

        // Add event listener to dropdown trigger
        tileElement.querySelector("button.dropdown-trigger").addEventListener("click", (event) => {
            const item = event.currentTarget;
            if (!item.classList.contains('dropdown-trigger')) {
                return;
            }
            // close other dropdowns
            for (const dropdown of document.querySelectorAll('#result-panel-grid .dropdown')) {
                if (item !== dropdown.querySelector('.dropdown-trigger')) {
                    dropdown.classList.remove('is-active');
                }
            };

            item.closest(".dropdown").classList.toggle('is-active');
        });

        // Click off dropdown to close
        document.addEventListener('click', (event) => {
            if (!event.target.closest('.dropdown')) {
                for (const dropdown of document.querySelectorAll('#result-panel-grid .dropdown')) {
                    dropdown.classList.remove('is-active');
                }
            }
        });
    }

    /**
     * Adds a modal display section title to the specified element.
     *
     * @param {HTMLElement} element - The element to which the title will be added.
     * @param {string} titleText - The text content of the title.
     */
    addModalDisplaySectionTitle(element, titleText) {
        if (!element.children.length) {
            return;
        }
        const title = document.createElement("p");
        title.classList.add("has-text-weight-bold", "is-underlined", "column", "is-full");
        title.textContent = titleText;
        element.prepend(title);
    }

    /**
     * Creates the HTML for the modal used in the tile grid to choose display options.
     * @returns {DocumentFragment} The HTML fragment representing the modal.
     */
    createModalHTML() {
        const modalTemplate = document.getElementById('tmpl-tile-grid-choose-display-modal');
        const modalHTML = modalTemplate.content.cloneNode(true);

        const modalDiv = modalHTML.querySelector('.modal');
        modalDiv.id = `choose-display-modal-${this.tile.tileId}`;

        return modalHTML;
    }

    /**
     * Creates a modal infobox for the tile.
     * @returns {DocumentFragment} The cloned infobox HTML.
     */
    createModalInfobox() {
        const infoboxTemplate = document.getElementById('tmpl-tile-infobox');
        const infoboxHTML = infoboxTemplate.content.cloneNode(true);

        const modalDiv = infoboxHTML.querySelector('.modal');
        modalDiv.id = `infobox-modal-${this.tile.tileId}`;

        modalDiv.querySelector('.modal-card-body .js-infobox-title').textContent = this.dataset.title;
        modalDiv.querySelector('.modal-card-body .js-infobox-ldesc').innerHTML = this.dataset.ldesc;

        // Some .js-infobox-ldesc may have embedded table data. If so, need to display this properly
        const tableElts = modalDiv.querySelectorAll('.modal-card-body .js-infobox-ldesc table');
        for (const tableElt of tableElts) {
            tableElt.classList.add("table", "is-fullwidth");
        }


        // Link to the dataset's gene list (plain text, new tab)
        const geneListElt = modalDiv.querySelector('.modal-card-body .js-infobox-gene-list');
        if (hasGeneList(this.dataset)) {
            geneListElt.querySelector('.js-infobox-gene-list-link').href = getDatasetGeneListUrl(this.dataset.id);
        } else {
            geneListElt.remove();
        }

        const img = modalDiv.querySelector('.modal-card-body .js-infobox-schematic');
        if (this.dataset.schematic_image) {
            img.src = this.dataset.schematic_image;
        } else {
            // remove image element
            img.remove();
        }

        // Close button event listener
        const closeButton = modalDiv.querySelector(".delete");
        closeButton.addEventListener("click", (event) => {
            closeModal(modalDiv);
        });
        const modalBackground = modalDiv.querySelector(".modal-background");
        modalBackground.addEventListener("click", (event) => {
            closeModal(modalDiv);
        });

        return infoboxHTML;
    }

    /*
     * Creates a modal for displaying citation information for the dataset. The citation information is loaded asynchronously from a promise, and the modal includes functionality to switch between different citation formats (e.g., MLA, gEAR) and to copy the citation to the clipboard.
     */
    createModalCitation(citationPromise) {
        const modalTemplate = document.getElementById("tmpl-tile-grid-citation-modal");
        const modalHTML = modalTemplate.content.cloneNode(true);

        const modalDiv = modalHTML.querySelector('.modal');
        modalDiv.id = `citation-modal-${this.tile.tileId}`;

        modalHTML.querySelector(".modal-card-body .js-citation-content").textContent = "Loading citation information...";

        citationPromise.then((citation) => {
            const modal = document.getElementById(`citation-modal-${this.tile.tileId}`);

            modal.querySelector(".modal-card-body .js-citation-content").innerHTML = (citation.apa ?? citation.apa).format;

            // Copy button
            modal.querySelector(".modal-card-foot .js-citation-copy").addEventListener("click", (event) => {
                const item = new ClipboardItem({
                    "text/plain": new Blob([citation.apa.orig], { type: "text/plain" }),
                    "text/html": new Blob([citation.apa.format], { type: "text/html" })
                });
                navigator.clipboard.write([item]).then(() => {
                    createToast(`Citation copied to clipboard!`, "is-success");
                }).catch((error) => {
                    logErrorInConsole(error);
                    createToast("Failed to copy citation to clipboard.", "is-danger");
                });
            });
        });

        // Close button event listener
        const closeButton = modalDiv.querySelector(".delete");
        closeButton.addEventListener("click", (event) => {
            closeModal(modalDiv);
        });
        const modalBackground = modalDiv.querySelector(".modal-background");
        modalBackground.addEventListener("click", (event) => {
            closeModal(modalDiv);
        });
        return modalHTML;
    }

    /**
     * Retrieves all displays from the dataset based on the type of tile grid.
     *
     * @returns {Object} An object containing user displays and owner displays.
     */
    getAllDisplays() {
        const filterKey = this.type === "single" ? "gene_symbol" : "gene_symbols";
        const userDisplays = this.dataset.userDisplays.filter((d) => d.plotly_config.hasOwnProperty(filterKey));
        const ownerDisplays = this.dataset.ownerDisplays.filter((d) => d.plotly_config.hasOwnProperty(filterKey));

        if (this.type === "single") {
            // Add userGoslingDisplays to userDisplays...
            // (skipping those already included because their config has a gene_symbol)
            const userGoslingDisplays = this.dataset.userDisplays.filter((d) => d.plot_type === "gosling" && !userDisplays.includes(d));
            const ownerGoslingDisplays = this.dataset.ownerDisplays.filter((d) => d.plot_type === "gosling" && !ownerDisplays.includes(d));
            userDisplays.push(...userGoslingDisplays);
            ownerDisplays.push(...ownerGoslingDisplays);
        }

        return { userDisplays, ownerDisplays };
    }

    /**
     * Removes existing modals from the document.
     */
    removeExistingModals() {
        const existingModals = document.querySelectorAll('.js-choose-display-modal');
        for (const modal of existingModals) {
            modal.remove();
        }
    }

    /**
     * Renders a modal to choose a display from the user or owner display lists.
     *
     * @returns {void}
     */
    renderChooseDisplayModal() {

        this.removeExistingModals();
        const modalHTML = this.createModalHTML();
        const modalDiv = modalHTML.querySelector('.modal');

        this.addDatasetTitleToModal(modalHTML);

        const { userDisplays, ownerDisplays } = this.getAllDisplays();

        const modalContent = modalHTML.querySelector('.modal-content');
        // Add user and owner displays
        const userDisplaysElt = modalContent.querySelector(".js-modal-user-displays");
        userDisplaysElt.replaceChildren();
        const ownerDisplaysElt = modalContent.querySelector(".js-modal-owner-displays");
        ownerDisplaysElt.replaceChildren();

        // Did it this way so we didn't have to pass async/await up the chain
        Promise.allSettled([
            this.renderChooseDisplayModalDisplays(userDisplays, userDisplaysElt),
            this.renderChooseDisplayModalDisplays(ownerDisplays, ownerDisplaysElt)
        ]).then(() => {

            this.addModalDisplaySectionTitle(userDisplaysElt, "Your Displays");
            this.addModalDisplaySectionTitle(ownerDisplaysElt, "Displays by Dataset Owner");


            const currentDisplayElt = modalContent.querySelector(`.js-modal-display[data-display-id="${this.currentDisplayId}"]`);

            // remove tag from all other displays
            const allDisplayElts = modalContent.querySelectorAll(".js-modal-display");
            for (const displayElt of allDisplayElts) {
                displayElt.classList.remove("is-selected");
            }

            // add tag to the currently selected display
            if (currentDisplayElt) {
                currentDisplayElt.classList.add("is-selected");
            }

            // Add event listeners to all display elements to render the display
            for (const displayElt of allDisplayElts) {
                displayElt.addEventListener("click", (event) => {
                    const displayElement = event.currentTarget;
                    const displayId = parseInt(displayElement.dataset.displayId);
                    // A chosen spatial display should open at its own saved view, not the current page's view
                    clearSpatialViewState(this.dataset.id);
                    // Render display
                    if (!this.svgScoringMethod) this.svgScoringMethod = "gene";
                    this.renderDisplay(this.geneInput, displayId, this.svgScoringMethod);

                    // Close modal
                    closeModal(modalDiv);
                });
            }
        });


        // Close button event listener
        const closeButton = modalDiv.querySelector(".modal-close");
        closeButton.addEventListener("click", (event) => {
            closeModal(modalDiv);
        });
        const modalBackground = modalDiv.querySelector(".modal-background");
        modalBackground.addEventListener("click", (event) => {
            closeModal(modalDiv);
        });

        // Add modal to DOM
        document.body.append(modalHTML);

    }

    /**
     * Renders the choose display modal with the given displays.
     *
     * @param {Array} displays - The array of displays to render.
     * @param {HTMLElement} displayElt - The element to append the rendered displays to.
     * @returns {Promise<void>} - A promise that resolves when the rendering is complete.
     */
    async renderChooseDisplayModalDisplays(displays, displayElt) {
        const displayTemplate = document.getElementById('tmpl-tile-grid-choose-display-modal-display');
        // Add user displays
        for (const display of displays) {
            const displayHTML = displayTemplate.content.cloneNode(true);

            const displayElement = displayHTML.querySelector('.js-modal-display');
            displayElement.dataset.displayId = display.id;
            displayElement.dataset.datasetId = this.dataset.id;

            // Add display image
            let displayUrl = "";
            try {
                // NOTE: SVGs are colorless
                displayUrl = await apiCallsMixin.fetchDatasetDisplayImage(this.dataset.id, display.id);
            } catch (error) {
                logErrorInConsole(error);
                // Realistically we should try to plot, but I assume most saved displays will have an image present.
                displayUrl = "/img/dataset_previews/missing.png";
                if (display.plot_type === "gosling") {
                    displayUrl = "/img/dataset_previews/gosling.png";
                } else if (display.plot_type === "epiviz") {
                    // Epiviz is no longer supported.  Do not render display.
                    continue
                }
            }

            const displayImage = displayElement.querySelector('figure > img');
            displayImage.src = displayUrl;

            // Add tag indicating plot type
            const displayType = displayElement.querySelector('.js-modal-display-type');
            displayType.textContent = getPlotTypeLabel(display.plot_type);

            // Name the display; saved Gosling views also get their panels and ranges, as they all share one preview image.
            // Every Gosling card keeps room for the two panel lines (blank for upload defaults) so the images line up.
            const isGosling = display.plot_type === "gosling";
            const session = isGosling ? describeGoslingSession(display.plotly_config) : null;
            setDisplayCardText(displayElement, display.label, session?.lines, session?.full, isGosling ? 2 : 0);

            displayElt.append(displayHTML);
        }
    }

    /**
     * Renders the display for a given gene symbol.
     * @param {string} geneSymbolInput - The gene symbol(s) to render the display for.
     * @param {string|null} displayId - The ID of the display to render. If null, the default display ID will be used.
     * @param {string} [svgScoringMethod="user_defined"] - The SVG scoring method to use.
     * @param {number|null} [minclip=null] - The minimum expression value to clip, if applicable.
     * @throws {Error} If geneSymbol is not provided.
     * @returns {Promise<void>} A promise that resolves when the display is rendered.
     */
    async renderDisplay(geneSymbolInput, displayId=null, svgScoringMethod="user_defined", minclip=null) {
        if (!geneSymbolInput) {
            throw new Error("Gene symbol or symbols are required to render this display.");
        }

        // Store gene symbol for future use (i.e. changing display, etc.)
        // Since this method manipulates the geneSymbolInput, we need to store the original input
        this.geneInput = geneSymbolInput;

        // Clear info about the previous display. renderSVG() sets this.svg again if the new display is an SVG,
        // so pages do not try to rescore an SVG that is no longer shown.
        this.currentPlotType = null;
        this.svg = null;

        // Clear inline styles that a previous display type (spatial, gosling) set on this tile
        this.resetTileStyles();
        // Stop routing Gosling location events to the previous display
        clearGoslingTile(this.tile.tileId);

        createCardMessage(this.tile.tileId, "info", "Loading display...");

        if (displayId === null) {
            displayId = this.currentDisplayId;  // this should be the defaultDisplayId
        };

        // For use for zoomed-in views
        this.currentDisplayId = displayId;

        geneSymbolInput = this.type === "single" ? geneSymbolInput[0] : geneSymbolInput;

        this.svgScoringMethod = svgScoringMethod;

        this.resetAbortController();
        const otherOpts = {}
        if (this.controller) {
            otherOpts.signal = this.controller.signal;
        }

        const filterKey = this.type === "single" ? "gene_symbol" : "gene_symbols";

        // find the display config in the user or owner display lists
        let userDisplay = this.dataset.userDisplays.find((d) => d.id === displayId && d.plotly_config.hasOwnProperty(filterKey));
        let ownerDisplay = this.dataset.ownerDisplays.find((d) => d.id === displayId && d.plotly_config.hasOwnProperty(filterKey));

        // There is a chance this display is a member of a dataset collection
        // but not owned by the current user or dataset owner (i.e. curator account made it)
        let layouts = [];
        if (this.parentTileGrid.layout) {
            layouts = this.type === "single" ? this.parentTileGrid.layout.single : this.parentTileGrid.layout.multi;
        }
        const layoutDisplay = layouts.find((d) => JSON.parse(d).display_id === displayId);

        // Try osling display if no plotly display was found
        if (this.type === "single") {
            if (!userDisplay) userDisplay = this.dataset.userDisplays.find((d) => d.id === displayId && ["gosling"].includes(d.plot_type));

            if (!ownerDisplay) ownerDisplay = this.dataset.ownerDisplays.find((d) => d.id === displayId && ["gosling"].includes(d.plot_type));
        }

        // add console warning if default display id was not found in the user or owner display lists
        if (!userDisplay && !ownerDisplay && !layoutDisplay) {

            if (this.currentDisplayId) {
                // This can happen if the display ID for a layout member is owned by a different user that is not the dataset owner.
                console.warn(`Selected display id '${this.currentDisplayId}' for dataset '${this.dataset.title}' was not found. Will show first available.`);
            } else {
                console.warn(`Default display for dataset '${this.dataset.title}' was not found. Will show first available.`);
            }

            // last chance... if still no display config (i.e default display was not found), then use the first display config
            if (!userDisplay) userDisplay = this.dataset.userDisplays.find((d) => d.plotly_config.hasOwnProperty(filterKey));
            if (!ownerDisplay) ownerDisplay = this.dataset.ownerDisplays.find((d) => d.plotly_config.hasOwnProperty(filterKey));
        }

        // if the display config was not found, then do not render
        if (!userDisplay && !ownerDisplay && !layoutDisplay) {
            console.warn(`Display config for dataset ${this.dataset.title} was not found.`)

            // If the dataset is spatial, we can still render a spatial panel
            if (this.dataset.dtype === "spatial") {
                console.info("Rendering configless spatial panel display.");


                const display = {
                    plot_type: "spatial_panel",
                    plotly_config: {
                        gene_symbol: geneSymbolInput,
                    }
                };

                // if projection ran, add the projection info to the plotly config
                if (this.projectR.modeEnabled && this.projectR.projectionId) {
                    display.plotly_config.projection_id = this.projectR.projectionId;
                }

                if (minclip !== null) {
                    display.plotly_config.expression_min_clip = minclip;
                }

                const {render, download} = this.getDisplayHandlers(display);
                await render(otherOpts);
                this.bindDownloadImage(download);
                return;
            }


            // Let the user know that the display config was not found
            const message = `This dataset has no viewable curations for this view. Create a new curation in the ${this.type === "single" ? "Single-gene" : "Multi-gene"} Curator to view this dataset.`;
            createCardMessage(this.tile.tileId, "warning", message);
            return;
        }

        // if the display config was found, then render
        let display = userDisplay || ownerDisplay;

        // if the display is a layout member, then need to retrieve the actual display
        if (!display) {
            console.warn(`Shown display for dataset ${this.dataset.title} is coming from a dataset collection member that was not owned by the current user or dataset owner.`)
            const layoutDisplayId = JSON.parse(layoutDisplay).display_id;
            display = await apiCallsMixin.fetchDisplay(layoutDisplayId);
        }

        this.currentDisplayId = display.id;

        // Use the current name for legacy plot types (e.g. "tsne" -> "tsne_static"); unknown types are kept as-is
        display.plot_type = normalizePlotType(display.plot_type) ?? display.plot_type;
        this.currentPlotType = display.plot_type;

        // Add gene or genes to plot config
        if (this.type === "multi") {
            display.plotly_config.gene_symbols = geneSymbolInput;
        } else {
            display.plotly_config.gene_symbol = geneSymbolInput;
        }

        if (minclip !== null) {
            display.plotly_config.expression_min_clip = minclip;
        }

        // if projection ran, add the projection info to the plotly config
        if (this.projectR.modeEnabled && this.projectR.projectionId) {
            display.plotly_config.projection_id = this.projectR.projectionId;

            if (this.dataset.is_downloadable) {
                const downloadProjection = document.querySelector(`#tile-${this.tile.tileId} .dropdown-item[data-tool="download-projection"]`);
                downloadProjection.classList.remove("is-hidden");
                try {
                    const url = `./cgi/download_projection.cgi?projection_id=${this.projectR.projectionId}&share_id=${this.dataset.share_id}`;
                    downloadProjection.href = url;
                } catch (error) {
                    logErrorInConsole(error);
                    createToast("An error occurred while trying to download the projection output.");
                }
            }
        }

        // Render based on plot type, then point the "Download image" menu item at this display
        try {
            const handlers = this.getDisplayHandlers(display);
            if (!handlers) {
                throw new Error(`Display config for dataset ${this.dataset.id} has an invalid plot type ${display.plot_type}.`);
            }
            await handlers.render(otherOpts);
            this.bindDownloadImage(handlers.download);
        } catch (error) {
            // we want to ensure other plots load even if one fails
            logErrorInConsole(error);
            // Fill in card-image with error message
            createCardMessage(this.tile.tileId, "danger", error.message);
        }

        // Let the page know this tile's display changed (e.g. to show/hide SVG-only controls)
        document.dispatchEvent(new CustomEvent("tile-display-rendered", {
            detail: { tileId: this.tile.tileId, plotType: this.currentPlotType }
        }));
    }

    /**
     * Returns the render and download functions for a display's plot type.
     *
     * @param {Object} display - The display object.
     * @returns {{render: function(Object): Promise<void>, download: function(): Promise<void>}|null}
     *     render takes the request options (e.g. an abort signal). Null if the plot type is not supported.
     */
    getDisplayHandlers(display) {
        // The plot-type registry (/plot_types.json) says which backend draws each plot type
        const family = getPlotTypeFamily(display.plot_type);

        if (family === "plotly") {
            return {
                render: (otherOpts) => this.renderPlotlyDisplay(display, otherOpts),
                download: () => this.downloadPlotlyImage(display),
            };
        }
        if (family === "scanpy") {
            return {
                render: (otherOpts) => this.renderScanpyDisplay(display, false, otherOpts),
                download: () => this.downloadScanpyImage(display, false),
            };
        }
        if (family === "svg") {
            return {
                render: (otherOpts) => this.renderSVG(display, this.svgScoringMethod, otherOpts),
                download: () => this.downloadSVG(display),
            };
        }
        if (family === "spatial") {
            return {
                render: (otherOpts) => this.renderSpatialPanelDisplay(display, otherOpts),
                download: () => downloadSpatialHTML(this.dataset.share_id, display.plotly_config.gene_symbol),
            };
        }
        if (family === "gosling") {
            return {
                render: async (otherOpts) => {
                    // Single-dataset views show the whole Gosling embedding, so lift this tile's max-height.
                    // Only this tile is changed; changing the grid's rows would resize every other tile mid-render.
                    if (this.parentTileGrid.type === "dataset") {
                        const tileElement = document.getElementById(`tile-${this.tile.tileId}`);
                        if (tileElement) tileElement.style.maxHeight = "none";
                    }
                    await this.renderGoslingDisplay(display, otherOpts);
                },
                download: () => this.downloadGoslingPNG(display),
            };
        }
        if (this.type === "multi") {
            if (family === "mg_scanpy") {
                return {
                    render: (otherOpts) => this.renderScanpyDisplay(display, true, otherOpts),
                    download: () => this.downloadScanpyImage(display, true),
                };
            }
            return {
                render: (otherOpts) => this.renderMultiGeneDisplay(display, otherOpts),
                download: () => this.downloadPlotlyImage(display, true),
            };
        }
        return null;
    }

    /**
     * Shows the tile's "Download image" menu item and makes it download the current display.
     *
     * @param {function(): Promise<void>} downloadFn - Downloads the current display.
     */
    bindDownloadImage(downloadFn) {
        const downloadImage = document.querySelector(`#tile-${this.tile.tileId} .dropdown-item[data-tool="download-image"]`);
        if (!downloadImage) return;

        // Replace the menu item to drop the previous display's click listener. Otherwise, after switching
        // displays, one click would download every display shown so far. Source -> https://stackoverflow.com/a/9251864
        const newDownloadImage = downloadImage.cloneNode(true);
        downloadImage.parentNode.replaceChild(newDownloadImage, downloadImage);

        newDownloadImage.classList.remove("is-hidden");
        newDownloadImage.addEventListener("click", async () => {
            try {
                await downloadWithMetadata(this.dataset.share_id, downloadFn);
            } catch (error) {
                // e.g. the server could not export the image
                logErrorInConsole(error);
                const serverMessage = error?.response?.data?.message;
                createToast(`The image could not be downloaded${serverMessage ? ` (${serverMessage})` : ""}. Please contact the gEAR team if this continues.`);
            }
        });
    }

    /**
     * Renders the Gosling-based display.
     *
     * @param {Object} display - The display object.
     * @param {Object} otherOpts - Other options.
     * @returns {Promise<void>} - A promise that resolves when the rendering is complete.
     * @throws {Error} - If there is an error fetching the data or rendering the plot.
     */
    async renderGoslingDisplay(display, otherOpts) {
        const datasetId = display.dataset_id;
        const plotConfig = display.plotly_config;
        const zoom = this.isZoomed;

        let embedFn = null;
        try {
            embedFn = await loadGoslingEmbed();
        } catch (err) {
            logErrorInConsole(err);
            createCardMessage(this.tile.tileId, "danger", "Could not load Gosling viewer.");
            return;
        }

        const plotContainer = document.querySelector(`#tile-${this.tile.tileId} .card-image`);
        if (!plotContainer) return; // tile was removed before data was returned
        plotContainer.replaceChildren();    // erase plot
        createCardMessage(this.tile.tileId, "info", "Loading epigenome display...");

        // Saved ranges to reopen at, if this display is a saved view
        const session = resolveGoslingSession(plotConfig, plotConfig.gene_symbol, zoom);

        let data;
        try {
            data = await apiCallsMixin.fetchGoslingDisplay(datasetId, plotConfig, zoom, otherOpts, session)
            if (data?.success < 1) {
                const message = data?.message || "Failed to fetch Gosling display data.";
                throw new Error(message);
            }
        } catch (error) {
            logErrorInConsole(error);
            const message = error?.message || "An error occurred while fetching the Gosling display data.";
            createCardMessage(this.tile.tileId, "danger", message);
            return;
        }

        // spec is a JSON string which needs to be a JSON object
        const spec = (typeof data.spec === "string") ? JSON.parse(data.spec) : data.spec;

        try {
            // Store the Gosling API for later use (e.g. PNG download)
            this.goslingApi = await renderGoslingPlot(embedFn, plotContainer, spec, {
                tileId: this.tile.tileId,
                zoom,
                position: data.position,
                hicFound: data?.hic_found || false,
                assembly: plotConfig.assembly,
                hubUrl: plotConfig.hubUrl,
                initialRegions: data?.regions || {},
                panelBGene: session.panelBGene,
                onSave: apiCallsMixin.sessionId ? (opts) => this.saveGoslingView(display, opts) : null,
            });
        } catch (error) {
            logErrorInConsole(error);
            createCardMessage(this.tile.tileId, "danger", "An error occurred while rendering the Gosling display.");
        }
    }

    /**
     * Saves the current Gosling view as a new display for this user. The tile keeps showing the
     * current display; the new one is added to the dataset's display list so it can be chosen.
     *
     * @param {Object} display - The display being shown.
     * @param {Object} opts - From the "Save display" form.
     * @param {string} opts.label - Name for the new display.
     * @param {boolean} opts.makeDefault - True to make it the user's default display for the dataset.
     * @param {Object} opts.state - The current view ({panelA, panelB, panelBGene}).
     * @returns {Promise<void>}
     */
    async saveGoslingView(display, { label, makeDefault, state }) {
        const plotConfig = buildGoslingSessionConfig(display.plotly_config, display.plotly_config.gene_symbol, state);
        const newDisplay = await saveGoslingSession({ datasetId: display.dataset_id, label, makeDefault, plotConfig });
        if (!newDisplay) return;
        // The zoomed tile shares its dataset object with the grid tile, so both see the new display
        this.dataset.userDisplays?.push(newDisplay);
    }

    /**
     * Downloads the current Gosling plot as a PNG file.
     *
     * This method checks if the Gosling API is available and then exports the plot
     * as a PNG image. The downloaded file is named using the dataset's share ID
     * and the gene symbol from the display configuration. If the Gosling API is
     * not available or an error occurs during the export, a toast notification
     * is displayed to inform the user.
     *
     * @param {Object} display - The display object containing the plot configuration.
     * @param {Object} display.plotly_config - The Plotly configuration object.
     * @param {string} display.plotly_config.gene_symbol - The gene symbol used in the plot.
     *
     * @throws Will log an error to the console and display a toast notification if the export fails.
     */
    async downloadGoslingPNG(display) {
        if (!this.goslingApi) {
            createToast("Gosling plot is not available for download.");
            return;
        }

        const shareId = this.dataset.share_id;
        const geneSymbol = display.plotly_config.gene_symbol;

        this.goslingApi.exportPng();    // exports as "gosling_visualization.png"
    }

    /**
     * Renders the multi-gene display.
     *
     * @param {Object} display - The display object.
     * @param {Object} otherOpts - Other options.
     * @returns {Promise<void>} - A promise that resolves when the rendering is complete.
     * @throws {Error} - If there is an error fetching the data or rendering the plot.
     */
    async renderMultiGeneDisplay(display, otherOpts) {

        const datasetId = display.dataset_id;
        // Create analysis object if it exists.  Also supports legacy "analysis_id" string
        const analysisObj = display.plotly_config.analysis_id ? {id: display.plotly_config.analysis_id} : display.plotly_config.analysis || null;
        const plotType = display.plot_type;
        const plotConfig = display.plotly_config;

        let data;
        // Get data and set up the image area
        try {
            data = await apiCallsMixin.fetchMgPlotlyData(datasetId, analysisObj, plotType, plotConfig, otherOpts);
            if (data?.success < 1) {
                throw new Error (data?.message ? data.message : "Unknown error.")
            }
        }
        catch (error) {
            data = error?.response?.data;
            if (data?.success < 1) {
                createCardMessage(this.tile.tileId, "danger", `Error showing plot: ${data.message}`);
            }
            throw error;
        }
        const {plot_json: plotJson} = data;

        const plotContainer = document.querySelector(`#tile-${this.tile.tileId} .card-image`);
        if (!plotContainer) return; // tile was removed before data was returned
        plotContainer.replaceChildren();    // erase plot

        // NOTE: Plot initially is created to a default width but is responsive.
        // Noticed container within our "column" will make full-width go beyond the screen
        const plotlyPreview = document.createElement("div");
        plotlyPreview.classList.add("container");
        plotlyPreview.id = `tile-${this.tile.tileId}-plotly-preview`;
        plotContainer.append(plotlyPreview);
        Plotly.purge(plotlyPreview.id); // clear old Plotly plots

        if (!plotJson) {
            console.warn(`Could not retrieve plot information for dataset display ${display.id}. Cannot make plot.`);
            return;
        }

        // Update plot with custom plot config stuff stored in plot-display-config.js
        const expressionDisplayConf = postPlotlyConfig.expression;
        const customConfig = getPlotlyDisplayUpdates(expressionDisplayConf, plotType, "config");
        Plotly.newPlot(plotlyPreview.id , plotJson.data, plotJson.layout, customConfig);
        // ! Occasionally get a "something went wrong with axis scaling" error. This seems to arise if the colorbar is too small

        const customLayout = getPlotlyDisplayUpdates(expressionDisplayConf, plotType, "layout");
        Plotly.relayout(plotlyPreview.id , customLayout);

        // Attach tooltips for any truncated axis labels
        attachAxisLabelTooltips(plotlyPreview.id);

        this.plotlyDiv = plotlyPreview.id;

        // Add some WCAG accessibility features to the plotly div
        const plotlyDiv = document.getElementById(this.plotlyDiv);
        if (!plotlyDiv) {
            return;
        }
        plotlyDiv.setAttribute("role", "img");

        const plotLabel = plotType.replace("_dynamic", "");
        let altText = `${plotLabel} plot in dataset '${this.dataset.title}'`;
        if (display.plotly_config.projection_id) {
            altText += "projected into "
            altText += "multiple patterns";
        } else {
            const numGenes = display.plotly_config.gene_symbols.length;
            altText += `using (${numGenes}) genes`;
        }
        // TODO add extra condition information
        plotlyDiv.setAttribute("alt", altText);
    }

    /**
     * Renders a Plotly display on the tile grid.
     *
     * @param {Object} display - The display object containing the plotly configuration.
     * @param {Object} otherOpts - Additional options for rendering the plotly display.
     * @returns {Promise<void>} - A promise that resolves when the plotly display is rendered.
     * @throws {Error} - If there is an error fetching the plotly data or rendering the plot.
     */
    async renderPlotlyDisplay(display, otherOpts) {
        const datasetId = display.dataset_id;
        // Create analysis object if it exists.  Also supports legacy "analysis_id" string
        const analysisObj = display.plotly_config.analysis_id ? {id: display.plotly_config.analysis_id} : display.plotly_config.analysis || null;
        const plotType = display.plot_type;
        const plotConfig = display.plotly_config;

        // Get data and set up the image area
        const data = await apiCallsMixin.fetchPlotlyData(datasetId, analysisObj, plotType, plotConfig, otherOpts);
        if (data?.success < 1) {
            throw new Error (data?.message ? data.message : "Unknown error.")
        }
        const {plot_json: plotJson} = data;

        const plotContainer = document.querySelector(`#tile-${this.tile.tileId} .card-image`);
        if (!plotContainer) return; // tile was removed before data was returned
        plotContainer.replaceChildren();    // erase plot

        // NOTE: Plot initially is created to a default width but is responsive.
        // Noticed container within our "column" will make full-width go beyond the screen
        const plotlyPreview = document.createElement("div");
        plotlyPreview.classList.add("container");
        plotlyPreview.id = `tile-${this.tile.tileId}-plotly-preview`;
        plotContainer.append(plotlyPreview);
        Plotly.purge(plotlyPreview.id); // clear old Plotly plots

        if (!plotJson) {
            console.warn(`Could not retrieve plot information for dataset display ${display.id}. Cannot make plot.`);
            return;
        }
        // Update plot with custom plot config stuff stored in plot-display-config.js
        const expressionDisplayConf = postPlotlyConfig.expression;
        const customConfig = getPlotlyDisplayUpdates(expressionDisplayConf, plotType, "config");
        Plotly.newPlot(plotlyPreview.id, plotJson.data, plotJson.layout, customConfig);
        const customLayout = getPlotlyDisplayUpdates(expressionDisplayConf, plotType, "layout");
        Plotly.relayout(plotlyPreview.id, customLayout);

        if (plotType === "scatter3d") {
            scale3dMarkersToPlotHeight(plotlyPreview.id);
        }

        // Attach tooltips for any truncated axis labels
        attachAxisLabelTooltips(plotlyPreview.id);

        this.plotlyDiv = plotlyPreview.id;
        // Add some WCAG accessibility features to the plotly div
        const plotlyDiv = document.getElementById(this.plotlyDiv);
        if (!plotlyDiv) {
            return;
        }
        plotlyDiv.setAttribute("role", "img");

        const plotLabel = plotType.replace("_dynamic", "");
        let altText = `${plotLabel} plot in dataset '${this.dataset.title}'`;
        if (display.plotly_config.projection_id) {
            altText += "projected into "
            altText += `pattern ${display.plotly_config.gene_symbol}`;
        } else {
            altText += `using gene ${display.plotly_config.gene_symbol}`;
        }
        // TODO add extra condition information
        plotlyDiv.setAttribute("alt", altText);

    }

    /**
     * Downloads the current Plotly plot as an image.
     *
     * @async
     * @param {Object} display - The display object containing information about the dataset and plot configuration.
     * @param {boolean} [isMultigene=false] - Indicates if the display is for multiple genes.
     * @returns {Promise<void>} - A promise that resolves when the image is downloaded.
     * @throws {Error} - If the image retrieval is unsuccessful or encounters an unknown error.
     */
    async downloadPlotlyImage(display, isMultigene=false) {
        const datasetId = display.dataset_id;
        // Create analysis object if it exists.  Also supports legacy "analysis_id" string
        const analysisObj = display.plotly_config.analysis_id ? {id: display.plotly_config.analysis_id} : display.plotly_config.analysis || null;
        const plotType = display.plot_type;
        // Copy the config so the download options below do not leak into later renders of this tile
        const plotConfig = structuredClone(display.plotly_config);

        // Used in building the downloadable file name
        const geneSymbol = isMultigene ? "multigene" : plotConfig.gene_symbol;
        const shareId = this.dataset.share_id;

        // add return image to the plot config so that the API returns the image for download
        plotConfig.return_image = true;

        // The server rebuilds 3D plots with the default camera, so send the view the user rotated to
        const camera = document.getElementById(this.plotlyDiv)?.layout?.scene?.camera;
        if (plotType === "scatter3d" && camera) {
            const customProps = plotConfig.custom_props || {};
            plotConfig.custom_props = {
                ...customProps,
                layout: {...customProps.layout, scene: {...customProps.layout?.scene, camera}}
            };
        }

        const func = isMultigene ? apiCallsMixin.fetchMgPlotlyData : apiCallsMixin.fetchPlotlyData;

        const data = await func(datasetId, analysisObj, plotType, plotConfig);

        const {image, image_format} = data;
        if (!image) {
            console.warn(`Could not retrieve downloadable image for dataset display ${display.id}.`);
            return;
        }

        const imageFormat = image_format || "webp"; // default to webp if not provided
        const blob = await fetch(`data:image/${imageFormat};base64,${image}`).then(r => r.blob());
        const download = URL.createObjectURL(blob);

        // create a hidden element that will be clicked to download the PNG
        const hiddenLink = document.createElement('a');
        document.body.appendChild(hiddenLink);
        hiddenLink.classList.add("is-hidden");

        // download URL
        hiddenLink.download = `${shareId}_${geneSymbol}_${display.plot_type}.${imageFormat}`;
        hiddenLink.href = download;

        hiddenLink.setAttribute('target', '_blank');

        // click the hidden link to download the PNG
        hiddenLink.click();

        // save memory (but breaks download)
        URL.revokeObjectURL(download);
        hiddenLink.remove();

    }

    /**
     * Renders the Scanpy display on the tile grid.
     *
     * @param {Object} display - The display object containing the dataset and plot information.
     * @param {boolean} [isMultigene=false] - Indicates if the display is for multiple genes.
     * @param {Object} otherOpts - Additional options for rendering the display.
     * @returns {Promise<void>} - A promise that resolves when the display is rendered.
     * @throws {Error} - If there is an error fetching the image data or if the image data is not available.
     */
    async renderScanpyDisplay(display, isMultigene=false, otherOpts) {

        const datasetId = display.dataset_id;
        // Create analysis object if it exists.  Also supports legacy "analysis_id" string
        const analysisObj = display.plotly_config.analysis_id ? {id: display.plotly_config.analysis_id} : display.plotly_config.analysis || null;
        const plotType = display.plot_type;
        const plotConfig = display.plotly_config;

        const plotContainer = document.querySelector(`#tile-${this.tile.tileId} .card-image`);
        if (!plotContainer) return; // tile was removed before data was returned
        plotContainer.replaceChildren();    // erase plot

        const tsnePreview = document.createElement("img");
        tsnePreview.classList.add("image", "is-fullwidth");
        tsnePreview.id = `tile-${this.tile.tileId}-tsne-preview`;
        plotContainer.append(tsnePreview);

        const func = isMultigene ? apiCallsMixin.fetchMgTsneImage : apiCallsMixin.fetchTsneImage;


        const data = await func(datasetId, analysisObj, plotType, plotConfig, otherOpts);
        if (data?.success < 1) {
            throw new Error (data?.message ? data.message : "Unknown error.")
        }
        const {image, image_format} = data;

        if (!image) {
            console.warn(`Could not retrieve plot image for dataset display ${display.id}. Cannot make plot.`);
            return;
        }

        const imageFormat = image_format || "webp"; // default to webp if not provided
        const blob = await fetch(`data:image/${imageFormat};base64,${image}`).then(r => r.blob());

        // decode base64 image and set as src
        tsnePreview.src = URL.createObjectURL(blob);

       // Generate alt text based on gene symbol(s) and a few key plotly_config parameters
        let altText = "";

        const plotLabel = plotType.replace("_static", "");
        altText += `${plotLabel} plot in dataset '${this.dataset.title}' `;

        if (display.plotly_config.projection_id) {
            altText += "projected into "
            altText += isMultigene ? "multiple patterns" : `pattern ${display.plotly_config.gene_symbol}`;
        } else if (isMultigene) {
            const numGenes = display.plotly_config.gene_symbols.length;
            altText += `using (${numGenes}) genes`;
        } else {
            altText += `using gene ${display.plotly_config.gene_symbol}`;
        }

        // Add legend color information if it exists
        if (display.plotly_config.colorize_legend_by) {
            altText += ` with legend colored by ${display.plotly_config.colorize_legend_by}`;
        }

        tsnePreview.alt = altText

        return;
    }


    /**
     * Retrieves an image for a given display and initiates its download.
     *
     * @async
     * @param {Object} display - The display object containing information about the dataset and plot configuration.
     * @param {boolean} [isMultigene=false] - Indicates if the display is for multiple genes.
     * @returns {Promise<void>} - A promise that resolves when the image is downloaded.
     * @throws {Error} - If the image retrieval is unsuccessful or encounters an unknown error.
     */
    async downloadScanpyImage(display, isMultigene=false) {
        const datasetId = display.dataset_id;
        // Create analysis object if it exists.  Also supports legacy "analysis_id" string
        const analysisObj = display.analysis_id ? {id: display.analysis_id} : display.analysis || null;
        const plotType = display.plot_type;
        const geneSymbol = isMultigene ? "multigene" : display.plotly_config.gene_symbol;
        const shareId = this.dataset.share_id;

        // deep copy plotly_config to avoid modifying the original
        const plotConfig = JSON.parse(JSON.stringify(display.plotly_config));
        plotConfig.high_dpi = true;

        const func = isMultigene ? apiCallsMixin.fetchMgTsneImage : apiCallsMixin.fetchTsneImage;

        const data = await func(datasetId, analysisObj, plotType, plotConfig);
        if (data?.success < 1) {
            throw new Error (data?.message ? data.message : "Unknown error.")
        }
        const {image, image_format} = data;
        if (!image) {
            console.warn(`Could not retrieve downloadable image for dataset display ${display.id}.`);
            return;
        }

        const imageFormat = image_format || "webp"; // default to webp if not provided
        const blob = await fetch(`data:image/${imageFormat};base64,${image}`).then(r => r.blob());
        const download = URL.createObjectURL(blob);

        // create a hidden element that will be clicked to download the PNG
        const hiddenLink = document.createElement('a');
        document.body.appendChild(hiddenLink);
        hiddenLink.classList.add("is-hidden");

        // download URL
        hiddenLink.download = `${shareId}_${geneSymbol}_${display.plot_type}.${imageFormat}`;
        hiddenLink.href = download;

        hiddenLink.setAttribute('target', '_blank');

        // click the hidden link to download the PDF
        hiddenLink.click();

        // save memory (but breaks download)
        URL.revokeObjectURL(download);
        hiddenLink.remove();
    }


    /**
     * Renders an SVG for the display.
     *
     * @param {Object} display - The display object.
     * @param {string} [svgScoringMethod="user_defined"] - The SVG scoring method.
     * @param {Object} otherOpts - Other options.
     * @returns {Promise<void>} - A promise that resolves when the SVG is rendered.
     * @throws {Error} - If there is an error rendering the SVG.
     */
    async renderSVG(display, svgScoringMethod="user_defined", otherOpts) {
        const datasetId = display.dataset_id;
        const plotConfig = display.plotly_config;
        const {gene_symbol: geneSymbol, projection_id: projectionId, expression_min_clip: expressionMinClip, colorscale} = plotConfig;

        const vmin = colorscale?.vmin || null;
        const vmax = colorscale?.vmax || null;

        const data = await apiCallsMixin.fetchSvgData(datasetId, geneSymbol, vmax, vmin, projectionId, expressionMinClip, otherOpts)
        if (data?.success < 1) {
            throw new Error (data?.message ? data.message : "Unknown error.")
        }

        this.svg = {
            data,
            plot_config: plotConfig,
            gene_symbol: geneSymbol,
        }

        this.updateSVGDisplay(svgScoringMethod);
    }

    /**
     * Downloads the current SVG plot as an SVG file.
     *
     * @param {Object} display - The display configuration object containing plot details.
     * @returns {Promise<void>} Resolves when the download is initiated, or shows a toast if the SVG is unavailable.
     */
    async downloadSVG(display) {
        const shareId = this.dataset.share_id;
        const geneSymbol = display.plotly_config.gene_symbol;

        // get the svg element and serialize it for download
        const svgDiv = document.querySelector(`#tile-${this.tile.tileId} .card-image`);
        const serializer = new XMLSerializer();
        let svgSource = serializer.serializeToString(svgDiv);
        if (!svgSource.match(/^<svg[^>]+xmlns="http:\/\/www.w3.org\/2000\/svg"/)) {
        svgSource = svgSource.replace(/^<svg/, '<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink"');
        }
        const blob = new Blob([svgSource], { type: "image/svg+xml;charset=utf-8" });
        // create a hidden element that will be clicked to download the PNG
        const hiddenLink = document.createElement("a");
        const download = URL.createObjectURL(blob);
        // download URL

        hiddenLink.download = `${shareId}_${geneSymbol}_${this.svgScoringMethod}_scoring.svg`;
        hiddenLink.href = download;

        hiddenLink.setAttribute('target', '_blank');

        // click the hidden link to download the PNG
        hiddenLink.click();

        // save memory (but breaks download)
        URL.revokeObjectURL(download);
        hiddenLink.remove();
    }

    /**
     * Updates the SVG display for a specific tile by clearing the existing plot
     * and applying a new color scheme based on the provided scoring method.
     *
     * @async
     * @param {string} svgScoringMethod - The scoring method to be used for coloring the SVG.
     * @returns {void} This function does not return a value.
     */
    updateSVGDisplay(svgScoringMethod) {
        const containerId = `tile-${this.tile.tileId}`;
        const selector = `#${containerId} .card-image`;
        const plotContainer = document.querySelector(selector);
        if (!plotContainer) return; // tile was removed before data was returned
        plotContainer.replaceChildren();    // erase plot

        const data = this.svg.data;
        const config = this.svg.plot_config;

        const containerInfo = {
            containerId,    // just name
            imageContainer: selector,   // just name
            outerContainer: `#${containerId}.card`, // Use selector

        }

        colorSVG(data, this.dataset.id, config, containerInfo, svgScoringMethod);
    }

    /**
     * Renders a spatial panel display.
     *
     * @param {Object} display - The display object.
     * @param {Object} otherOpts - Request options (e.g. an abort signal).
     * @returns {Promise<void>}
     */
    async renderSpatialPanelDisplay(display, otherOpts) {
        const tileId = this.tile.tileId;
        const cardImage = document.querySelector(`#tile-${tileId} .card-image`);
        if (!cardImage) return; // tile was removed

        await renderSpatialPanel(cardImage, display.plotly_config, {
            tileId,
            datasetId: this.dataset.id,
            isZoomed: this.isZoomed,
            isMultigene: this.type === "multi",
            showCardMessage: (level, message) => createCardMessage(tileId, level, message),
        }, otherOpts);
    }

    /**
     * Resets the AbortController and cancels any previous axios requests.
     * Creates a new AbortController for a new set of frames.
     */
    resetAbortController() {
        if (this.controller && !this.projectR.performingProjection) {
            this.controller.abort(); // Cancel any previous axios requests (such as drawing plots for a previous dataset)
        }
        this.controller = new AbortController(); // Create new controller for new set of frames

    }

    /**
     * Clears inline styles that display-specific renderers set on this tile, so they do not carry
     * over when the tile shows a different display type. The .card-image height is left alone,
     * since resizeCardImage() and renderOrthologDropdown() manage it.
     */
    resetTileStyles() {
        const tileElement = document.getElementById(`tile-${this.tile.tileId}`);
        if (!tileElement) return;
        tileElement.style.maxHeight = "";    // set for gosling displays

        const cardImage = tileElement.querySelector(".card-image");
        if (!cardImage) return;
        // set for spatial panel displays
        for (const prop of ["display", "width", "minHeight", "position"]) {
            cardImage.style[prop] = "";
        }
    }

    /**
     * Resizes the card image based on the sibling card header height.
     */
    resizeCardImage() {
        // SAdkins - I think this affects the current message in .card-image, clearing it out.

        const cardImage = document.querySelector(`#tile-${this.tile.tileId} .card-image`);
        // resize based on the sibling .card-header height
        const cardHeader = document.querySelector(`#tile-${this.tile.tileId} .card-header`);
        const cardExtras = document.querySelector(`#tile-${this.tile.tileId} .js-card-extras`); // this is used in projections
        let offsetHeight = cardHeader.offsetHeight;
        if (cardExtras) {
            offsetHeight += cardExtras.offsetHeight;
        }
        cardImage.style.height = `calc(100% - ${offsetHeight}px)`;

        this.cardImgHeight = cardImage.offsetHeight; // store the height for later use
        this.cardImgWidth = cardImage.offsetWidth; // store the width for later use
    }
}


/**
 * Retrieves updates and additions to the plot from the plot-display-config JS object.
 *
 * @param {Object[]} plotConfObj - The plot configuration object.
 * @param {string} plotType - The type of plot.
 * @param {string} category - The category of updates to retrieve.
 * @returns {Object} - The updates and additions to the plot.
 */
const getPlotlyDisplayUpdates = (plotConfObj, plotType, category) => {
    let updates = {};
    for (const idx in plotConfObj) {
        const conf = plotConfObj[idx];
        // Get config (data and/or layout info) for the plot type chosen, if it exists
        if (conf.plot_type == "all" || conf.plot_type == plotType) {
            const update = category in conf ? conf[category] : {};
            updates = {...updates, ...update};    // Merge updates
        }
    }
    return updates;
}

/**
 * Shrinks the markers of a 3D scatter plot to suit the plot's height.
 *
 * 3D marker sizes are in screen pixels, and curators pick them while looking at the curator preview,
 * which is about 80% of the window height (see the "curator" layout in plot-display-config.js).
 * A shorter expression tile would look crowded at the same size, so markers are scaled by
 * plot height / curator preview height, between 0.4 and 1.
 *
 * @param {string} plotDivId - The ID of the rendered Plotly div.
 */
const scale3dMarkersToPlotHeight = (plotDivId) => {
    const plotDiv = document.getElementById(plotDivId);
    if (!plotDiv?.data?.length) return;

    const curatorPlotHeight = window.innerHeight * 0.8;
    const scale = Math.min(1, Math.max(0.4, plotDiv.clientHeight / curatorPlotHeight));
    if (scale === 1) return;

    // A constant size is a number, kept at 2px or more so points stay visible.
    // Sizes by group are an array drawn relative to marker.sizeref (a bigger sizeref gives smaller
    // markers), and their marker.sizemin already keeps them visible.
    const MIN_MARKER_SIZE = 2;
    const hasConstantSize = typeof plotDiv.data[0].marker?.size === "number";
    const update = hasConstantSize
        ? { "marker.size": plotDiv.data.map((trace) => Math.max(MIN_MARKER_SIZE, trace.marker.size * scale)) }
        : { "marker.sizeref": plotDiv.data.map((trace) => (trace.marker?.sizeref ?? 1) / scale) };
    Plotly.restyle(plotDiv, update);
}

/**
 * Creates a card message for a tile.
 *
 * @param {string} tileId - The ID of the dataset tile.
 * @param {string} level - The level of the message to apply to Bulma CSS class (e.g., "info", "warning", "danger").
 * @param {string} message - The message to be displayed in the card.
 * @param {string} [id] - The ID of the message element.
 */
const createCardMessage = (tileId, level, message, id) => {
    const cardContent = document.querySelector(`#tile-${tileId} .card-image`);
    cardContent.replaceChildren();
    const messageElt = document.createElement("p");
    if (id) {
        messageElt.id = `tile-${tileId}-${id}`;
    }
    const textLevel = `has-text-${level}-dark`;
    const bgLevel = `has-background-${level}-light`;
    messageElt.classList.add(textLevel, bgLevel, "p-2", "m-2", "has-text-weight-bold");
    messageElt.textContent = message;
    cardContent.append(messageElt);
}
