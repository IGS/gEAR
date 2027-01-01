// I use camelCase for my variable/function names to adhere to JS style standards
// Exception being functions that do fetch calls, so we can use JS destructuring on the payload

'use strict';

import { apiCallsMixin, createToast, initCommonUI, logErrorInConsole, trigger } from "./common.v2.js";
import { curatorCommon } from "./curator_common.js";
import { postPlotlyConfig } from "./helpers/plot-display-config.js";
import { colorSVG } from "./helpers/dataset-svg-fxns.js";
import { getPlotTypeFamily, normalizePlotType } from "./helpers/plot-types.js";
import { SINGLE_GENE_SCANPY_DEFAULTS } from "./helpers/curator-config-defaults.js";


curatorCommon.setIsMultigene(0);

let geneAutocomplete = null;
let genePostAutocomplete = null;
let selectedGene = null;
let allColumns = [];


// Plotly axis series selects. A series may only be chosen on one axis at a time.
const AXIS_SERIES_CLASSES = ["js-plotly-x-axis", "js-plotly-y-axis", "js-plotly-z-axis"];

// Plotly config settings that only apply to 3D scatter plots
const Z_AXIS_PROPS = ["z_axis", "z_title", "z_min", "z_max", "hide_z_labels"];

// Plotly booleans the API treats as false when missing, so a false value does not need to be saved
const FALSE_BY_DEFAULT_PROPS = ["hide_x_labels", "hide_y_labels", "hide_z_labels", "hide_legend", "jitter", "reverse_palette"];

/**
 * Represents a PlotlyHandler, a class that handles Plotly plots.
 * @class
 * @extends curatorCommon.PlotHandler
 */
class PlotlyHandler extends curatorCommon.PlotHandler {
    constructor(plotType) {
        super();
        this.plotType = plotType;
        this.apiPlotType = plotType;
    }

    classElt2Prop = {
        "js-plotly-x-axis": "x_axis"
        , "js-plotly-y-axis": "y_axis"
        , "js-plotly-z-axis": "z_axis"
        , "js-plotly-label": "point_label"
        , "js-plotly-hide-x-ticks": "hide_x_labels"
        , "js-plotly-hide-y-ticks": "hide_y_labels"
        , "js-plotly-hide-z-ticks": "hide_z_labels"
        , "js-plotly-color": "color_name"
        , "js-plotly-size": "size_by_group"
        , "js-plotly-facet-row": "facet_row"
        , "js-plotly-facet-col": "facet_col"
        , "js-plotly-x-title": "x_title"
        , "js-plotly-y-title": "y_title"
        , "js-plotly-z-title": "z_title"
        , "js-plotly-x-min": "x_min"
        , "js-plotly-y-min": "y_min"
        , "js-plotly-z-min": "z_min"
        , "js-plotly-x-max": "x_max"
        , "js-plotly-y-max": "y_max"
        , "js-plotly-z-max": "z_max"
        , "js-plotly-hide-legend": "hide_legend"
        , "js-plotly-add-jitter": "jitter"
        , "js-plotly-marker-size": "marker_size"
        , "js-plotly-color-palette": "color_palette"
        , "js-plotly-reverse-palette": "reverse_palette"
        , "js-plotly-vmin": "vmin"
        , "js-plotly-vmax": "vmax"
    };

    configProp2ClassElt = Object.fromEntries(Object.entries(this.classElt2Prop).map(([key, value]) => [value, key]));

    plotConfig = {};  // Plot config that is passed to API

    /**
     * Clones the display based on the provided configuration.
     *
     * @param {Object} config - The configuration object.
     */
    cloneDisplay(config) {
        // plotly plots
        for (const prop in config) {
            curatorCommon.setPlotEltValueFromConfig(this.configProp2ClassElt[prop], config[prop]);
        }

        // Handle order
        if (config["order"]) {
            for (const series in config["order"]) {
                const order = config["order"][series];
                // sort "levels" series by order
                const levels = curatorCommon.getLevels();
                if (!levels[series]) continue;   // too many categories to have a level list to sort
                levels[series].sort((a, b) => order.indexOf(a) - order.indexOf(b));
                curatorCommon.renderOrderSortableSeries(series);
            }

            document.getElementById("order-section").classList.remove("is-hidden");
        }

        // Handle filters
        if (config["obs_filters"]) {
            curatorCommon.getFacetWidget().filters = config["obs_filters"];
        }

        // Handle colors
        if (config["colors"]) {
            // do nothing if color_name is not set
            if (!config["color_name"]) return;

            try {
                const series = config["color_name"];
                curatorCommon.renderColorPicker(series);
                for (const group in config["colors"]) {
                    const color = config["colors"][group];
                    const colorField = document.getElementById(`${group}-color`);
                    if (colorField) {
                        colorField.value = color;
                    } else {
                        // Optionally log or handle missing field
                        console.warn(`Color field for group "${group}" not found.`);
                    }
                }
            } catch (error) {
                console.error(error);
                // pass
            }
        }

        if (config["color_palette"]) {
            curatorCommon.setSelectBoxByValue("color-palette-post", config["color_palette"]);
        }

        // Handle vlines
        if (config["vlines"]) {
            const vLinesBody = document.getElementById("vlines-body");
            const vlineField = document.querySelector(".js-plotly-vline-field");
            // For each vline object create and populate a new vline field
            for (const vlineObj in config["vlines"]) {
                const newVlineField = vlineField.cloneNode(true);
                newVlineField.querySelector(":scope .js-vline-pos").value = vlineObj["vl_pos"];
                newVlineField.querySelector(":scope .js-vline-style-select select").value = vlineObj["vl_style"];
                vLinesBody.prepend(newVlineField);
            }
        }
    }

    /**
     * Creates a plot using the provided dataset ID and analysis object.
     * @param {string} datasetId - The ID of the dataset.
     * @param {Object} analysisObj - The analysis object.
     * @returns {void}
     */
    async createPlot(datasetId, analysisObj) {
        // Get data and set up the image area
        let plotJson;
        try {
            const data = await fetchPlotlyData(datasetId, analysisObj, this.apiPlotType, this.plotConfig);
            ({ plot_json: plotJson } = data);
        } catch (error) {
            return;
        }

        const plotContainer = document.getElementById("plot-container");
        plotContainer.replaceChildren();    // erase plot

        // NOTE: Plot initially is created to a default width but is responsive.
        // Noticed container within our "column" will make full-width go beyond the screen
        const plotlyPreview = document.createElement("div");
        plotlyPreview.classList.add("container", "is-max-desktop");
        plotlyPreview.id = "plotly-preview";
        plotContainer.append(plotlyPreview);
        Plotly.purge("plotly-preview"); // clear old Plotly plots

        if (!plotJson) {
            createToast("Could not retrieve plot information. Cannot make plot.");
            return;
        }
        // Update plot with custom plot config stuff stored in plot-display-config.js
        const curatorDisplayConf = postPlotlyConfig.curator;
        const custonConfig = curatorCommon.getPlotlyDisplayUpdates(curatorDisplayConf, this.plotType, "config");
        Plotly.newPlot("plotly-preview", plotJson.data, plotJson.layout, custonConfig);
        const custonLayout = curatorCommon.getPlotlyDisplayUpdates(curatorDisplayConf, this.plotType, "layout");
        Plotly.relayout("plotly-preview", custonLayout);

        addOvercrowdedSeriesWarning(plotContainer);

        // Trigger resize to make sure it fits in the container
        Plotly.Plots.resize(document.getElementById('plotly-preview'));

    }

    /**
     * Loads the plot HTML by replacing the content of prePlotOptionsElt and postPlotOptionsElt elements.
     * Populates advanced options for specific plot types.
     * @returns {Promise<void>} A promise that resolves when the plot HTML is loaded.
     */
    async loadPlotHtml() {
        const prePlotOptionsElt = document.getElementById("plot-options-collapsable");
        prePlotOptionsElt.replaceChildren();

        const postPlotOptionsElt = document.getElementById("post-plot-adjustments");
        postPlotOptionsElt.replaceChildren();

        prePlotOptionsElt.innerHTML = await curatorCommon.includeHtml("../include/plot_config/pre_plot/single_gene_plotly.html");
        postPlotOptionsElt.innerHTML = await curatorCommon.includeHtml("../include/plot_config/post_plot/single_gene_plotly.html");

        // populate advanced options for specific plot types
        const prePlotSpecificOptionsElt = document.getElementById("plot-specific-options");
        const postPlotSpecificOptionselt = document.getElementById("post-plot-specific-options");

        // Load color palette select options
        if (["violin"].includes(this.plotType)) {
            // TODO: Discrete scale should go to color mapping
            curatorCommon.loadColorscaleSelect(false);
        } else {
            curatorCommon.loadColorscaleSelect(true);
        }

        if (this.plotType === "scatter3d") {
            showZAxisOptions();
            return;
        }
        if (["scatter", "tsne_dyna"].includes(this.plotType)) {
            prePlotSpecificOptionsElt.innerHTML = await curatorCommon.includeHtml("../include/plot_config/pre_plot/advanced_scatter.html");
            postPlotSpecificOptionselt.innerHTML = await curatorCommon.includeHtml("../include/plot_config/post_plot/advanced_scatter.html");
            return;
        }
        if (this.plotType === "violin") {
            prePlotSpecificOptionsElt.innerHTML = await curatorCommon.includeHtml("../include/plot_config/pre_plot/advanced_violin.html");
            postPlotSpecificOptionselt.innerHTML = await curatorCommon.includeHtml("../include/plot_config/post_plot/advanced_violin.html");
            return;
        }
    }

    /**
     * Populates the plot configuration based on the current state of the dataset curator.
     */
    populatePlotConfig() {
        this.plotConfig = {};   // Reset plot config

        for (const classElt in this.classElt2Prop) {
            this.plotConfig[this.classElt2Prop[classElt]] = curatorCommon.getPlotConfigValueFromClassName(classElt);
        }

        // Small fix for tsne/umap dynamic plots
        if (this.plotType.toLowerCase() === "tsne_dyna") {
            this.apiPlotType = "tsne/umap_dynamic";
        }

        // Violin plots will error (from API) if color_palette is provided
        if (this.plotType.toLowerCase() === "violin") {
            this.plotConfig["color_palette"] = null;
        }

        // Filtered observation groups
        this.plotConfig["obs_filters"] = curatorCommon.getFacetWidget()?.filters || {};
        if (Object.keys(this.plotConfig["obs_filters"]).length === 0) {
            this.plotConfig["obs_filters"] = null;
        }

        // Get order
        this.plotConfig["order"] = curatorCommon.getPlotOrderFromSortable();
        if (!curatorCommon.getSortOrderChanged()) {
            // If no order was changed, set to null so API does not try to sort by the default order
            this.plotConfig["order"] = null;
        }

        // Get colors
        const colorElts = document.getElementsByClassName("js-plot-color");
        const colorSeries = document.getElementById("color-series-post").value;
        if (colorSeries && colorElts.length) {
            // Input is either color mapping or just the series
            this.plotConfig["colors"] = {};
            [...colorElts].map((field) => {
                const group = field.id.replace("-color", "");
                this.plotConfig["colors"][group] = field.value;
            });
        }

        // Get vlines
        const vlineFields = document.getElementsByClassName("js-plotly-vline-field");
        this.plotConfig["vlines"] = [...vlineFields].map((field) => {
            const vlinePos = field.querySelector(":scope .js-plotly-vline-pos").value;
            const vlineStyle = field.querySelector(":scope .js-plotly-vline-style-select select").value;
            // Return either objects or nothing (which will be filtered out)
            return vlinePos ? { "vl_pos": vlinePos, "vl_style": vlineStyle } : null;
        }).filter(x => x !== null);

        // Keep only settings that apply to this plot type, so they are not saved with the display
        this.plotConfig = pruneUnusedPlotlyConfig(this.plotType, this.plotConfig);
    }

    /**
     * Sets up the event for copying parameter values.
     * @async
     * @function curatorCommon.setupParamValueCopyEvent
     * @returns {Promise<void>}
     */
    async setupParamValueCopyEvent() {
        //pass
    }

    /**
     * Sets up plot-specific events.
     * @async
     * @function setupPlotSpecificEvents
     * @returns {Promise<void>}
     */
    async setupPlotSpecificEvents(datasetId) {
        await setupPlotlyOptions(datasetId);
    }

}

/**
 * Represents a ScanpyHandler class that extends curatorCommon.PlotHandler.
 * This class is responsible for creating and manipulating plots for a given dataset using the Scanpy analysis object.
 */
class ScanpyHandler extends curatorCommon.PlotHandler {
    constructor(plotType) {
        super();
        this.plotType = plotType;
        this.apiPlotType = plotType;
    }

    classElt2Prop = {
        "js-tsne-x-axis": "x_axis"
        , "js-tsne-y-axis": "y_axis"
        , "js-tsne-flip-x": "flip_x"
        , "js-tsne-flip-y": "flip_y"
        , "js-tsne-colorize-legend-by": "colorize_legend_by"
        , "js-tsne-plot-by-series": "plot_by_group"
        , "js-tsne-hide-group-nonmembers": "hide_group_nonmembers"
        , "js-tsne-enforce-equal-aspect": "enforce_equal_aspect"
        , "js-tsne-max-columns": "max_columns"
        , "js-tsne-skip-gene-plot": "skip_gene_plot"
        , "js-tsne-horizontal-legend": "horizontal_legend"
        , "js-tsne-marker-size": "marker_size"
        , "js-tsne-color-palette": "expression_palette"
        , "js-tsne-reverse-palette": "reverse_palette"
        , "js-tsne-make-zero-gray": "make_zero_gray"
        , "js-tsne-two-way-palette": "two_way_palette"
        , "js-tsne-center-around-median": "center_around_median"
        , "js-tsne-vmax": "vmax"
        , "js-tsne-vmin": "vmin"
    };

    configProp2ClassElt = Object.fromEntries(Object.entries(this.classElt2Prop).map(([key, value]) => [value, key]));

    plotConfig = {};  // Plot config that is passed to API

    /**
     * Clones the display based on the given configuration.
     * @param {Object} config - The configuration object.
     */
    cloneDisplay(config) {
        for (const prop in config) {
            curatorCommon.setPlotEltValueFromConfig(this.configProp2ClassElt[prop], config[prop]);
        }

        // Handle order
        if (config["order"]) {
            for (const series in config["order"]) {
                const order = config["order"][series];
                // sort "levels" series by order
                const levels = curatorCommon.getLevels();
                if (!levels[series]) continue;   // too many categories to have a level list to sort
                levels[series].sort((a, b) => order.indexOf(a) - order.indexOf(b));
                curatorCommon.renderOrderSortableSeries(series);
            }

            document.getElementById("order-section").classList.remove("is-hidden");
        }

        // Handle filters
        if (config["obs_filters"]) {
            curatorCommon.getFacetWidget().filters = config["obs_filters"];
        }

        // Restoring some disabled/checked elements in UI
        const plotBySeries = document.getElementsByClassName("js-tsne-plot-by-series");
        const hideGroupNonmembers = document.getElementsByClassName("js-tsne-hide-group-nonmembers");
        const maxColumns = document.getElementsByClassName('js-tsne-max-columns');
        const skipGenePlot = document.getElementsByClassName("js-tsne-skip-gene-plot");
        const horizontalLegend = document.getElementsByClassName("js-tsne-horizontal-legend");

        const catColumns = curatorCommon.getCatColumns();

        if (config["colorize_legend_by"]) {
            const series = config["colorize_legend_by"];

            // Plotting per group (and its column count) works with any colorized series, since the group series is chosen separately.
            // "Hide group nonmembers" is handled with the "plot_by_group" config below.
            for (const targetElt of [...plotBySeries, ...maxColumns]) {
                targetElt.disabled = false;
                curatorCommon.disableCheckboxLabel(targetElt, targetElt.disabled);
            }

            // Only categorical series have a legend to move
            for (const targetElt of [...horizontalLegend]) {
                targetElt.disabled = catColumns.includes(series) ? false : true;
                curatorCommon.disableCheckboxLabel(targetElt, targetElt.disabled);
            }

            // Handle colors
            if (config["colors"]) {
                curatorCommon.renderColorPicker(series);
                for (const group in config["colors"]) {
                    const color = config["colors"][group];
                    const colorField = document.getElementById(`${group}-color`);
                    if (colorField) {
                        colorField.value = color;
                    } else {
                        // Optionally log or handle missing field
                        console.warn(`Color field for group "${group}" not found.`);
                    }
                }
            }
        }

        if (config["expression_palette"]) {
            curatorCommon.setSelectBoxByValue("color-palette-post", config["expression_palette"]);
        }

        if (config["plot_by_group"]) {
            for (const targetElt of [...skipGenePlot]) {
                targetElt.disabled = true;
                targetElt.checked = false;
                curatorCommon.disableCheckboxLabel(targetElt, targetElt.disabled);
            }
            for (const targetElt of [...maxColumns, ...hideGroupNonmembers]) {
                targetElt.disabled = false;
            }
        } else {
            for (const targetElt of [...hideGroupNonmembers]) {
                targetElt.disabled = true;
                targetElt.checked = false;
                curatorCommon.disableCheckboxLabel(targetElt, targetElt.disabled);
            }
        }

        // If marker size is present, enable the override option
        if (config["marker_size"]) {
            for (const classElt of document.getElementsByClassName("js-tsne-marker-size")) {
                classElt.disabled = false;
            }
            for (const classElt of document.getElementsByClassName("js-tsne-override-marker-size")) {
                classElt.checked = true;
            }
        }

        // If skip gene plot is checked, disable the expression palette, reverse palette, and two-way palette
        if (config["skip_gene_plot"]) {
            for (const classElt of document.getElementsByClassName("js-tsne-color-palette")) {
                classElt.disabled = true;
            }
            for (const classElt of document.getElementsByClassName("js-tsne-reverse-palette")) {
                classElt.disabled = true;
                classElt.checked = false;
            }
            for (const classElt of document.getElementsByClassName("js-tsne-two-way-palette")) {
                classElt.disabled = true;
                classElt.checked = false;
            }
            // Disabled but left as saved, as when "skip gene plot" is ticked in the curator,
            // so re-saving the display does not change make_zero_gray
            for (const classElt of document.getElementsByClassName("js-tsne-make-zero-gray")) {
                classElt.disabled = true;
            }
            for(const classElt of document.getElementsByClassName("js-tsne-vmax")) {
                classElt.disabled = true;
            }
            for(const classElt of document.getElementsByClassName("js-tsne-vmin")) {
                classElt.disabled = true;
            }
        }
    }

    /**
     * Creates a plot for a given dataset using the provided analysis object.
     * @param {string} datasetId - The ID of the dataset.
     * @param {Object} analysisObj - The analysis object.
     * @returns {void}
     */
    async createPlot(datasetId, analysisObj) {
        let image;
        let image_format;
        try {
            const data = await fetchTsneImage(datasetId, analysisObj, this.apiPlotType, this.plotConfig);
            ({ image, image_format } = data);
        } catch (error) {
            console.error("Error fetching TSNE image:", error);
            return;
        }

        const plotContainer = document.getElementById("plot-container");
        plotContainer.replaceChildren();    // erase plot

        // Add a message saying the image dimensions will change when viewed in the gene expression page
        const dimensionMessage = document.createElement("div");
        dimensionMessage.innerHTML = "<strong>Note:</strong> The plot image may render differently when viewed in the gene expression page based on the dimensions of the display tile.";
        dimensionMessage.classList.add("notification", "is-info", "is-light");
        plotContainer.append(dimensionMessage);

        const tsnePreview = document.createElement("img");
        tsnePreview.classList.add("image");
        tsnePreview.id = "tsne-preview";
        plotContainer.append(tsnePreview);

        if (!image) {
            createToast("Could not retrieve plot image. Cannot make plot.");
            return;
        }
        const imageFormat = image_format ?? "webp";
        const blob = await fetch(`data:image/${imageFormat};base64,${image}`).then(r => r.blob());
        tsnePreview.src = URL.createObjectURL(blob);
        tsnePreview.onload = () => {
            // Revoke the object URL to free up memory
            URL.revokeObjectURL(tsnePreview.src);
        };
        return;

    }

    /**
     * Loads the plot HTML by replacing the content of prePlotOptionsElt and postPlotOptionsElt elements.
     * @returns {Promise<void>} A promise that resolves when the plot HTML is loaded.
     */
    async loadPlotHtml() {
        const prePlotOptionsElt = document.getElementById("plot-options-collapsable");
        prePlotOptionsElt.replaceChildren();

        const postPlotOptionsElt = document.getElementById("post-plot-adjustments");
        postPlotOptionsElt.replaceChildren();

        prePlotOptionsElt.innerHTML = await curatorCommon.includeHtml("../include/plot_config/pre_plot/tsne_static.html");
        postPlotOptionsElt.innerHTML = await curatorCommon.includeHtml("../include/plot_config/post_plot/tsne_static.html");

        curatorCommon.loadColorscaleSelect(true, true);
    }

    /**
     * Populates the plot configuration based on various elements and values.
     */
    populatePlotConfig() {
        this.plotConfig = {};   // Reset plot config

        for (const classElt in this.classElt2Prop) {
            this.plotConfig[this.classElt2Prop[classElt]] = curatorCommon.getPlotConfigValueFromClassName(classElt);
        }

        // Get order
        this.plotConfig["order"] = curatorCommon.getPlotOrderFromSortable();

        // Filtered observation groups
        this.plotConfig["obs_filters"] = curatorCommon.getFacetWidget()?.filters || {};
        if (Object.keys(this.plotConfig["obs_filters"]).length === 0) {
            this.plotConfig["obs_filters"] = null;
        }

        // Get colors
        const colorElts = document.getElementsByClassName("js-plot-color");
        const colorSeries = document.getElementById("colorize-legend-by-post").value;
        if (colorSeries && colorElts.length) {
            this.plotConfig["colors"] = {};
            [...colorElts].map((field) => {
                const group = field.id.replace("-color", "");
                this.plotConfig["colors"][group] = field.value;
            });
        }

        // If user did not want to have a colorized annotation, ensure it does not get passed to the scanpy code
        if (!(colorSeries)) {
            this.plotConfig["plot_by_group"] = null;
            this.plotConfig["max_columns"] = null;
            this.plotConfig["skip_gene_plot"] = false;
            this.plotConfig["horizontal_legend"] = false;
            this.plotConfig["hide_group_nonmembers"] = false;
        }

        // if no plot-by-group is selected, ensure max columns is not passed to the scanpy code
        if (!(document.getElementById("plot-by-group-series-post").value)) {
            this.plotConfig["max_columns"] = null;
            this.plotConfig["hide_group_nonmembers"] = false;
        }

        // If override marker size is not checked, ensure it does not get passed to the scanpy code
        if (!(document.getElementById("override-marker-size-post").checked)) {
            this.plotConfig["marker_size"] = null;
        }

        // If skip gene plot is checked, ensure expression palette, reverse palette, and two-way palette do not get passed to the scanpy code.
        // The palette is left out rather than sent as null, so the API uses its default (a null palette crashed the colorize panel, #1397)
        if (document.getElementById("skip-gene-plot-post").checked) {
            delete this.plotConfig["expression_palette"];
            this.plotConfig["reverse_palette"] = false;
            this.plotConfig["two_way_palette"] = false;
        }

        // Leave out settings that only repeat the API's default (#1380)
        this.plotConfig = curatorCommon.pruneDefaultConfig(this.plotConfig, SINGLE_GENE_SCANPY_DEFAULTS);
    }

    /**
     * Sets up the event for copying parameter values.
     * @returns {Promise<void>} A promise that resolves when the event setup is complete.
     */
    async setupParamValueCopyEvent() {
        //pass
    }

    /**
     * Sets up plot-specific events.
     * @returns {Promise<void>} A promise that resolves when the setup is complete.
     */
    async setupPlotSpecificEvents(datasetId) {
        await setupScanpyOptions(datasetId);
    }

}

/**
 * Represents a SvgHandler, a class that handles SVG plots.
 * @extends curatorCommon.PlotHandler
 */
class SvgHandler extends curatorCommon.PlotHandler {
    constructor() {
        super();
        this.plotType = "svg";
        this.apiPlotType = "svg";
    }

    // These do not get passed into the API call, but want to keep the same data structure for cloning display
    classElt2Prop = {
        "js-svg-low-color": "low_color"
        , "js-svg-mid-color": "mid_color"
        , "js-svg-high-color": "high_color"
        , "js-svg-vmin": "vmin"
        , "js-svg-vmax": "vmax"
    };

    configProp2ClassElt = Object.fromEntries(Object.entries(this.classElt2Prop).map(([key, value]) => [value, key]));

    plotConfig = { colors: {} };  // Plot config to color SVG

    /**
     * Clones the display based on the provided configuration.
     * @param {Object} config - The configuration object.
     */
    cloneDisplay(config) {
        // Props are in various dicts
        for (const prop in config.colors) {
            curatorCommon.setPlotEltValueFromConfig(this.configProp2ClassElt[prop], config.colors[prop]);
        }
        const colorscaleVals = config?.colorscale ?? {};
        for (const prop of Object.keys(colorscaleVals)) {
            curatorCommon.setPlotEltValueFromConfig(this.configProp2ClassElt[prop], colors[prop]);
        }

        // If a mid-level color was provided, ensure checkbox to enable it is checked (for aesthetics)
        if (config.colors?.mid_color) {
            for (const elt of document.getElementsByClassName("js-svg-enable-mid")) {
                elt.checked = true;
            }
        }

        // If the vmax or vmin was provided, ensure checkbox to enable custom scale is checked (for aesthetics)
        if (config?.colorscale?.vmax || config?.colorscale?.vmin) {
            for (const elt of document.getElementsByClassName("js-svg-enable-custom-scale")) {
                elt.checked = true;
            }
        }

    }

    /**
     * Creates a plot for a given dataset and gene symbol.
     * @param {string} datasetId - The ID of the dataset.
     * @returns {void}
     */
    async createPlot(datasetId) {
        let data;
        try {
            data = await fetchSvgData(datasetId, this.plotConfig);
        } catch (error) {
            return;
        }
        const plotContainer = document.getElementById("plot-container");
        plotContainer.replaceChildren();    // erase plot

        const containerInfo = {
            containerId: "plot-container",  // just name
            imageContainer: "#plot-container",   // Use selector
            outerContainer: "#plot-container",  // Use selector
        }

        const svgScoringMethod = document.getElementById("enable-custom-scale").checked ? "user_defined" : "gene";
        colorSVG(data, datasetId, this.plotConfig, containerInfo, svgScoringMethod);
    }

    /**
     * Loads the plot HTML and updates the DOM elements accordingly.
     * @returns {Promise<void>} A promise that resolves once the plot HTML is loaded and the DOM elements are updated.
     */
    async loadPlotHtml() {
        document.getElementById("facet-content").classList.add("is-hidden");
        document.getElementById("selected-facets").classList.add("is-hidden");

        const prePlotOptionsElt = document.getElementById("plot-options-collapsable");
        prePlotOptionsElt.replaceChildren();

        const postPlotOptionsElt = document.getElementById("post-plot-adjustments");
        postPlotOptionsElt.replaceChildren();

        prePlotOptionsElt.innerHTML = await curatorCommon.includeHtml("../include/plot_config/pre_plot/svg.html");
        postPlotOptionsElt.innerHTML = await curatorCommon.includeHtml("../include/plot_config/post_plot/svg.html");
    }

    /**
     * Populates the plot configuration with color values based on user input.
     */
    populatePlotConfig() {
        this.plotConfig["colors"] = {};   // Reset plot config
        this.plotConfig["colorscale"] = {};   // Reset colorscale config

        this.plotConfig["colors"]["low_color"] = document.getElementById("low-color")?.value;
        this.plotConfig["colors"]["mid_color"] = document.getElementById("mid-color")?.value;
        this.plotConfig["colors"]["high_color"] = document.getElementById("high-color")?.value;

        // If user did not choose a mid-color, set it as null instead of to black
        if (!(document.getElementById("enable-mid-color").checked)) {
            this.plotConfig["colors"]["mid_color"] = null;
        }

        // Get colorscale vmin/vmax if they are set
        this.plotConfig["colorscale"]["vmin"] = null;
        this.plotConfig["colorscale"]["vmax"] = null;
        if (document.getElementById("enable-custom-scale").checked) {
            if (document.getElementById("vmin")?.value) {
                this.plotConfig["colorscale"]["vmin"] = parseFloat(document.getElementById("vmin").value);
            } else {
                this.plotConfig["colorscale"]["vmin"] = 0;
            }
            // Don't know max gene expression yet for a "default".  Let API decide.
            if (document.getElementById("vmax")?.value) {
                this.plotConfig["colorscale"]["vmax"] = parseFloat(document.getElementById("vmax").value);
            }
        }

    }

    /**
     * Sets up an event listener for copying parameter values.
     * @returns {Promise<void>} A promise that resolves when the event listener is set up.
     */
    async setupParamValueCopyEvent() {
        curatorCommon.setupParamValueCopyEvent("js-svg-enable-mid");
        curatorCommon.setupParamValueCopyEvent("js-svg-enable-custom-scale");
    }

    /**
     * Sets up plot-specific events.
     */
    setupPlotSpecificEvents(datasetId) {
        setupSVGOptions();
    }
}

/**
 * Adds a warning message to the plot container if any categorical series value from a series in ".js-plot-req" has more than 20 groups.
 * This warning message alerts the user that the plot may be difficult to read or render properly.
 *
 * @param {HTMLElement} plotContainer - The container element where the warning message will be added.
 */
const addOvercrowdedSeriesWarning = (plotContainer) => {
    const plotlyReqSeries = document.getElementsByClassName("js-plot-req");
    const overcrowdedSeries = [...plotlyReqSeries].filter((series) => {
        const seriesValue = series.value;
        const levels = curatorCommon.getLevels();
        const truncatedLevels = curatorCommon.getTruncatedLevels();
        if (truncatedLevels.hasOwnProperty(seriesValue)) {
            return true;   // by definition >50 categories, over the 20-group threshold
        }
        if (!levels[seriesValue]) {
            return false;
        }
        const seriesGroups = levels[seriesValue];
        return seriesGroups.length > 20;
    });
    if (!overcrowdedSeries.length) {
        return;
    }
    const overcrowdedSeriesWarning = document.createElement("article");
    overcrowdedSeriesWarning.classList.add("message", "is-warning");
    overcrowdedSeriesWarning.id = "overcrowded-series-warning";
    overcrowdedSeriesWarning.innerHTML = `
            <div class="message-header">
                <p class="mb-0">Overcrowding Warning</p>
                <button class="delete" aria-label="delete"></button>
            </div>
            <div class="message-body">
                <strong>WARNING:</strong> One or more of the selected categorical series has more than 20 groups. This may cause the plot to be more difficult to read or render properly.
            </div>
        `;
    plotContainer.prepend(overcrowdedSeriesWarning);

    // Add event listener to delete button
    const deleteButton = document.getElementById("overcrowded-series-warning").querySelector(".delete");
    deleteButton.addEventListener("click", (event) => {
        event.target.parentElement.parentElement.remove();
    });
};

/**
 * Function to handle the selection of a gene.
 */
const chooseGene = (gene) => {

    if (!gene) {
        console.warn("No gene selected. Nothing downstream happens.");
        return;
    }

    selectedGene = gene;

    // Cannot plot if no gene is selected
    if (!validateGeneSelected()) {
        document.getElementById("gene-s-failed").classList.remove("is-hidden");
        document.getElementById("gene-s-success").classList.add("is-hidden");
        document.getElementById("current-gene").textContent = "";
        document.getElementById("current-gene-post").textContent = "";

        for (const plotBtn of document.getElementsByClassName("js-plot-btn")) {
            plotBtn.disabled = true;
        }
        return;
    }

    document.getElementById("gene-s-failed").classList.add("is-hidden");
    document.getElementById("gene-s-success").classList.remove("is-hidden");
    // Display current selected gene
    document.getElementById("current-gene-c").classList.remove("is-hidden");
    document.getElementById("current-gene").textContent = selectedGene;
    document.getElementById("current-gene-post").textContent = selectedGene;
    // Force validationcheck to see if plot button should be enabled
    const plotReqElt = document.querySelector(".js-plot-req");
    if (plotReqElt) {
        trigger(plotReqElt, "change");
    }
    document.getElementById("plot-options-s").click();
};
curatorCommon.registerChooseGenes(chooseGene);

/**
 * Creates an autocomplete instance.
 * @param {string} selector - The selector for the input element.
 * @param {Array} dataSource - The data source for autocomplete suggestions.
 * @param {Object} otherAutocomplete - The linked autocomplete instance.
 * @returns {Object} - The created autocomplete instance.
 */
const createAutocomplete = (selector, dataSource, otherAutocomplete) => {
    const autoCompleteJS = new autoComplete({
        linkedAutocomplete: otherAutocomplete,
        selector,
        placeHolder: "Enter a gene",
        data: {
            src: dataSource,
        },
        resultItem: {
            class: "dropdown-item",
            highlight: true,
        },
        resultsList: {
            class: "dropdown-content",
            element: (list, data) => {
                if (data.results.length) {
                    return;
                }
                // Create "No Results" message element
                const message = document.createElement("div");
                // Add class to the created element
                message.setAttribute("class", "no_result");
                // Add message text content
                message.innerHTML = `<span>Found No Results for "${data.query}"</span>`;
                // Append message element to the results list
                list.prepend(message);
            },
            noResults: true,
        },
        events: {
            input: {
                selection: (event) => {
                    // change the input value to the selected value
                    const selection = event.detail.selection.value;
                    autoCompleteJS.input.value = selection;
                    if (otherAutocomplete) {
                        otherAutocomplete.input.value = selection;
                    }
                    if (autoCompleteJS.linkedAutocomplete) {
                        autoCompleteJS.linkedAutocomplete.input.value = selection;
                    }
                    chooseGene(selection);
                }
            }
        }
    });
    return autoCompleteJS;
};

/**
 * Creates a plot based on the specified plot type.
 * @param {string} plotType - The type of plot to create.
 * @param {string} datasetId - The ID of the dataset.
 * @returns {Promise<void>} - A promise that resolves when the plot is created.
 */
const curatorSpecifcCreatePlot = async (plotType, datasetId, analysisObj) => {

    const plotStyle = curatorCommon.getPlotStyle();

    // Add gene or genes to plot config
    plotStyle.plotConfig["gene_symbol"] = selectedGene;

    // Call API route by plot type
    const family = getPlotTypeFamily(plotType);
    if (["plotly", "scanpy"].includes(family)) {
        await plotStyle.createPlot(datasetId, analysisObj);

    } else if (family === "svg") {
        await plotStyle.createPlot(datasetId);
    } else {
        console.warn(`Plot type ${plotType} selected for plotting is not a valid type.`);
        return;
    }
};
curatorCommon.registerCuratorSpecifcCreatePlot(curatorSpecifcCreatePlot);

/**
 * Callback function for curator specific dataset tree.
 * @returns {void}
 */
const curatorSpecifcDatasetTreeCallback = () => {
    document.getElementById("current-gene").textContent = "";
    document.getElementById("current-gene-post").textContent = "";
};
curatorCommon.registerCuratorSpecifcDatasetTreeCallback(curatorSpecifcDatasetTreeCallback);

/**
 * Updates the curator-specific navbar with the current page information.
 */
const curatorSpecificNavbarUpdates = () => {
    document.getElementById("page-header-label").textContent = "Single-gene Displays";
};
curatorCommon.registerCuratorSpecificNavbarUpdates(curatorSpecificNavbarUpdates);


/**
 * Returns a specific plot style handler based on the given plot type.
 * @param {string} plotType - The type of plot.
 * @returns {PlotlyHandler|ScanpyHandler|SvgHandler|null} - The plot style handler.
 */
const curatorSpecificPlotStyle = (plotType) => {
    // The plot-type registry (/plot_types.json) says which backend draws each plot type
    const family = getPlotTypeFamily(plotType);
    if (family === "plotly") {
        return new PlotlyHandler(plotType);
    } else if (family === "scanpy") {
        return new ScanpyHandler(plotType);
    } else if (family === "svg") {
        return new SvgHandler();
    } else {
        return null;
    }
};
curatorCommon.registerCuratorSpecificPlotStyle(curatorSpecificPlotStyle);

/**
 * Adjusts the plot type for the dataset curator.
 * @param {string} plotType - The original plot type.
 * @returns {string} - The adjusted plot type.
 */
const curatorSpecificPlotTypeAdjustments = (plotType) => {
    // Use the current name for legacy plot types (e.g. "tsne" -> "tsne_static")
    const name = normalizePlotType(plotType) ?? plotType;
    // The curator's plot-type menu uses "tsne_dyna" for tSNE/UMAP dynamic plots
    return name === "tsne/umap_dynamic" ? "tsne_dyna" : name;
};
curatorCommon.registerCuratorSpecificPlotTypeAdjustments(curatorSpecificPlotTypeAdjustments);

/**
 * Updates the dataset genes for the curator.
 *
 * @param {Array<string>} geneSymbols - The gene symbols to update.
 */
const curatorSpecificUpdateDatasetGenes = (geneSymbols) => {
    // If autocomplete exists, just update the data source
    if (geneAutocomplete) {
        geneAutocomplete.data.src = geneSymbols;
        //geneAutocomplete.data.cache = true;
        geneAutocomplete.input.value = ""; // Reset input value
        if (genePostAutocomplete) {
            genePostAutocomplete.data.src = geneSymbols;
            genePostAutocomplete.input.value = ""; // Reset input value
        }
        return;
    }

    geneAutocomplete = createAutocomplete("#gene-autocomplete", geneSymbols);
    genePostAutocomplete = createAutocomplete("#gene-autocomplete-post", geneSymbols, geneAutocomplete);

    // Set the otherAutocomplete reference for geneAutocomplete after genePostAutocomplete has been created
    geneAutocomplete.linkedAutocomplete = genePostAutocomplete;
};
curatorCommon.registerCuratorSpecificUpdateDatasetGenes(curatorSpecificUpdateDatasetGenes);

/**
 * Performs specific validation checks for the curator.
 * @returns {boolean} Returns true if all validation checks pass, otherwise false.
 */
const curatorSpecificValidationChecks = () => {
    if (!validateGeneSelected()) {
        return false;
    }
    return true;
};
curatorCommon.registerCuratorSpecificValidationChecks(curatorSpecificValidationChecks);

/**
 * Fetches Plotly data for a given dataset, analysis, plot type, and plot configuration.
 * @param {string} datasetId - The ID of the dataset.
 * @param {string} analysis - The analysis to perform.
 * @param {string} plotType - The type of plot to create.
 * @param {object} plotConfig - The configuration options for the plot.
 * @returns {Promise<object>} - The fetched Plotly data.
 * @throws {Error} - If the data fetch fails or an error occurs.
 */
const fetchPlotlyData = async (datasetId, analysis, plotType, plotConfig) => {
    // NOTE: gene_symbol already passed to plotConfig
    try {
        const data = await apiCallsMixin.fetchPlotlyData(datasetId, analysis, plotType, plotConfig);
        if (data?.success < 1) {
            throw new Error(data?.message ? data.message : "Unknown error.");
        }
        return data;
    } catch (error) {
        logErrorInConsole(error);
        const msg = "Could not create Plotly plot for this dataset and parameters. Please contact the gEAR team.";
        createToast(msg);
        throw new Error(msg);
    }
};

/**
 * Fetches SVG data for a given dataset and gene symbol.
 * @param {string} datasetId - The ID of the dataset.
 * @param {object} plotConfig - The configuration options for the plot.
 * @returns {Promise<Object>} - The fetched SVG data.
 * @throws {Error} - If there is an error fetching the SVG data.
 */
const fetchSvgData = async (datasetId, plotConfig) => {
    try {
        const { gene_symbol: geneSymbol } = plotConfig;
        const vmax = plotConfig?.colorscale?.vmax;
        const vmin = plotConfig?.colorscale?.vmin;
        const data = await apiCallsMixin.fetchSvgData(datasetId, geneSymbol, vmax, vmin);
        if (data?.success < 1) {
            throw new Error(data?.message ? data.message : "Unknown error.");
        }
        return data;
    } catch (error) {
        logErrorInConsole(error);
        const msg = "Could not fetch SVG data for this dataset and parameters. Please contact the gEAR team.";
        createToast(msg);
        throw new Error(msg);
    }
};

/**
 * Fetches the TSNE image for a given dataset, analysis, plot type, and plot configuration.
 *
 * @param {string} datasetId - The ID of the dataset.
 * @param {string} analysis - The analysis type.
 * @param {string} plotType - The type of plot.
 * @param {object} plotConfig - The configuration for the plot.
 * @returns {Promise<object>} - The fetched data.
 * @throws {Error} - If there is an error fetching the data or creating the plot image.
 */
const fetchTsneImage = async (datasetId, analysis, plotType, plotConfig) => {
    // NOTE: gene_symbol already passed to plotConfig
    try {
        const data = await apiCallsMixin.fetchTsneImage(datasetId, analysis, plotType, plotConfig);
        if (data?.success < 1) {
            throw new Error(data?.message ? data.message : "Unknown error.");
        }
        return data;
    } catch (error) {
        logErrorInConsole(error);
        const msg = "Could not create plot image for this dataset and parameters. Please contact the gEAR team.";
        createToast(msg);
        throw new Error(msg);
    }
};

/**
 * Sets up the options for Plotly.
 * @param {string} datasetId - The ID of the dataset.
 * @returns {Promise<void>} A promise that resolves when the options are set up.
 */
const setupPlotlyOptions = async (datasetId) => {
    const analysisId = curatorCommon.getAnalysisId();
    const plotType = curatorCommon.getSelect2Value(curatorCommon.getPlotTypeSelect());
    let catColumns;
    try {
        ({ allColumns, catColumns } = await curatorCommon.classifyH5adColumns(datasetId, analysisId));
    } catch (error) {
        console.error(error)
        document.getElementById("plot-options-s-failed").classList.remove("is-hidden");
        return;
    }

    if (!allColumns.length) {
        document.getElementById("plot-options-s-failed").classList.remove("is-hidden");
        createToast("No metadata columns found in dataset. Cannot create a plot. Please choose another analysis or choose another dataset.");
        return;
    }

    const difference = (arr1, arr2) => arr1.filter(x => !arr2.includes(x));
    const continuousColumns = difference(allColumns, catColumns);

    // 3D scatter plots need continuous series on all three axes
    const is3d = plotType === "scatter3d";

    const xColumns = ["bar", "violin"].includes(plotType) ? catColumns : (is3d ? continuousColumns : allColumns);
    const xUseRaw = ["bar", "violin"].includes(plotType) ? false : true;
    const yColumns = ["bar", "violin"].includes(plotType) || is3d ? continuousColumns : allColumns;
    const colorColumns = ["bar", "line", "violin"].includes(plotType) ? catColumns : allColumns;
    const colorUseRaw = ["bar", "line", "violin"].includes(plotType) ? false : true;

    // Arguments - class name, list of columns, add expression, default category
    updateSeriesOptions("js-plotly-x-axis", xColumns, xUseRaw);
    updateSeriesOptions("js-plotly-y-axis", yColumns, true, "raw_value");
    updateSeriesOptions("js-plotly-color", colorColumns, colorUseRaw);
    updateSeriesOptions("js-plotly-label", allColumns, true);
    updateSeriesOptions("js-plotly-facet-row", catColumns, false);
    updateSeriesOptions("js-plotly-facet-col", catColumns, false);

    if (is3d) {
        updateSeriesOptions("js-plotly-z-axis", continuousColumns, true);
        updateSeriesOptions("js-plotly-size", continuousColumns, true);
    }

    // If plot_type is bar or line, disable the marker size options
    if (["bar", "line", "violin"].includes(plotType)) {
        for (const elt of document.getElementsByClassName("js-plotly-size")) {
            elt.disabled = true;
            elt.value = "";
        }

        for (const elt of document.getElementsByClassName("js-plotly-marker-size")) {
            elt.disabled = true;
            elt.value = "";
        }
    }

    const xAxisSeriesElts = document.getElementsByClassName("js-plotly-x-axis");
    // If x-axis is categorical, enable jitter plots
    if (["violin", "scatter", "tsne_dyna"].includes(plotType)) {
        for (const elt of xAxisSeriesElts) {
            elt.addEventListener("change", (event) => {
                const jitterElts = document.getElementsByClassName("js-plotly-add-jitter");
                if ((catColumns.includes(event.target.value))) {
                    // categorical x-axis
                    for (const jitterElt of jitterElts) {
                        jitterElt.disabled = false;
                        curatorCommon.disableCheckboxLabel(jitterElt, false);
                    }
                } else {
                    for (const jitterElt of jitterElts) {
                        jitterElt.disabled = true;
                        jitterElt.checked = false;
                        curatorCommon.disableCheckboxLabel(jitterElt, true);
                    }

                }

            });
        }
    }

    if (["scatter", "tsne_dyna"].includes(plotType)) {
        updateSeriesOptions("js-plotly-size", continuousColumns, true);
        // If x-axis is continuous show vline stuff, otherwise hide
        // If x-axis is categorical, enable jitter plots
        for (const elt of xAxisSeriesElts) {
            elt.addEventListener("change", (event) => {
                const vLinesContainer = document.getElementById("vlines-container");
                if ((catColumns.includes(event.target.value))) {
                    vLinesContainer.classList.add("is-hidden");
                    // Remove all but first existing vline
                    const toRemove = document.querySelectorAll(".js-plotly-vline-field:not(:first-of-type)");
                    for (const elt of toRemove) {
                        elt.remove();
                    }
                    // Clear the first vline
                    document.querySelector(".js-plotly-vline-pos").value = "";
                    document.querySelector(".js-plotly-vline-style-select").value = "solid";
                    return;
                }
                vLinesContainer.classList.remove("is-hidden");

            });
        }


        // Vertical line add and remove events
        const vLinesBody = document.getElementById("vlines-body");
        const vLineField = document.querySelector(".js-plotly-vline-field");
        document.getElementById("vline-add-btn").addEventListener("click", (event) => {
            vLinesBody.append(vLineField.cloneNode(true));
            // clear the values of the clone
            document.querySelector(".js-plotly-vline-field:last-of-type .js-plotly-vline-pos").value = "";
            document.querySelector(".js-plotly-vline-field:last-of-type .js-plotly-vline-style-select").value = "solid";
            // NOTE: Currently if original is set before cloning, values are copied to clone
            document.getElementById("vline-remove-btn").disabled = false;
        });
        document.getElementById("vline-remove-btn").addEventListener("click", (event) => {
            // Remove last vline
            const lastVLine = document.querySelector(".js-plotly-vline-field:last-of-type");
            lastVLine.remove();
            if (vLineField.length < 2) document.getElementById("vline-remove-btn").disabled = true;
        });
    }

    // If color series is selected, let user choose colors.
    const colorSeriesElts = document.getElementsByClassName("js-plotly-color");
    const colorPaletteElts = document.getElementsByClassName("js-plotly-color-palette");
    const reversePaletteElts = document.getElementsByClassName("js-plotly-reverse-palette");
    const colorBoundElts = [...document.getElementsByClassName("js-plotly-vmin"), ...document.getElementsByClassName("js-plotly-vmax")];
    const hideLegend = document.getElementsByClassName("js-plotly-hide-legend");
    for (const elt of colorSeriesElts) {
        elt.addEventListener("change", (event) => {
            if ((catColumns.includes(event.target.value))) {
                curatorCommon.renderColorPicker(event.target.value);
                for (const paletteElt of [...colorPaletteElts, ...reversePaletteElts]) {
                    paletteElt.disabled = true;
                }
                // Colorscale bounds only apply to continuous color series. Clear them so they are not saved.
                for (const boundElt of colorBoundElts) {
                    boundElt.disabled = true;
                    boundElt.value = "";
                }
                for (const legendElt of hideLegend) {
                    legendElt.disabled = false;
                    curatorCommon.disableCheckboxLabel(legendElt, false);
                }
                document.getElementById("color-palette-post").disabled = true;
            } else {
                // remove color picker
                const colorsContainer = document.getElementById("colors-container");
                const colorsSection = document.getElementById("colors-section");
                colorsSection.classList.add("is-hidden");
                colorsContainer.replaceChildren();

                // Enable the color palette select
                for (const paletteElt of [...colorPaletteElts, ...reversePaletteElts, ...colorBoundElts]) {
                    paletteElt.disabled = false;
                }
                for (const legendElt of hideLegend) {
                    legendElt.disabled = true;
                    legendElt.checked = false;
                    curatorCommon.disableCheckboxLabel(legendElt, true);
                }
                document.getElementById("color-palette-post").disabled = false;
            }
        });
    }


    // Certain elements trigger plot order
    const plotOrderElts = document.getElementsByClassName("js-plot-order");
    for (const elt of plotOrderElts) {
        elt.addEventListener("change", (event) => {
            const paramId = event.target.id;
            const param = paramId.replace("-series", "").replace("-post", "");
            // NOTE: continuous series will be handled in the function
            curatorCommon.updateOrderSortable();
        });
    }

    // Ensure that the same series is not selected on two axes (plot would be meaningless)
    for (const axisClass of AXIS_SERIES_CLASSES) {
        for (const classElt of document.getElementsByClassName(axisClass)) {
            classElt.addEventListener("change", (event) => {
                // if no series selected, do nothing
                if (!event.target.value) {
                    return;
                }
                syncAxisSeriesOptions(axisClass, event.target.value);
            });
        }
    }

    // Trigger event to enable plot button (in case we switched between plot types, since the HTML vals are saved)
    const xSeries = document.getElementById("x-axis-series");
    const ySeries = document.getElementById("y-axis-series");
    if (xSeries.value) {
        // If value is categorical, disable min and max boundaries
        for (const elt of [...document.getElementsByClassName("js-plotly-x-min"), ...document.getElementsByClassName("js-plotly-x-max")]) {
            elt.disabled = catColumns.includes(xSeries.value);
        }
        trigger(xSeries, "change");
    }
    if (ySeries.value) {
        // If value is categorical, disable min and max boundaries
        for (const elt of [...document.getElementsByClassName("js-plotly-y-min"), ...document.getElementsByClassName("js-plotly-y-max")]) {
            elt.disabled = catColumns.includes(ySeries.value);
        }
        trigger(ySeries, "change");
    }

    // Setup the dropdown menu on the post-plot view
    const plotlyDropdown = document.getElementById("plotly-param-dropdown");
    plotlyDropdown.addEventListener("click", (event) => {
        event.stopPropagation();    // This prevents the document from being clicked as well.
        plotlyDropdown.classList.toggle("is-active");
    });

    // Close dropdown if it is clicked off of, or ESC is pressed
    // https://siongui.github.io/2018/01/19/bulma-dropdown-with-javascript/#footnote-1
    document.addEventListener('click', () => {
        plotlyDropdown.classList.remove("is-active");
    });
    document.addEventListener('keydown', (event) => {
        if (event.key === "Escape") {
            plotlyDropdown.classList.remove("is-active");
        }
    });

    const plotlyDropdownMenuItems = document.querySelectorAll("#plotly-param-dropdown .dropdown-item");
    for (const item of plotlyDropdownMenuItems) {
        item.addEventListener("click", showPostPlotlyParamSubsection);
    }

};

/**
 * Sets up the options for Scanpy analysis.
 * @param {string} datasetId - The ID of the dataset.
 * @returns {Promise<void>} A promise that resolves when the setup is complete.
 */
const setupScanpyOptions = async (datasetId) => {
    const analysisId = curatorCommon.getAnalysisId();
    const plotType = curatorCommon.getSelect2Value(curatorCommon.getPlotTypeSelect());
    let catColumns;
    try {
        ({ allColumns, catColumns } = await curatorCommon.classifyH5adColumns(datasetId, analysisId));
    } catch (error) {
        document.getElementById("plot-options-s-failed").classList.remove("is-hidden");
        return;
    }

    if (!allColumns.length) {
        document.getElementById("plot-options-s-failed").classList.remove("is-hidden");
        createToast("No metadata columns found in dataset. Cannot create a plot. Please choose another analysis or choose another dataset.");
        return;
    }

    let xDefaultOption = null;
    let yDefaultOption = null;

    // If these exist, make the default option
    switch (plotType) {
        case "pca_static":
            xDefaultOption = "X_pca_1";
            yDefaultOption = "X_pca_2";
            break;
        case "tsne_static":
            xDefaultOption = "X_tsne_1";
            yDefaultOption = "X_tsne_2";
            break;
        case "umap_static":
            xDefaultOption = "X_umap_1";
            yDefaultOption = "X_umap_2";
            break;
    }

    updateSeriesOptions("js-tsne-x-axis", allColumns, true, xDefaultOption);
    updateSeriesOptions("js-tsne-y-axis", allColumns, true, yDefaultOption);
    updateSeriesOptions("js-tsne-colorize-legend-by", allColumns, false);
    updateSeriesOptions("js-tsne-plot-by-series", catColumns, false);

    const colorizeLegendBy = document.getElementsByClassName("js-tsne-colorize-legend-by");
    const plotBySeries = document.getElementsByClassName("js-tsne-plot-by-series");
    const hideGroupNonmembers = document.getElementsByClassName("js-tsne-hide-group-nonmembers");
    const maxColumns = document.getElementsByClassName('js-tsne-max-columns');
    const skipGenePlot = document.getElementsByClassName("js-tsne-skip-gene-plot");
    const horizontalLegend = document.getElementsByClassName("js-tsne-horizontal-legend");

    // Do certain things if the chosen annotation series is categorical or continuous
    for (const elt of colorizeLegendBy) {
        elt.addEventListener("change", (event) => {
            const series = event.target.value;

            // Plotting per group (and its column count) works with any colorized series, since the group series is chosen separately
            for (const targetElt of [...plotBySeries, ...maxColumns]) {
                targetElt.disabled = series ? false : true;
                curatorCommon.disableCheckboxLabel(targetElt, targetElt.disabled);
            }

            // Only categorical series have a legend to move
            for (const targetElt of [...horizontalLegend]) {
                targetElt.disabled = catColumns.includes(series) ? false : true;
                curatorCommon.disableCheckboxLabel(targetElt, targetElt.disabled);
            }

            // Hiding group nonmembers only applies when plotting per group
            const plotByGroup = [...plotBySeries].some((plotByElt) => plotByElt.value);
            for (const targetElt of [...hideGroupNonmembers]) {
                targetElt.disabled = (series && plotByGroup) ? false : true;
                curatorCommon.disableCheckboxLabel(targetElt, targetElt.disabled);
            }
        });

        //
        elt.addEventListener("change", (event) => {
            // if series is empty or not categorical, remove color picker
            if ((catColumns.includes(event.target.value))) {
                curatorCommon.renderColorPicker(event.target.value);
                return;
            }
            const colorsContainer = document.getElementById("colors-container");
            const colorsSection = document.getElementById("colors-section");
            colorsSection.classList.add("is-hidden");
            colorsContainer.replaceChildren();
            return;
        });
    }

    // Plotting by group plots gene expression, so cannot skip gene plots.
    for (const elt of plotBySeries) {
        elt.addEventListener("change", (event) => {
            // Must plot gene expression if series value selected
            for (const targetElt of [...skipGenePlot]) {
                targetElt.disabled = event.target.value ? true : false;
                if (event.target.value) targetElt.checked = false;
                curatorCommon.disableCheckboxLabel(targetElt, targetElt.disabled);
            }
            // Must be allowed to specify max columns if series value selected
            for (const targetElt of [...maxColumns, ...hideGroupNonmembers]) {
                targetElt.disabled = event.target.value ? false : true;
                curatorCommon.disableCheckboxLabel(targetElt, targetElt.disabled);
            }
            curatorCommon.updateOrderSortable();

        });
    }

    // Ensure that the same series is not selected for both x-axis and y-axis (plot would be meaningless)
    for (const classElt of [...document.getElementsByClassName("js-tsne-x-axis"), ...document.getElementsByClassName("js-tsne-y-axis")]) {
        // if x-axis series changes, disable that option in y-axis series, and vice versa
        classElt.addEventListener("change", (event) => {
            const series = event.target.value;
            if (!series) {
                return;
            }

            const otherClass = event.target.classList.contains("js-tsne-x-axis") ? "js-tsne-y-axis" : "js-tsne-x-axis";

            for (const otherClassElt of [...document.getElementsByClassName(otherClass)]) {
                // enable all series
                for (const opt of otherClassElt.options) {
                    opt.removeAttribute("disabled");
                }
                // disable selected series in other series
                const opt = otherClassElt.querySelector(`option[value="${series}"]`);
                opt.setAttribute("disabled", "disabled");
                // If this option was selected, unselect it
                if (otherClassElt.value === series) {
                    otherClassElt.value = "";
                }
            }
        });
    }

    // Trigger event to enable plot button (in case we switched between plot types, since the HTML vals are saved)
    if (document.getElementById("x-axis-series").value) {
        trigger(document.getElementById("x-axis-series"), "change");
    }
    if (document.getElementById("y-axis-series").value) {
        trigger(document.getElementById("y-axis-series"), "change");
    }

    // If override marker size is checked, enable the marker size field
    const overrideMarkerSize = document.getElementsByClassName("js-tsne-override-marker-size");
    const markerSize = document.getElementsByClassName("js-tsne-marker-size");
    for (const elt of overrideMarkerSize) {
        elt.addEventListener("change", (event) => {
            for (const targetElt of markerSize) {
                targetElt.disabled = event.target.checked ? false : true;
            }
        });
    }

    // If skip gene plot is checked, disable the expression palette, reverse palette, and two-way palette options
    for (const elt of skipGenePlot) {
        elt.addEventListener("change", (event) => {
            const colorPaletteElts = document.getElementsByClassName("js-tsne-color-palette");
            const reversePaletteElts = document.getElementsByClassName("js-tsne-reverse-palette");
            const twoWayPaletteElts = document.getElementsByClassName("js-tsne-two-way-palette");
            const makeZeroGrayElts = document.getElementsByClassName("js-tsne-make-zero-gray");

            for (const targetElt of [...colorPaletteElts, ...reversePaletteElts, ...twoWayPaletteElts, ...makeZeroGrayElts]) {
                targetElt.disabled = event.target.checked ? true : false;
            }

            for (const targetElt of [...reversePaletteElts, ...twoWayPaletteElts]) {
                targetElt.checked = false;
                curatorCommon.disableCheckboxLabel(targetElt, targetElt.disabled);
            }
        });
    }

};

/**
 * Sets up SVG options for dataset curator.
 */
const setupSVGOptions = () => {
    const enableMidColorElts = document.getElementsByClassName("js-svg-enable-mid");
    const midColorElts = document.getElementsByClassName("js-svg-mid-color");
    const midColorFields = document.getElementsByClassName("js-mid-color-field");
    for (const elt of enableMidColorElts) {
        elt.addEventListener("change", (event) => {
            for (const field of midColorFields) {
                field.classList.add("is-hidden");
                if (event.target.checked) {
                    field.classList.remove("is-hidden");
                }
            }
            for (const midColor of midColorElts) {
                midColor.disabled = !(event.target.checked);
            }
        });
    }

    const enableCustomColorscaleElts = document.getElementsByClassName("js-svg-enable-custom-scale");
    const vminElts = document.getElementsByClassName("js-svg-vmin");
    const vmaxElts = document.getElementsByClassName("js-svg-vmax");
    const colorscaleFields = document.getElementsByClassName("js-custom-scale-field");
    for (const elt of enableCustomColorscaleElts) {
        elt.addEventListener("change", (event) => {
            for (const field of colorscaleFields) {
                field.classList.add("is-hidden");
                if (event.target.checked) {
                    field.classList.remove("is-hidden");
                }
            }
            for (const vmin of vminElts) {
                vmin.disabled = !(event.target.checked);
            }
            for (const vmax of vmaxElts) {
                vmax.disabled = !(event.target.checked);
            }
        });
    }

    // Trigger event to enable plot button (in case we switched between plot types, since the HTML vals are saved)
    if (document.getElementById("low-color").value) {
        trigger(document.getElementById("low-color"), "change");
    }
    if (document.getElementById("high-color").value) {
        trigger(document.getElementById("high-color"), "change");
    }
};

/**
 * Shows the z-axis options and hides the subplot (facet) options, for 3D scatter plots.
 * The z-axis select becomes required, so the plot button stays disabled until it is filled.
 * Must run before the validation events are set up.
 */
const showZAxisOptions = () => {
    document.getElementById("z-axis-container").classList.remove("is-hidden");
    document.getElementById("z-axis-dropdown").classList.remove("is-hidden");
    for (const elt of document.getElementsByClassName("js-plotly-z-axis")) {
        elt.classList.add("js-plot-req");
    }

    // Plotly 3D scatter plots cannot be split into subplots
    for (const elt of [...document.getElementsByClassName("js-plotly-facet-row"), ...document.getElementsByClassName("js-plotly-facet-col")]) {
        elt.closest(".field")?.classList.add("is-hidden");
    }
    document.getElementById("subplots-dropdown").classList.add("is-hidden");
};

/**
 * Lists the Plotly config settings that do not apply to a plot type.
 * @param {string} plotType - The curator plot type (e.g. "scatter", "tsne_dyna", "scatter3d").
 * @returns {string[]} Config keys to drop.
 */
const unusedPlotlyProps = (plotType) => {
    const unused = [];
    if (plotType === "scatter3d") {
        // 3D scatter plots cannot be faceted, jittered or given vertical lines
        unused.push("facet_row", "facet_col", "jitter", "vlines");
    } else {
        unused.push(...Z_AXIS_PROPS);
    }
    if (["bar", "line", "violin"].includes(plotType)) {
        // Marker sizes and vertical lines are scatter-only options
        unused.push("size_by_group", "marker_size", "vlines");
    }
    if (["bar", "line"].includes(plotType)) {
        unused.push("jitter");  // Only scatter and violin plots can add jitter
    }
    return unused;
};

/**
 * Removes settings from a Plotly config that do not apply to the plot type or that only repeat an API default,
 * so the saved display keeps just the choices that matter.
 *
 * Dropped: settings for other plot types, empty values (undefined, null, ""), false booleans that
 * default to false, and an empty vlines list. The API fills in its defaults for anything missing.
 *
 * @param {string} plotType - The curator plot type.
 * @param {Object} config - The Plotly config collected from the curator.
 * @returns {Object} A new, pruned config.
 */
const pruneUnusedPlotlyConfig = (plotType, config) => {
    const unused = unusedPlotlyProps(plotType);
    const isUsed = ([key, value]) => {
        if (unused.includes(key)) return false;
        if (value === undefined || value === null || value === "") return false;
        if (value === false && FALSE_BY_DEFAULT_PROPS.includes(key)) return false;
        if (key === "vlines" && Array.isArray(value) && !value.length) return false;
        return true;
    };
    return Object.fromEntries(Object.entries(config).filter(isUsed));
};

/**
 * Keeps a series from being chosen on more than one axis.
 * The series just chosen is unselected from the other axes, then each axis disables the series chosen on the others.
 * @param {string} changedClass - The axis class (e.g. "js-plotly-x-axis") whose series changed.
 * @param {string} series - The newly chosen series.
 */
const syncAxisSeriesOptions = (changedClass, series) => {
    for (const otherClass of AXIS_SERIES_CLASSES.filter((cls) => cls !== changedClass)) {
        for (const otherElt of document.getElementsByClassName(otherClass)) {
            if (otherElt.value === series) {
                otherElt.value = "";
            }
        }
    }

    for (const axisClass of AXIS_SERIES_CLASSES) {
        // Pre- and post-plot elements of a class are kept in sync, so the first one holds the value
        const usedElsewhere = AXIS_SERIES_CLASSES
            .filter((cls) => cls !== axisClass)
            .map((cls) => document.getElementsByClassName(cls)[0]?.value)
            .filter(Boolean);
        for (const elt of document.getElementsByClassName(axisClass)) {
            for (const opt of elt.options) {
                opt.disabled = usedElsewhere.includes(opt.value);
            }
        }
    }
};

/**
 * Shows the corresponding subsection based on the selected option in the plot configuration menu.
 * @param {Event} event - The event triggered by the user's selection.
 */
const showPostPlotlyParamSubsection = (event) => {
    for (const subsection of document.getElementsByClassName("js-plot-config-section")) {
        subsection.classList.add("is-hidden");
    }

    switch (event.target.textContent.trim()) {
        case "X-axis":
            document.getElementById("x-axis-section-post").classList.remove("is-hidden");
            break;
        case "Y-axis":
            document.getElementById("y-axis-section-post").classList.remove("is-hidden");
            break;
        case "Z-axis":
            document.getElementById("z-axis-section-post").classList.remove("is-hidden");
            break;
        case "Color":
            document.getElementById("color-section-post").classList.remove("is-hidden");
            break;
        case "Marker Size":
            document.getElementById("size-section-post").classList.remove("is-hidden");
            break;
        case "Subplots":
            document.getElementById("subplots-section-post").classList.remove("is-hidden");
            break;
        default:
            document.getElementById("misc-section-post").classList.remove("is-hidden");
            break;
    }
    event.preventDefault(); // Prevent "link" clicking from "a" elements
};

/**
 * Updates the series options in a select element based on the provided parameters.
 *
 * @param {string} classSelector - The class selector for the select elements to update.
 * @param {Array<string>} seriesArray - An array of series names.
 * @param {boolean} addExpression - Indicates whether to add an expression option.
 * @param {string} defaultOption - The default option to select.
 */
const updateSeriesOptions = (classSelector, seriesArray, addExpression, defaultOption) => {

    for (const elt of document.getElementsByClassName(classSelector)) {
        elt.replaceChildren();

        // Create continuous and categorical optgroups
        const contOptgroup = document.createElement("optgroup");
        contOptgroup.setAttribute("label", "Continuous data");
        const catOptgroup = document.createElement("optgroup");
        catOptgroup.setAttribute("label", "Categorical data");

        // Append empty placeholder element
        const firstOption = document.createElement("option");
        elt.append(firstOption);

        // Add an expression option (since expression is not in the categories)
        if (addExpression) {
            const expression = document.createElement("option");
            contOptgroup.append(expression);
            expression.textContent = "expression";
            expression.value = "raw_value";
            if ("raw_value" === defaultOption) {
                expression.selected = true;
            }
        }

        // Add categories
        for (const group of seriesArray.sort()) {

            const option = document.createElement("option");
            option.textContent = group;
            // Change X_pca/X_tsne/X_umap text content to be more user_friendly
            if (group.includes("X_") && (
                group.includes("pca")
                || group.includes("tsne")
                || group.includes("umap")
            )) {
                option.textContent = `${group} (from selected analysis)`;
            }
            option.value = group;
            if (curatorCommon.getCatColumns().includes(group)) {
                option.textContent = curatorCommon.decorateTruncatedCatLabel(group, option.textContent);
                catOptgroup.append(option);
            } else {
                contOptgroup.append(option);
            }
            // NOTE: It is possible for a default option to not be in the list of groups.
            if (group === defaultOption) {
                option.selected = true;
            }
        }

        // Only append optgroup if it has children
        if (contOptgroup.children.length) elt.append(contOptgroup);
        if (catOptgroup.children.length) elt.append(catOptgroup);

    }
};

/**
 * Validates the selected gene.
 *
 * @returns {boolean} Returns true if a gene is selected, false otherwise.
 */
const validateGeneSelected = () => {
    return (selectedGene ? true : false);
};

// Pre-initialize some stuff
await initCommonUI();
