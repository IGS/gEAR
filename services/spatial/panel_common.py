"""
panel_common.py - Holoviz Panel viewer classes for spatial datasets.

Defines BaseSpatialViewer and its condensed and expanded subclasses, served by
panel_app.py and panel_app_expanded.py.
"""

import json
import traceback

import holoviews as hv
import hvplot
import hvplot.pandas  # noqa
import numpy as np
import panel as pn
from bokeh.models import CustomJS
from common import (
    Settings,
    apply_range,
    autohide_toolbar,
    clip_expression_values,
    compute_aggregation_params,
    create_clusters_df,
    create_datashader_agg,
    create_expression_df,
    create_spatial_plot,
    create_umap_plot,
    create_umap_sample,
    create_violin_plot,
    downsample_image,
    get_color_maps,
    link_crosshairs,
    link_ranges,
    list_image_channels,
    normalize_expression_name,
    retrieve_dataframe,
    retrieve_image_array,
    retrieve_image_dims,
    sort_clusters,
)

# CRITICAL: Initialize the Bokeh backend for interactivity
hvplot.extension('bokeh', logo=False) # type: ignore
pn.extension(loading_indicator=True, defer_load=True, nthreads=4)  # type: ignore

MAX_CARD_WIDTH = 1800
EXPANDED_PLOT_MIN_HEIGHT = 380
EXPANDED_PLOT_MIN_WIDTH = 320
DIMMED_IMAGE_ALPHA = 0.3    # Opacity of the background image under the expression and cluster plots

# Reverses (flips) a Bokeh Range1d in the browser by swapping start/end.
# The reset values are swapped too, so the Reset tool keeps the flip.
REVERSE_RANGE_JS = """
    rng.setv({start: rng.end, end: rng.start});
    if (rng.reset_start != null && rng.reset_end != null) {
        rng.setv({reset_start: rng.reset_end, reset_end: rng.reset_start});
    }
"""

# Light outline so the flip buttons' edges are visible, and a slightly smaller font for their longer labels
FLIP_BUTTON_CSS = ".bk-btn {border: 1px solid #b5b5b5 !important; font-size: 0.875em;}"

class BaseSpatialViewer(pn.viewable.Viewer):
    """
    Base Viewer component. Handles state and linking.
    """

    # Longest side (in pixels) of the background image sent to the browser. None keeps the full cached resolution.
    MAX_DISPLAY_IMAGE_DIM = None

    def __init__(self, **params):
        # Override session_args if provided, otherwise use the default.
        # Useful for download_plugin where we want to pass in the request arguments to simulate a session.
        override_args = params.pop('session_args_override', None)

        # Instantiate an isolated settings object for this specific user session
        self.settings = Settings()

        super().__init__(**params)

        """
        DataFrame columns
        raw_value,spatial1,spatial2,n_genes_by_counts,UMAP1,UMAP2,clusters,clusters_cat_codes,colors
        """

        # Prioritize the injected override, fallback to the global WebSocket state
        args = override_args if override_args is not None else pn.state.session_args
        if args is not None:

            def get_arg(key, default=None):
                if key in args:
                    value = args[key][0].decode('utf-8')

                    # type coercion on some common keywords due to the stringification of the URL params.
                    if value.lower() in ('none', 'null', ''):
                        return None
                    if value.lower() == 'true':
                        return True
                    if value.lower() == 'false':
                        return False
                    return value

                return default

            # Decode the bytes back to standard Python strings
            # Format is {'filename': [b'my_data.parquet']}
            if 'dataset_id' in args:
                self.settings.dataset_id = get_arg('dataset_id', "")

            if 'filename' in args:
                self.settings.filename = get_arg('filename', "")

            if 'expression_min_clip' in args:
                expression_min_clip = get_arg('expression_min_clip')
                if expression_min_clip is not None:
                    self.settings.expression_min_clip = float(expression_min_clip)

            # User-defined expression colorbar bounds (validated by the gEAR API before reaching here)
            for bound in ('vmin', 'vmax'):
                if bound in args:
                    value = get_arg(bound)
                    if value is not None:
                        setattr(self.settings, bound, float(value))

            # The expression scale, set by the gEAR API when it is known (#1406)
            if 'scale_label' in args:
                self.settings.scale_label = get_arg('scale_label')

            if 'nosave' in args:
                nosave = get_arg('nosave', True)
                if nosave is not None:
                    self.settings.nosave = bool(int(nosave))
                else:
                    self.settings.nosave = False

            if 'display_name' in args:
                self.settings.display_name = get_arg('display_name', "")

            if 'colorblind_mode' in args:
                self.settings.colorblind_mode = get_arg('colorblind_mode', False) is True

            if 'make_default' in args:
                make_default = get_arg('make_default', False)
                if make_default is not None:
                    self.settings.make_default = bool(int(make_default))
                else:
                    self.settings.make_default = False

            # Preserve view range carried forward from a previous gene's
            # session. Switching genes tears down this
            # whole Panel/Bokeh server session and spins up a fresh one, so
            # we apply this as the initial range.
            def _get_restore_range(start_key, end_key):
                start_raw, end_raw = get_arg(start_key), get_arg(end_key)
                if start_raw is None or end_raw is None:
                    return None
                try:
                    return (float(start_raw), float(end_raw))
                except (TypeError, ValueError):
                    return None

            self.restore_xlim = _get_restore_range('x_range_start', 'x_range_end')
            self.restore_ylim = _get_restore_range('y_range_start', 'y_range_end')
        else:
            self.restore_xlim = None
            self.restore_ylim = None

        # Add a hidden widget to sync url parameter state to the JS context.
        # This is so we can pass the params to the download widget so it can recreate the plot.
        # But first, give it a dummy string so the browser definitely recognizes a change later
        self.state_sync = pn.widgets.TextInput(value="INITIALIZING", visible=False)
        self.state_sync.jscallback(value="""
            if (cb_obj.value && cb_obj.value !== "INITIALIZING") {
                // Parse the updated state from Python
                const state = JSON.parse(cb_obj.value);

                // Construct a fresh URLSearchParams object
                const params = new URLSearchParams();
                for (const [key, val] of Object.entries(state)) {
                    params.append(key, val);
                }

                // Expose it globally to the frontend DOM
                window.gearSpatialUrlParams = params;

                // Sync zoom range to frontend so switching genes
                // (which spins up a brand new Panel session) can carry
                // the last zoom/pan position forward into the next one.
                if (state.dataset_id &&
                    state.x_range_start !== undefined && state.x_range_end !== undefined &&
                    state.y_range_start !== undefined && state.y_range_end !== undefined) {
                    window.gearSpatialViewState = window.gearSpatialViewState || {};
                    window.gearSpatialViewState[state.dataset_id] = {
                        x_range_start: state.x_range_start,
                        x_range_end: state.x_range_end,
                        y_range_start: state.y_range_start,
                        y_range_end: state.y_range_end,
                    };
                }

            }
        """)

        # Do an initial call to set state
        pn.state.onload(self._sync_state_to_js)

        self.orig_df = retrieve_dataframe(self.settings.dataset_id, self.settings.filename)
        self.orig_df['clusters'] = self.orig_df['clusters'].astype('category')
        self.orig_df = clip_expression_values(self.orig_df, self.settings.expression_min_clip)

        self.current_gene = normalize_expression_name(self.settings.filename)

        self.nosave = self.settings.nosave
        self.channels = list_image_channels(self.settings.dataset_id)

        # Retrieve the image array and its dimensions. If the dimensions are not available, infer them from the image array itself.
        self.image_array = retrieve_image_array(self.settings.dataset_id, channel_name=self.channels[0] if self.channels else None)
        orig_dims = retrieve_image_dims(self.settings.dataset_id)

        self.img_height, self.img_width = None, None
        if orig_dims is not None and orig_dims[0] is not None and orig_dims[1] is not None:
            self.img_height, self.img_width = orig_dims
        elif self.image_array is not None:
            self.img_height, self.img_width = self.image_array.shape[0], self.image_array.shape[1]

        # Downsample after the dimensions are set. The image bounds use the original dimensions, so it still lines up with the markers.
        self.image_array = downsample_image(self.image_array, self.MAX_DISPLAY_IMAGE_DIM)

        self.bg_image = None
        self.bg_image_dimmed = None
        if self.image_array is not None:

            # use original image_array shape to build image bounds.
            # Image is 3-dimensional where shape is (y, x, c)
            img_bounds = (0, 0, self.img_width, self.img_height)

            # This is a fully opaque version
            self.bg_image = hv.RGB(self.image_array, bounds=img_bounds).opts(
                        xaxis=None, yaxis=None,
                        tools=[], active_tools=[], default_tools=[], toolbar="below",
                        hooks=[autohide_toolbar]
                    )

            # Dimmed version for under the expression and cluster plots.
            # Uses the same array; the dimming is applied in _track_image_renderers so all plots can share one copy of the image.
            self.bg_image_dimmed = hv.RGB(self.image_array, bounds=img_bounds).opts(
                        xaxis=None, yaxis=None, responsive=True,
                        # No tools or toolbar as the composite plot takes care of this
                        tools=[], default_tools=[],
                        hooks=[autohide_toolbar],
                    )

        self.df = self.orig_df.copy()

        # One unfortunately annoyance is that datashader's default behavior is to flip the y-axis,
        # which is not what we want for spatial data. To fix this,
        # we can reverse the y-axis limits by setting ylim to (max, min) instead of (min, max).
        self.df["y_plot"] = self.df["spatial2"]
        if self.img_height is not None:
            self.df["y_plot"] = self.img_height - self.df["spatial2"]

        self.expr_df = self.df[self.df['raw_value'] > 0]

        # Create a mapping of cluster cat codes to names to re-add after datashader aggregation
        self.cluster_map = {
            code: self.df[self.df["clusters_cat_codes"] == code]["clusters"].to_numpy()[0]
            for code in self.df["clusters_cat_codes"].unique()
        }

        # Get 98th-percentile of valid expression for clipping the color scale. This is to avoid outliers dominating the color mapping.
        # Using all data runs into the issue of the value being 0.
        self.expression_98 = self.expr_df["raw_value"].quantile(0.98)
        if self.expression_98 == 0:
            self.expression_98 = None

        # Expression colorbar limits. User-defined bounds take priority over the defaults.
        # The minimum defaults to 0, or the data minimum if there are negative values (e.g. log-transformed data).
        data_min = float(self.df["raw_value"].min())
        self.cbar_min = self.settings.vmin if self.settings.vmin is not None else min(0.0, data_min)
        self.cbar_max = self.settings.vmax if self.settings.vmax is not None else self.expression_98
        if self.settings.vmax is None and self.cbar_min is not None \
            and self.cbar_max is not None and self.cbar_min >= self.cbar_max:
            # The 98th-percentile is below the user's minimum, so let the data set the upper limit
            self.cbar_max = None

        ### Set up some initial attributes to use when plotting
        self._init_widgets()

        # Precompute the datashader aggregations since they can be shared across multiple plots
        # For some reason, the x and y values are swapped for aggregation compared to what we eventually plot, so we need to swap them here.
        agg_width, agg_height, self.marker_radius = compute_aggregation_params(self.df, x_col="y_plot", y_col="spatial1")
        self.agg = create_datashader_agg(self.df, x="y_plot", y="spatial1", width=agg_width, height=agg_height)

        self.expression_agg = self.agg["expression"]
        self.expression_df = create_expression_df(self.expression_agg)
        self.expression_df = self.expression_df[self.expression_df['raw_value'] > 0]

        self.clusters_agg = self.agg["clusters"]
        self.clusters_df = create_clusters_df(self.clusters_agg)
        self.clusters_df["clusters"] = self.clusters_df["clusters_cat_codes"].map(self.cluster_map)
        self.expression_cmap, self.cluster_cmap = get_color_maps(self.df, self.settings.colorblind_mode)

        # Precompute the UMAP aggregation and sample for the UMAP plots
        _, _, self.umap_marker_radius = compute_aggregation_params(self.df, x_col="UMAP1", y_col="UMAP2", target_markers=30_000)
        self.umap_df = create_umap_sample(self.df)

    def _sync_state_to_js(self):
        """Serializes current active settings and pipes them to the frontend DOM."""

        state = {
            "dataset_id": self.settings.dataset_id,
            "filename": self.settings.filename,
        }

        # Keep the viewer's palette in downloaded HTML exports
        if self.settings.colorblind_mode:
            state["colorblind_mode"] = True

        # Include expression clip if it exists
        if self.settings.expression_min_clip is not None:
            state["expression_min_clip"] = self.settings.expression_min_clip

        # Keep the expression scale on the colorbars of downloaded HTML exports (#1406)
        if self.settings.scale_label:
            state["scale_label"] = self.settings.scale_label

        # Include user-defined colorbar bounds if they exist
        if self.settings.vmin is not None:
            state["vmin"] = self.settings.vmin
        if self.settings.vmax is not None:
            state["vmax"] = self.settings.vmax

        # Include the current view range, if zoomed in
        range_fig = getattr(self, '_range_figure', None)
        if range_fig is not None:
            try:
                if range_fig.x_range.start is not None \
                    and range_fig.x_range.end is not None \
                    and range_fig.y_range.start is not None \
                    and range_fig.y_range.end is not None:
                    state["x_range_start"] = float(range_fig.x_range.start)
                    state["x_range_end"] = float(range_fig.x_range.end)
                    state["y_range_start"] = float(range_fig.y_range.start)
                    state["y_range_end"] = float(range_fig.y_range.end)
            except (TypeError, ValueError):
                pass

        # Writing to this value triggers the JS callback instantly
        self.state_sync.value = json.dumps(state)

    # NOTE: We only need to watch one figure, as the range will propagate to the others via the link_ranges function
    def _apply_restored_range(self, figure):
        """
        Applies self.restore_xlim/self.restore_ylim (parsed in __init__ from
        the x_range_start/end, y_range_start/end URL args) as the initial
        view range on the provided Bokeh figure, if
        present. Call this before _sync_range_updates so we don't immediately
        "capture" our own restored range as a spurious change.

        A restored range with start > end is a flipped axis; apply_range
        orients the Reset tool to match so Reset keeps the flip.
        """
        if figure is None:
            return
        restore = self.restore_xlim is not None and self.restore_ylim is not None
        apply_range(figure.x_range, self.restore_xlim if restore else None)
        apply_range(figure.y_range, self.restore_ylim if restore else None)

        if restore:
            # Report the restored range as the current view right away (the onload sync sends it),
            # so the HTML download and "save display" keep it even before the user pans or zooms.
            self._range_figure = figure

    def _wire_reverse_buttons(self, figure):
        """
        Wires the "Flip Horizontal" and "Flip Vertical" buttons to reverse the
        figure's x_range/y_range in the browser. The spatial figures share these range
        models (link_ranges), so the image, expression and cluster plots all
        flip together without a round-trip or re-render. Bokeh syncs the new
        range back to the server, so _sync_range_updates saves it and the flip
        carries over to the next gene, saved displays and HTML downloads.
        """
        if figure is None:
            return
        self.reverse_x_button.js_on_click(args={'rng': figure.x_range}, code=REVERSE_RANGE_JS)
        self.reverse_y_button.js_on_click(args={'rng': figure.y_range}, code=REVERSE_RANGE_JS)

    def _sync_cluster_legend_toggle(self, ghost_fig, real_renderers_by_cat):
        """
        Rewires the standalone (already-rendered) ghost legend's Bokeh Legend
        so clicking a swatch toggles visibility of the cluster-plot
        renderer, not just the invisible ghost one -- recreating the
        Plotly-style "click to hide" behavior
        """
        if not ghost_fig.legend:
            return

        # Map each legend item to the renderer for the Bokeh cluster spatial plot
        legend = ghost_fig.legend[0]
        for item in legend.items:
            label = item.label
            if isinstance(label, dict):
                label = label.get('value') or label.get('field')
            elif hasattr(label, 'value'):
                label = label.value

            real_renderer = real_renderers_by_cat.get(label)
            if real_renderer is not None:
                item.renderers = list(item.renderers) + [real_renderer]

        # toggles visibility
        legend.click_policy = 'hide'

    def _sync_range_updates(self, figure):
        """
        Watches the figure's x_range/y_range for live changes (pan, box-zoom,
        wheel-zoom) and pushes the current range up to the frontend via the
        state_sync -> window.gearSpatialViewState bridge, so switching genes
        can restore the same view. Bokeh Server automatically syncs client-
        side property changes back to these same server-side Range1d objects,
        so a plain `.on_change` here is standard Bokeh behavior.

        The spatial figures aren't linked to pan/zoom together today, so this
        just tracks whichever one was interacted with most recently as the
        "current" view to restore.
        """
        def make_callback(fig):
            def on_range_change(attr, old, new):
                self._range_figure = fig
                self._sync_state_to_js()
            return on_range_change

        if figure is None:
            return
        cb = make_callback(figure)
        figure.x_range.on_change('start', cb)
        figure.x_range.on_change('end', cb)
        figure.y_range.on_change('start', cb)
        figure.y_range.on_change('end', cb)

    def _create_ghost_legend(self):
            """Creates a fake, invisible plot just to force Bokeh to draw a legend."""

            # TODO: add some "click" interactivity to hide plot elements based on if legend item is enabled or disabled.

            # Hook to strip the invisible padding Bokeh reserves for axes
            def remove_bokeh_borders(plot, element):
                plot.state.min_border = 0
                plot.state.min_border_left = 0
                plot.state.min_border_right = 0
                plot.state.min_border_top = 0
                plot.state.min_border_bottom = 0

            ghost_points = []
            # self.cluster_cmap should be a dict like {'Cluster 1': '#FF0000', ...}

            sorted_clusters = sort_clusters(self.cluster_cmap.keys())
            for cluster_name in sorted_clusters:
                hex_color = self.cluster_cmap[cluster_name]

                # Create a single point at (NaN, NaN) so it doesn't draw on the screen
                # But give it a label and a color so the legend picks it up
                pt = hv.Points(
                    [(np.nan, np.nan)],
                    label=str(cluster_name)
                ).opts(color=hex_color, size=10, tools=[], default_tools=[], hooks=[remove_bokeh_borders])

                ghost_points.append(pt)

            # Combine all the ghost points into a single overlay
            return hv.Overlay(ghost_points)

    def _force_legend_redraw_on_range_change(self, ghost_fig, range_source_fig):
        """
        Workaround for an observed Bokeh rendering quirk: after panning/
        zooming the (range-linked) spatial figures, the ghost legend's swatch
        icons can stop being painted, and only reliably come back once a
        legend item is actually clicked -- which apparently forces Bokeh to
        fully redraw the legend as a side effect of the click_policy='hide'
        interaction, regardless of which item was clicked or whether it was
        being hidden or shown.

        This forces that same redraw proactively, client-side only, whenever
        the range changes, instead of waiting for a click: briefly toggling
        the legend's own `visible` property off and back on forces Bokeh to
        recompute and repaint it, the same way toggling a renderer's
        `visible` via click_policy does.

        NOTE: SAdkins - Still don't fully understand the bug.
        """
        if not ghost_fig.legend:
            return

        legend = ghost_fig.legend[0]
        force_redraw = CustomJS(args=dict(legend=legend), code="""
            legend.visible = false;
            requestAnimationFrame(() => { legend.visible = true; });
        """)
        range_source_fig.x_range.js_on_change('start', force_redraw)
        range_source_fig.x_range.js_on_change('end', force_redraw)
        range_source_fig.y_range.js_on_change('start', force_redraw)
        range_source_fig.y_range.js_on_change('end', force_redraw)

    def _on_channel_change(self, event):
        """
        Callback function to handle image channel changes.

        This function retrieves the new image array for the selected channel
        and updates the image data source shared by all image renderers.
        """
        new_array = retrieve_image_array(self.settings.dataset_id, channel_name=event.new)
        new_array = downsample_image(new_array, self.MAX_DISPLAY_IMAGE_DIM)
        bounds = (0, 0, self.img_width, self.img_height)

        packed = hv.render(hv.RGB(new_array, bounds=bounds), backend='bokeh').renderers[0].data_source.data['image']

        assert len(self.image_renderers) >= 1, "No ImageRGBA renderers found to update."

        # Apply the mutation to the Bokeh document to ensure thread safety
        def _apply():
            self.image_renderers[0].data_source.data['image'] = packed
        pn.state.execute(_apply)

    def _track_image_renderers(self, bokeh_master, bokeh_expr, bokeh_cluster):
        """
        Store the ImageRGBA renderers for each figure so we can update their data when the channel changes.

        The expression and cluster renderers are pointed at the master renderer's data source and dimmed with
        global_alpha, so the image is only sent to the browser once instead of once per figure.
        """
        self.image_renderers = []
        for fig in (bokeh_master, bokeh_expr, bokeh_cluster):
            if fig is None:
                continue
            image_r = next((r for r in fig.renderers if type(r.glyph).__name__ == 'ImageRGBA'), None)
            if image_r is not None:
                self.image_renderers.append(image_r)

        if not self.image_renderers:
            return
        shared_source = self.image_renderers[0].data_source
        for r in self.image_renderers[1:]:
            r.data_source = shared_source
            r.glyph.global_alpha = DIMMED_IMAGE_ALPHA

    def _generate_spatial_plots(self):
        """
        This is where you would implement the logic to generate the plots to be returned for the spatial grid layout. Includes the background image, expression plot, and cluster plot.
        """
        raise NotImplementedError("Subclasses must implement _generate_spatial_plots")

    def _init_widgets(self):
        """
        Initializes widgets common to both views
        """
        self.channel_select = None
        if len(self.channels) > 1:
            self.channel_select = pn.widgets.Select(name="Image Channel", options=self.channels, value=self.channels[0])
            self.channel_select.param.watch(self._on_channel_change, 'value')
            # NOTE: For any thing that requires param.watch or .on_click, the function needs a pn.state.execute() wrapper to ensure it runs in the Bokeh server thread context.

        # Flip the spatial plots along an axis. Wired up client-side in _wire_reverse_buttons once the figures exist.
        # The labels follow the usual image-editor wording: "Flip Horizontal" mirrors left to right (reverses the
        # X axis) and "Flip Vertical" mirrors top to bottom (reverses the Y axis).
        # Tabler icon names follow Bokeh's bundled Tabler 1.68 font, where "flip-vertical" is the left-right mirror
        # icon (drawn across a vertical line). Newer Tabler versions swap the two names.
        # No fixed width, so each button fits its label and icon.
        flip_button_opts = dict(
            button_type="default", align="end", margin=(5, 3),
            icon_size="1.3em", stylesheets=[FLIP_BUTTON_CSS],
        )
        self.reverse_x_button = pn.widgets.Button(
            name="Flip Horizontal", icon="flip-vertical", description="Mirror the spatial plots left to right",
            **flip_button_opts
        )
        self.reverse_y_button = pn.widgets.Button(
            name="Flip Vertical", icon="flip-horizontal", description="Mirror the spatial plots top to bottom",
            **flip_button_opts
        )

        # Controls shown above the spatial plots. A missing channel select is left out, since Panel
        # would otherwise render None as an empty pane that pushes the buttons apart.
        self.view_controls = [w for w in (self.channel_select, self.reverse_x_button, self.reverse_y_button) if w is not None]

    def _build_layout(self):
        """
        This is where the main Panel layout is built.
        We leave it blank in the base class since the Condensed and Expanded viewers will have different layouts.
        """
        raise NotImplementedError("Subclasses must implement _build_layout")

    def _update_plots(self, event):
        """
        This is where you would implement the logic to update the plots based on widget changes.
        The event parameter will contain information about which widget changed and its new value.
        You can use this information to filter your dataframe, update plot parameters, or trigger a redraw of the plots.
        """
        raise NotImplementedError("Subclasses must implement _update_plots")

    def __panel__(self):
        """
        Panel automatically looks for this method.
        It MUST return a Panel viewable object (Row, Column, Pane, etc.)
        """

        return self._build_layout()

class CondensedSpatialViewer(BaseSpatialViewer):
    """
    The specific component for your panel_app.py
    """

    # The condensed plots are small, so a smaller image is enough here.
    MAX_DISPLAY_IMAGE_DIM = 2000

    def _build_layout(self):
        """Builds the 3-panel condensed row."""
        try:
            # Generate raw plots
            master_image, main_expr, main_cluster, category_renderers = self._generate_spatial_plots()

            # Render to concrete Bokeh figures (instead of pn.pane.HoloViews), so we can synchronize some things across each
            bokeh_expr = hv.render(main_expr, backend='bokeh')
            bokeh_cluster = hv.render(main_cluster, backend='bokeh')
            figures_to_link = [bokeh_expr, bokeh_cluster]

            # If a master image exists, render it to Bokeh and add it to the list of figures to link
            if master_image is not None:
                bokeh_master = hv.render(master_image, backend='bokeh')
                figures_to_link.insert(0, bokeh_master)
                self.master_pane = pn.pane.Bokeh(bokeh_master, sizing_mode='stretch_width')
                self._track_image_renderers(bokeh_master, bokeh_expr, bokeh_cluster)
            else:
                self.master_pane = pn.pane.HoloViews(master_image, sizing_mode='stretch_width')

            link_ranges(figures_to_link)
            link_crosshairs(figures_to_link)

            # Restore a carried-over view range (from switching genes) before
            # wiring up capture, so we don't immediately re-report our own
            # restored range as a fresh "change".
            self._apply_restored_range(bokeh_expr)
            self._sync_range_updates(bokeh_expr)
            self._wire_reverse_buttons(bokeh_expr)

            # Worth noting the tradeoff in using the Bokeh pane instead of Holoviews is that we lose
            # some reactivity, but gain access to the underlying Bokeh figure.
            # Hence, why some things like link_ranges has be implemented manually.
            self.expr_pane = pn.pane.Bokeh(bokeh_expr, sizing_mode='stretch_width')
            self.cluster_pane = pn.pane.Bokeh(bokeh_cluster, sizing_mode='stretch_width')

            # Create standalone legend
            needed_width = max(180, max(len(str(name)) for name in self.cluster_cmap) * 7)
            needed_height = max(300, len(self.cluster_cmap) * 22 + 50)
            ghost_legend = self._create_ghost_legend().opts(
                show_legend=True, legend_position="top_left", xaxis=None, yaxis=None, show_frame=False, toolbar=None, width=needed_width, height=needed_height
            )

            bokeh_ghost = hv.render(ghost_legend, backend='bokeh')
            self._sync_cluster_legend_toggle(bokeh_ghost, category_renderers)
            self._force_legend_redraw_on_range_change(bokeh_ghost, bokeh_expr)
            self.legend_pane = pn.Column(pn.pane.Bokeh(bokeh_ghost), width=200, height=300, scroll=True, margin=(0,0,0,0))

            # Build the permanent layout row
            self.main_row = pn.Row(
                self.master_pane, self.expr_pane, self.cluster_pane, self.legend_pane,
                sizing_mode='stretch_both', min_width=1080, margin=(0, 0, 0, 0)
            )

            return pn.Column(self.state_sync, self.pre_layout, self.main_row, sizing_mode='stretch_both', max_width=MAX_CARD_WIDTH, margin=(0, 0, 0, 0))

        except Exception as e:
            traceback.print_exc()
            return pn.pane.Alert(f"Error: {e}", alert_type="danger")

    def _generate_spatial_plots(self):
        """Generates the raw HoloViews objects without wrapping them in Panel layouts."""
        if getattr(self, 'bg_image', None) is not None:
            self.bg_image = self.bg_image.opts(default_tools=["box_zoom", "wheel_zoom", "pan", "reset"], active_tools=["wheel_zoom", "pan"], min_width=275, min_height=300)

        # This gets filled in during the cluster spatial plot creation
        # It is a registry of category to renderer, which can then be
        # used to wire up the ghost legend to toggle visibility of the real cluster plot.
        category_renderers = {}

        # Generate base plots
        expr_plot = create_spatial_plot(self.expression_df, y_col="y_plot", color_col='raw_value',
                                        cmap=self.expression_cmap, title=f"Expression: {self.current_gene}",
                                        cbar_min=self.cbar_min, cbar_max=self.cbar_max, radius=self.marker_radius,
                                        scale_label=self.settings.scale_label)
        cluster_plot = create_spatial_plot(self.clusters_df, y_col="y_plot", color_col='clusters',
                                        cmap=self.cluster_cmap, is_categorical=True, title="Clusters",
                                        category_renderers=category_renderers, radius=self.marker_radius)

        if hasattr(self, 'bg_image_dimmed') and self.bg_image_dimmed is not None:
            main_expr = self.bg_image_dimmed * expr_plot
            main_cluster = self.bg_image_dimmed * cluster_plot
        else:
            main_expr = expr_plot
            main_cluster = cluster_plot

        return self.bg_image, main_expr, main_cluster, category_renderers

    def _init_widgets(self):
        """Initializes widgets and builds the condensed control bar."""
        super()._init_widgets()
        self.left_pre = pn.Column(
            pn.Row(
                *self.view_controls,
                sizing_mode='stretch_width'
            ),
        )

        self.pre_layout = pn.Row(
            self.left_pre,
        )

class ExpandedSpatialViewer(BaseSpatialViewer):
    """
    The specific component for your panel_app_expanded.py
    """

    def _build_layout(self):
        try:
            # Generate Raw Plots
            master_image, main_expr, main_cluster, category_renderers = self._generate_spatial_plots()

            # Render to concrete Bokeh figures (instead of pn.pane.HoloViews), so we can synchronize some things across each
            bokeh_expr = hv.render(main_expr, backend='bokeh')
            bokeh_cluster = hv.render(main_cluster, backend='bokeh')
            figures_to_link = [bokeh_expr, bokeh_cluster]

            # If a master image exists, render it to Bokeh and add it to the list of figures to link
            if master_image is not None:
                bokeh_master = hv.render(master_image, backend='bokeh')
                figures_to_link.insert(0, bokeh_master)
                self.master_pane = pn.pane.Bokeh(bokeh_master, sizing_mode='stretch_width')
                self._track_image_renderers(bokeh_master, bokeh_expr, bokeh_cluster)
            else:
                self.master_pane = pn.pane.HoloViews(master_image, sizing_mode='stretch_width')

            link_ranges(figures_to_link)
            link_crosshairs(figures_to_link)

            # Restore a carried-over view range (from switching genes) before
            # wiring up capture, so we don't immediately re-report our own
            # restored range as a fresh "change".
            self._apply_restored_range(bokeh_expr)
            self._sync_range_updates(bokeh_expr)
            self._wire_reverse_buttons(bokeh_expr)

            # Worth noting the tradeoff in using the Bokeh pane instead of Holoviews is that we lose
            # some reactivity, but gain access to the underlying Bokeh figure.
            # Hence, why some things like link_ranges has be implemented manually.
            self.expr_pane = pn.pane.Bokeh(bokeh_expr, sizing_mode='stretch_width')
            self.cluster_pane = pn.pane.Bokeh(bokeh_cluster, sizing_mode='stretch_width')

            needed_width = max(180, max(len(str(name)) for name in self.cluster_cmap) * 7)
            needed_height = max(300, len(self.cluster_cmap) * 22 + 50)
            ghost_legend = self._create_ghost_legend().opts(
                show_legend=True, legend_position="top_left", xaxis=None, yaxis=None, show_frame=False, toolbar=None, width=needed_width, height=needed_height
            )

            bokeh_ghost = hv.render(ghost_legend, backend='bokeh')
            self._sync_cluster_legend_toggle(bokeh_ghost, category_renderers)
            self._force_legend_redraw_on_range_change(bokeh_ghost, bokeh_expr)
            self.legend_pane = pn.Column(pn.pane.Bokeh(bokeh_ghost), width=200, height=300, scroll=True, margin=(0,0,0,0))

            self.main_row = pn.Row(self.master_pane, self.expr_pane, self.cluster_pane, self.legend_pane, sizing_mode='stretch_width')

            self.spatial_grid_container = pn.Column(self.main_row, sizing_mode='stretch_width')

            ### UMAP
            expr_umap, cluster_umap, umap_category_renderers = self._generate_umap_plots()
            bokeh_expr_umap = hv.render(expr_umap, backend='bokeh')
            bokeh_cluster_umap = hv.render(cluster_umap, backend='bokeh')
            umap_figures_to_link = [bokeh_expr_umap, bokeh_cluster_umap]

            expr_umap_pane = pn.pane.Bokeh(bokeh_expr_umap, sizing_mode='stretch_width')
            cluster_umap_pane = pn.pane.Bokeh(bokeh_cluster_umap, sizing_mode='stretch_width')

            umap_ghost_legend = self._create_ghost_legend().opts(
                show_legend=True, legend_position="top_left", xaxis=None, yaxis=None, show_frame=False, toolbar=None, width=needed_width, height=needed_height
                )

            link_ranges(umap_figures_to_link)
            link_crosshairs(umap_figures_to_link)

            bokeh_umap_ghost = hv.render(umap_ghost_legend, backend='bokeh')
            self._sync_cluster_legend_toggle(bokeh_umap_ghost, umap_category_renderers)
            self._force_legend_redraw_on_range_change(bokeh_umap_ghost, bokeh_cluster_umap)
            umap_legend_container = pn.Column(pn.pane.Bokeh(bokeh_umap_ghost), width=200, height=300, scroll=True, margin=(0, 0, 0, 0))

            self.umap_row_container = pn.Row(expr_umap_pane, cluster_umap_pane, umap_legend_container, sizing_mode='stretch_width')

            ### Violin
            violin_base = create_violin_plot(self.df, y_col='raw_value', group_col='clusters', cmap=self.cluster_cmap, title=f"Expression Distribution: {self.current_gene} by Cluster",
                                             scale_label=self.settings.scale_label)
            self.violin_row_container = pn.Row(violin_base, sizing_mode='stretch_width')

            return pn.Column(
                self.state_sync, self.pre_layout, self.spatial_grid_container,
                pn.layout.Divider(margin=(20, 0)), self.umap_row_container,
                pn.layout.Divider(margin=(20, 0)), self.violin_row_container,
                sizing_mode='stretch_both', max_width=MAX_CARD_WIDTH
            )
        except Exception as e:
            traceback.print_exc()
            return pn.pane.Alert(f"Error: {e}", alert_type="danger")

    def _generate_spatial_plots(self):
        """Generates raw objects and prepares the background zoom attributes."""
        if getattr(self, 'bg_image', None) is not None:
            self.bg_image = self.bg_image.opts(default_tools=["box_zoom", "wheel_zoom", "pan", "reset"], active_tools=["wheel_zoom", "pan"], min_width=EXPANDED_PLOT_MIN_WIDTH, min_height=EXPANDED_PLOT_MIN_HEIGHT)

        # This gets filled in during the cluster spatial plot creation
        # It is a registry of category to renderer, which can then be
        # used to wire up the ghost legend to toggle visibility of the real cluster plot.
        category_renderers = {}

        # Main row
        expr_plot = create_spatial_plot(self.expression_df, y_col="y_plot", color_col='raw_value',
                                        cmap=self.expression_cmap, title=f"Expression: {self.current_gene}",
                                        cbar_min=self.cbar_min, cbar_max=self.cbar_max, min_height=EXPANDED_PLOT_MIN_HEIGHT,
                                        min_width=EXPANDED_PLOT_MIN_WIDTH, radius=self.marker_radius,
                                        scale_label=self.settings.scale_label)
        cluster_plot = create_spatial_plot(self.clusters_df, y_col="y_plot", color_col='clusters',
                                        cmap=self.cluster_cmap, is_categorical=True, title="Clusters",
                                        category_renderers=category_renderers, min_height=EXPANDED_PLOT_MIN_HEIGHT,
                                        min_width=EXPANDED_PLOT_MIN_WIDTH, radius=self.marker_radius)

        self.master_image = self.bg_image

        # Create the image + plot overlays.
        if hasattr(self, 'bg_image_dimmed') and self.bg_image_dimmed is not None:
            main_expr = self.bg_image_dimmed * expr_plot
            main_cluster = self.bg_image_dimmed * cluster_plot
        else:
            main_expr = expr_plot
            main_cluster = cluster_plot

        return self.bg_image, main_expr, main_cluster, category_renderers

    def _generate_umap_plots(self):
        umap_category_renderers = {}
        expr_umap = create_umap_plot(
            self.umap_df, color_col='raw_value', cmap=self.expression_cmap, is_categorical=False,
            title=f"{self.current_gene} Expression", cbar_min=self.cbar_min, cbar_max=self.cbar_max, radius=self.umap_marker_radius,
            scale_label=self.settings.scale_label
            )
        cluster_umap = create_umap_plot(
            self.umap_df, color_col='clusters', cmap=self.cluster_cmap, is_categorical=True,
            title="Clusters", category_renderers=umap_category_renderers, radius=self.umap_marker_radius
            )
        return expr_umap, cluster_umap, umap_category_renderers

    def _init_widgets(self):
        super()._init_widgets()
        self.display_name = pn.widgets.TextInput(
            name="Display name",
            placeholder="Name this display to save...",
            width=250,
            visible=not self.nosave,
        )
        self.save_button = pn.widgets.Button(
            name="Save settings", button_type="primary", width=100, align="end"
            , visible=not self.nosave
        )
        self.make_default = pn.widgets.Checkbox(
            name="Make this the default display", value=False
            , visible=not self.nosave
        )

        # Build the pre_layout
        self.left_pre = pn.Column(
            pn.Row(
                *self.view_controls,
                sizing_mode='stretch_width'
            ),
        )

        self.right_pre = pn.Column(
            pn.Row(
                self.display_name,
                self.save_button,
            ),
            self.make_default,
            align="end"
        )

        self.pre_layout = pn.Row(
            self.left_pre,
            self.right_pre
        )

        # Emit a DOM event instead of changing a URL param
        # Pass the active states of the widgets down to the JS context (some things, like gene_symbol are already in the frontend)
        self.save_button.js_on_click(
            args={
                'name_input': self.display_name,
                'default_cb': self.make_default,
                'dataset_id': self.settings.dataset_id
            },
            code=f"""
            // Create a custom event containing all the widget values
            const evt = new CustomEvent(`save_spatial_display_${{dataset_id}}`, {{
                detail: {{
                    displayName: name_input.value,
                    makeDefault: default_cb.active,
                }}
            }});

            // Dispatch it to the host window so the vanilla JS listener catches it instantly
            window.dispatchEvent(evt);
            """)  # noqa: F541
