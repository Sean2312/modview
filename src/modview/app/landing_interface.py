# app/landing_interface.py

from dash import html, dcc


# ---------------------------------------------------------------------------
# Shared field styles
# ---------------------------------------------------------------------------

INPUT_STYLE = {
    "width": "100%",
    "height": "28px",
    "padding": "0 10px",
    "fontSize": "12px",
    "fontFamily": "'DM Mono', 'Courier New', monospace",
    "border": "1.5px solid #c9cdd3",
    "borderRadius": "8px",
    "backgroundColor": "#eceef1",
    "color": "#000000",
    "outline": "none",
    "marginBottom": "8px",
}

LABEL_STYLE = {
    "color": "#7f8c8d",
    "fontFamily": "'DM Mono', 'Courier New', monospace",
    "fontWeight": "600",
    "fontSize": "16px",
    "letterSpacing": "0.1em",
    "textTransform": "uppercase",
    "marginBottom": "4px",
    "display": "block",
}

LABEL_STYLE_LIGHT = {
    **LABEL_STYLE,
    "color": "#ffffff",
}

SUBLABEL_STYLE_LIGHT = {
    "color": "#7f8c8d",
    "fontFamily": "'DM Mono', 'Courier New', monospace",
    "fontWeight": "600",
    "fontSize": "12px",
    "letterSpacing": "0.05em",
    "marginBottom": "6px",
    "display": "block",
}

RADIO_LABEL_STYLE_LIGHT = {
    "color": "#ffffff",
    "fontSize": "13px",
    "marginRight": "16px",
}

FILE_CHIP_STYLE = {
    "display": "inline-block",
    "backgroundColor": "rgba(255,255,255,0.1)",
    "border": "1px solid rgba(255,255,255,0.25)",
    "borderRadius": "6px",
    "padding": "4px 10px",
    "fontSize": "11px",
    "color": "#ffffff",
    "marginTop": "8px",
    "marginRight": "6px",
}

# ---------------------------------------------------------------------------
# Per-tab colors
# ---------------------------------------------------------------------------

GENOMIC_BG = "rgba(255, 255, 255, 0.5)"
GENOMIC_BORDER = "#003049"
TRANSCRIPTOMIC_BG = "#941c2f"

# Sublabels re-themed for the transcriptomic tab. Inputs look the same on
# both tabs (gray background/border, black text), so no red override here.
TRANSCRIPTOMIC_SUBLABEL_STYLE = {**SUBLABEL_STYLE_LIGHT, "color": "#8A8B92"}
TRANSCRIPTOMIC_INPUT_STYLE = INPUT_STYLE


TAB_BOX_BG = "#eceef1"
TAB_UNSELECTED_TEXT = "#7f8c8d"

# The gray box that wraps both tabs. Unselected tabs are transparent on top
# of this, so they blend into the box and read as one piece; only the
# selected tab's white pill stands out.
TABS_CONTAINER_STYLE = {
    "backgroundColor": TAB_BOX_BG,
    "borderRadius": "12px",
    "padding": "4px",
    "display": "flex",
    "gap": "4px",
    "border": "none",
    "flex": "0 0 auto",
    "marginBottom": "16px",
    "width": "100%",
    "boxSizing": "border-box",
}


def _tab_style_unselected():
    return {
        "fontFamily": "'DM Mono', 'Courier New', monospace",
        "fontWeight": "600",
        "fontSize": "14px",
        "letterSpacing": "0.05em",
        "textTransform": "uppercase",
        "padding": "8px 16px",
        "border": "none",
        "borderRadius": "8px",
        "backgroundColor": "transparent",
        "color": TAB_UNSELECTED_TEXT,
        "flex": "1",
        "textAlign": "center",
        "boxSizing": "border-box",
    }


def _tab_style_selected(color):
    return {
        "fontFamily": "'DM Mono', 'Courier New', monospace",
        "fontWeight": "700",
        "fontSize": "14px",
        "letterSpacing": "0.05em",
        "textTransform": "uppercase",
        "padding": "8px 16px",
        "border": "none",
        "borderRadius": "8px",
        "backgroundColor": "#ffffff",
        "color": color,
        "flex": "1",
        "textAlign": "center",
        "boxSizing": "border-box",
    }


GENOMIC_TAB_STYLE = _tab_style_unselected()
GENOMIC_TAB_SELECTED_STYLE = _tab_style_selected(GENOMIC_BORDER)
TRANSCRIPTOMIC_TAB_STYLE = _tab_style_unselected()
TRANSCRIPTOMIC_TAB_SELECTED_STYLE = _tab_style_selected(TRANSCRIPTOMIC_BG)


def _tab_label(text: str):
    """A tab label with a small "live" dot before the text. The dot uses
    currentColor, so it takes on the tab's own text color; it's only shown
    when the tab is selected (see .tab-live-dot in modview.css)."""
    return html.Span(
        [
            html.Span(
                className="tab-live-dot",
                style={
                    "display": "inline-block",
                    "width": "7px",
                    "height": "7px",
                    "borderRadius": "50%",
                    "backgroundColor": "currentColor",
                    "marginRight": "6px",
                    "flex": "0 0 auto",
                }
            ),
            text,
        ],
        style={"display": "inline-flex", "alignItems": "center", "justifyContent": "center"},
    )


# ---------------------------------------------------------------------------
# Form wrapper — invisible; it only lays the sections out in a column with a
# gap between them. Each section draws its own box (see _section_box_style
# below) instead of the form having one shared box. No overflow/minHeight
# clamp — if the sections don't fit the viewport, the page scrolls rather
# than this wrapper scrolling internally.
# ---------------------------------------------------------------------------

CARD_STYLE = {
    "display": "flex",
    "flexDirection": "column",
    "gap": "16px",
    "flex": "1",
    "padding": "4px 2px",
}


def _section_box_style(color):
    """Style for one form section (Input Files, Filters, ...): its own
    white box with a color-matched border, separated from its siblings by
    CARD_STYLE's gap rather than sitting inside one shared card."""
    return {
        "flex": "0 0 auto",
        "display": "flex",
        "flexDirection": "column",
        "backgroundColor": "#ffffff",
        "border": f"2px solid {color}",
        "borderRadius": "10px",
        "padding": "14px 16px",
        "boxShadow": "0 6px 16px rgba(0,0,0,0.12)",
    }


GENOMIC_SECTION_STYLE = _section_box_style(GENOMIC_BORDER)
TRANSCRIPTOMIC_SECTION_STYLE = _section_box_style(TRANSCRIPTOMIC_BG)

# ---------------------------------------------------------------------------
# Run button — lives outside the colored card, full width, green
# ---------------------------------------------------------------------------

RUN_BUTTON_STYLE = {
    "width": "60%",
    "height": "38px",
    "backgroundColor": "#00AD0E",
    "color": "#ffffff",
    "border": "none",
    "borderRadius": "30px",
    "fontFamily": "'DM Mono', 'Courier New', monospace",
    "fontWeight": "700",
    "fontSize": "12px",
    "letterSpacing": "0.08em",
    "textTransform": "uppercase",
    "cursor": "pointer",
    "marginTop": "10px",
    "flex": "0 0 auto",
    "alignSelf": "center"
}

RUN_ERROR_STYLE = {
    "color": "#e74c3c",
    "fontFamily": "'DM Mono', 'Courier New', monospace",
    "fontWeight": "600",
    "fontSize": "12px",
    "textAlign": "center",
    "marginTop": "8px",
    "minHeight": "16px",
    "flex": "0 0 auto",
}

# ---------------------------------------------------------------------------
# Accent + panel styling
# ---------------------------------------------------------------------------

ACCENT_COLOR = "#FF8811"

PANEL_STYLE = {
    "backgroundColor": "#eceef1",
    "border": f"1.5px solid {GENOMIC_BORDER}",
    "borderRadius": "12px",
    "padding": "10px 14px",
}

# A panel that should stretch to fill the height of its flex row (used when
# panels sit side by side and should end up the same height).
PANEL_STYLE_FILL = {
    **PANEL_STYLE,
    "flex": "1",
    "display": "flex",
    "flexDirection": "column",
    "minHeight": "0",
    "overflowY": "auto",
}

# A section sized to its own content, stacked linearly with siblings (used
# for the Input Files / Filters / Reference / Target sections). No box —
# the fields sit directly on the form div's own background. Never shrinks
# below its content's natural size — if everything doesn't fit, the form
# (CARD_STYLE) scrolls instead of squeezing sections into each other.
PANEL_STYLE_AUTO = {
    "flex": "0 0 auto",
    "display": "flex",
    "flexDirection": "column",
}

# Small inline warning/info banner (e.g. shown below the Filters header).
INFO_BOX_STYLE = {
    "position": "relative",
    "backgroundColor": "rgba(255, 183, 3, 0.15)",
    "border": f"1px solid {ACCENT_COLOR}",
    "borderRadius": "8px",
    "padding": "6px 10px 6px 30px",
    "marginBottom": "12px",
    "fontFamily": "'DM Mono', 'Courier New', monospace",
    "fontSize": "12px",
    "lineHeight": "1.4",
    "color": "#FF8811",
}

INFO_BOX_ICON_STYLE = {
    "position": "absolute",
    "top": "6px",
    "left": "8px",
    "width": "14px",
    "height": "14px",
    "borderRadius": "50%",
    "backgroundColor": ACCENT_COLOR,
    "color": "#ffffff",
    "fontSize": "10px",
    "fontWeight": "700",
    "fontFamily": "'DM Mono', 'Courier New', monospace",
    "display": "flex",
    "alignItems": "center",
    "justifyContent": "center",
    "lineHeight": "1",
}

# ---------------------------------------------------------------------------
# Left form panel — the picture (set on the page background) shows through
# everywhere else, so no separate right-hand element is needed.
# ---------------------------------------------------------------------------

LEFT_HALF_STYLE = {
    # Fluid width: shrinks with the viewport down to a floor (so fields
    # never get cramped/overlapping) and grows up to a cap (so it doesn't
    # dominate very wide screens). Below the floor, the panel simply claims
    # a larger share of a small window instead of shrinking further.
    "width": "clamp(600px, 32vw, 560px)",
    "flex": "0 0 auto",
    "display": "flex",
    "flexDirection": "column",
    "backgroundColor": "rgba(247, 248, 250, 0)",
    "boxSizing": "border-box",
    "margin": "24px 0",
}

# The form content stacked inside the left panel. No minHeight:0/overflow
# clamp here — content is left free to grow so the page scrolls instead of
# this panel scrolling internally.
LEFT_CONTENT_STYLE = {
    "flex": "1",
    "display": "flex",
    "flexDirection": "column",
    "padding": "14px 20px 16px",
    "boxSizing": "border-box",
}


def panel_header(text: str) -> dict:
    """Returns a style dict; pair with the bullet span in the callback file."""
    return {**LABEL_STYLE_LIGHT, "marginBottom": "12px", "display": "block"}

# ---------------------------------------------------------------------------
# Layout
# ---------------------------------------------------------------------------

def _default_tab_content():
    from modview.app.landing_callbacks import _genomic_form
    return _genomic_form()


def create_config_layout():
    return html.Div(
        style={
            "width": "100%",
            "minHeight": "100vh",
            "backgroundColor": "#f7f8fa",
            "backgroundImage": "url('/assets/modview_landscape.png')",
            "backgroundSize": "cover",
            "backgroundPosition": "center",
            "backgroundRepeat": "no-repeat",
            "backgroundAttachment": "fixed",
            "fontFamily": "'DM Mono', 'Courier New', monospace",
            "display": "flex",
            "flexDirection": "column",
        },
        children=[
            # -- Header: spans the full width of the screen --------------
            _config_header(),

            # -- Body: the form panel is centered; the picture shows
            # through everywhere else. If the form is taller than the
            # viewport, the page scrolls (no minHeight:0/overflow clamp
            # here) rather than the form scrolling internally. -----------
            html.Div(
                style={"flex": "1", "display": "flex", "flexDirection": "row", "justifyContent": "center"},
                children=[
                    html.Div(
                        style=LEFT_HALF_STYLE,
                        children=[
                            html.Div(
                                style=LEFT_CONTENT_STYLE,
                                children=[
                                    dcc.Tabs(
                                        id="alignment-tabs",
                                        value="genomic",
                                        style=TABS_CONTAINER_STYLE,
                                        children=[
                                            dcc.Tab(
                                                label=_tab_label("Genomic"), value="genomic",
                                                style=GENOMIC_TAB_STYLE,
                                                selected_style=GENOMIC_TAB_SELECTED_STYLE,
                                            ),
                                            dcc.Tab(
                                                label=_tab_label("Transcriptomic"), value="transcriptomic",
                                                style=TRANSCRIPTOMIC_TAB_STYLE,
                                                selected_style=TRANSCRIPTOMIC_TAB_SELECTED_STYLE,
                                            ),
                                        ],
                                    ),
                                    html.Div(
                                        id="config-tab-content",
                                        style={
                                            "flex": "1",
                                            "display": "flex",
                                            "flexDirection": "column",
                                        },
                                        # Pre-rendered with the default ("genomic") tab's
                                        # fields rather than left empty. Deferred import:
                                        # landing_callbacks imports from this module, so a
                                        # top-level import back would be circular; this one
                                        # only runs once both modules are fully loaded.
                                        # Without this, run-button's own State fields
                                        # (file-type, target-value, ...) briefly don't exist
                                        # yet on first paint, since they'd otherwise only
                                        # appear after the alignment-tabs callback round-trip.
                                        children=_default_tab_content(),
                                    ),
                                    html.Button(
                                        "Run analysis",
                                        id="run-button",
                                        n_clicks=0,
                                        style=RUN_BUTTON_STYLE,
                                    ),
                                    # dcc.Loading watches its children's own
                                    # callback Outputs; run-error-message is
                                    # one of run_analysis's two Outputs, so
                                    # wrapping it here ties the spinner to
                                    # that callback's in-flight duration.
                                    # fullscreen=True renders it centered
                                    # over the whole viewport regardless of
                                    # this div's own (small) size.
                                    dcc.Loading(
                                        fullscreen=True,
                                        type="circle",
                                        color="#2c3e50",
                                        overlay_style={
                                            "visibility": "visible",
                                            "filter": "blur(3px)",
                                            "backgroundColor": "rgba(247,248,250,0.6)",
                                        },
                                        children=html.Div(
                                            id="run-error-message",
                                            style=RUN_ERROR_STYLE,
                                        ),
                                    ),
                                ],
                            ),
                        ],
                    ),
                ],
            ),

            # -- file browser modal + its state --
            dcc.Store(id="browser-open-store", data=False),
            dcc.Store(id="browser-target-store", data=None),
            dcc.Store(id="browser-dir-store", data=None),
            dcc.Store(id="browser-selected-store", data=[]),
            create_file_browser_modal(),

            # -- grouped-file-paths format help modal + its state --
            dcc.Store(id="format-help-open-store", data=False),
            create_group_format_help_modal(),
        ],
    )


def _config_header():
    return html.Div(
        style={
            "display": "flex",
            "alignItems": "baseline",
            "gap": "14px",
            "padding": "12px 20px",
            "borderBottom": "2px solid #2c3e50",
            "backgroundColor": "#ffffff",
            "flex": "0 0 auto",
        },
        children=[
            html.Span(
                "modview",
                style={
                    "fontSize": "18px", "fontWeight": "700",
                    "letterSpacing": "0.05em", "textTransform": "uppercase",
                    "color": "#2c3e50",
                    "fontFamily": "'DM Mono', 'Courier New', monospace",
                },
            ),
            html.Span("//", style={"color": "#bdc3c7", "fontSize": "18px"}),
            html.Span(
                "configure analysis",
                style={
                    "fontSize": "13px", "color": "#7f8c8d",
                    "fontFamily": "'DM Mono', 'Courier New', monospace",
                },
            ),
        ],
    )

BROWSE_BUTTON_STYLE = {
    "height": "28px",
    "padding": "0 12px",
    "backgroundColor": "rgba(255,255,255,0.1)",
    "border": "1px solid #003049",
    "borderRadius": "8px",
    "color": "#ffffff",
    "fontFamily": "'DM Mono', 'Courier New', monospace",
    "fontSize": "11px",
    "cursor": "pointer",
    "marginLeft": "8px",
    "whiteSpace": "nowrap",
}

# Browse buttons that sit on the genomic tab's white panels — same shape as
# BROWSE_BUTTON_STYLE (used by the dark file-browser modal) but with the
# navy-on-white treatment instead of white-on-dark.
GENOMIC_BROWSE_BUTTON_STYLE = {
    **BROWSE_BUTTON_STYLE,
    "backgroundColor": "#003049",
    "border": f"1px solid #ffffff",
    "color": "#ffffff",
}

# Same shape, transcriptomic-tab red instead of genomic navy.
TRANSCRIPTOMIC_BROWSE_BUTTON_STYLE = {
    **BROWSE_BUTTON_STYLE,
    "backgroundColor": TRANSCRIPTOMIC_BG,
    "border": f"1px solid #ffffff",
    "color": "#ffffff",
}

# Small circular "?" button that sits next to a field label and opens a
# help popup (e.g. the grouped-file-paths format guide).
HELP_BUTTON_STYLE = {
    "display": "inline-flex",
    "alignItems": "center",
    "justifyContent": "center",
    "width": "16px",
    "height": "16px",
    "borderRadius": "50%",
    "border": "1.5px solid #7f8c8d",
    "color": "#7f8c8d",
    "backgroundColor": "transparent",
    "fontSize": "10px",
    "fontWeight": "700",
    "fontFamily": "'DM Mono', 'Courier New', monospace",
    "cursor": "pointer",
    "padding": "0",
    "lineHeight": "1",
}


def create_file_browser_modal():
    return html.Div(
        id="file-browser-overlay",
        style={"display": "none"},
        children=[
            html.Div(
                style={
                    "backgroundColor": "#1a1f2e",
                    "borderRadius": "12px",
                    "padding": "20px",
                    "width": "560px",
                    "maxHeight": "70vh",
                    "display": "flex",
                    "flexDirection": "column",
                    "color": "#ffffff",
                    "fontFamily": "'DM Mono', 'Courier New', monospace",
                },
                children=[
                    html.Div(
                        style={
                            "display": "flex", "justifyContent": "space-between",
                            "alignItems": "center", "marginBottom": "10px",
                        },
                        children=[
                            html.Span(
                                id="browser-current-path-label",
                                style={
                                    "fontSize": "11px", "color": "#9aa5b1",
                                    "overflow": "hidden", "textOverflow": "ellipsis",
                                    "whiteSpace": "nowrap", "flex": "1",
                                },
                            ),
                            html.Button(
                                "✕", id="browser-close-button",
                                style={
                                    "background": "none", "border": "none",
                                    "color": "#ffffff", "cursor": "pointer",
                                    "fontSize": "16px", "marginLeft": "10px",
                                },
                            ),
                        ],
                    ),
                    html.Button(
                        "⬆ Up one level", id="browser-up-button",
                        style={**BROWSE_BUTTON_STYLE, "marginLeft": "0", "marginBottom": "10px"},
                    ),
                    html.Div(
                        id="browser-listing",
                        style={
                            "overflowY": "auto", "flex": "1",
                            "border": "1px solid rgba(255,255,255,0.1)",
                            "borderRadius": "8px", "padding": "6px",
                        },
                    ),
                    html.Button(
                        "Add selected",
                        id="browser-add-button",
                        style={**BROWSE_BUTTON_STYLE, "marginLeft": "0", "marginTop": "10px", "width": "100%"},
                    ),
                ],
            ),
        ],
    )


def create_group_format_help_modal():
    """Step-by-step guide for grouping sample file paths by condition,
    e.g. [HEK] / [UHRR] headers with a blank line between groups."""
    step_style = {"marginBottom": "6px", "lineHeight": "1.5"}
    example_style = {
        "backgroundColor": "#283044",
        "border": f"1px solid {ACCENT_COLOR}",
        "borderRadius": "8px",
        "padding": "10px 14px",
        "marginTop": "10px",
        "fontSize": "12px",
        "whiteSpace": "pre",
        "color": "#ffffff",
    }
    return html.Div(
        id="format-help-overlay",
        style={"display": "none"},
        children=[
            html.Div(
                style={
                    "backgroundColor": "#1a1f2e",
                    "borderRadius": "12px",
                    "padding": "20px",
                    "width": "480px",
                    "maxHeight": "70vh",
                    "overflowY": "auto",
                    "display": "flex",
                    "flexDirection": "column",
                    "color": "#ffffff",
                    "fontFamily": "'DM Mono', 'Courier New', monospace",
                },
                children=[
                    html.Div(
                        style={
                            "display": "flex", "justifyContent": "space-between",
                            "alignItems": "center", "marginBottom": "10px",
                        },
                        children=[
                            html.Span(
                                "Grouping files by condition",
                                style={"fontSize": "13px", "fontWeight": "700", "letterSpacing": "0.05em"},
                            ),
                            html.Button(
                                "✕", id="format-help-close-button",
                                style={
                                    "background": "none", "border": "none",
                                    "color": "#ffffff", "cursor": "pointer",
                                    "fontSize": "16px", "marginLeft": "10px",
                                },
                            ),
                        ],
                    ),
                    html.Ol(
                        style={"fontSize": "12px", "paddingLeft": "18px", "margin": "0"},
                        children=[
                            html.Li("Click “Browse…” to add files, or paste absolute paths directly.", style=step_style),
                            html.Li("Start each condition with a header in square brackets, e.g. [HEK].", style=step_style),
                            html.Li("List that condition's file paths on the lines below it — one per line.", style=step_style),
                            html.Li("Leave one blank line before the next condition's header.", style=step_style),
                            html.Li("Repeat for as many conditions as you need — there's no fixed limit.", style=step_style),
                        ],
                    ),
                    html.Div("[HEK]\n/data/sample1\n/data/sample2\n\n[UHRR]\n/data/sample3", style=example_style),
                ],
            ),
        ],
    )