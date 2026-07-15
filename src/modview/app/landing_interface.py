# app/landing_interface.py

from dash import html, dcc


# ---------------------------------------------------------------------------
# Shared field styles
# ---------------------------------------------------------------------------

INPUT_STYLE = {
    "width": "100%",
    "height": "34px",
    "padding": "0 10px",
    "fontSize": "13px",
    "fontFamily": "'DM Mono', 'Courier New', monospace",
    "border": "1.5px solid #003049",
    "borderRadius": "8px",
    "backgroundColor": "#FFFFFF",
    "color": "#003049",
    "outline": "none",
    "marginBottom": "14px",
}

LABEL_STYLE = {
    "color": "#7f8c8d",
    "fontFamily": "'DM Mono', 'Courier New', monospace",
    "fontWeight": "600",
    "fontSize": "18px",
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
    "color": "#003049",
    "fontFamily": "'DM Mono', 'Courier New', monospace",
    "fontWeight": "600",
    "fontSize": "11px",
    "letterSpacing": "0.05em",
    "marginBottom": "4px",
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


def _tab_style_unselected():
    return {
        "fontFamily": "'DM Mono', 'Courier New', monospace",
        "fontWeight": "600",
        "fontSize": "12px",
        "letterSpacing": "0.05em",
        "textTransform": "uppercase",
        "padding": "12px 20px",
        "border": "none",
        "borderRadius": "10px 10px 0 0",
        "backgroundColor": "#eceef1",
        "color": "#7f8c8d",
    }


def _tab_style_selected(color):
    return {
        "fontFamily": "'DM Mono', 'Courier New', monospace",
        "fontWeight": "700",
        "fontSize": "12px",
        "letterSpacing": "0.05em",
        "textTransform": "uppercase",
        "padding": "12px 20px",
        "border": "none",
        "borderRadius": "10px 10px 0 0",
        "backgroundColor": color,
        "color": "#ffffff",
    }


GENOMIC_TAB_STYLE = _tab_style_unselected()
GENOMIC_TAB_SELECTED_STYLE = _tab_style_selected(GENOMIC_BORDER)
TRANSCRIPTOMIC_TAB_STYLE = _tab_style_unselected()
TRANSCRIPTOMIC_TAB_SELECTED_STYLE = _tab_style_selected(TRANSCRIPTOMIC_BG)


# ---------------------------------------------------------------------------
# Card (form background) — squared corner flush against the active tab.
# Laid out as a flex column so it can stretch to fill the space left
# available beneath the tabs without the page needing to scroll.
# ---------------------------------------------------------------------------

CARD_STYLE = {
    "borderRadius": "0 0 10px 10px",
    "padding": "24px",
    "display": "flex",
    "flexDirection": "column",
    "gap": "16px",
    "flex": "1",
    "minHeight": "0",
}

# ---------------------------------------------------------------------------
# Run button — lives outside the colored card, full width, green
# ---------------------------------------------------------------------------

RUN_BUTTON_STYLE = {
    "width": "25%",
    "height": "50px",
    "backgroundColor": "#00AD0E",
    "color": "#ffffff",
    "border": "none",
    "borderRadius": "30px",
    "fontFamily": "'DM Mono', 'Courier New', monospace",
    "fontWeight": "700",
    "fontSize": "13px",
    "letterSpacing": "0.08em",
    "textTransform": "uppercase",
    "cursor": "pointer",
    "marginTop": "16px",
    "flex": "0 0 auto",
    "alignSelf": "center"
}

# ---------------------------------------------------------------------------
# Accent + panel styling
# ---------------------------------------------------------------------------

ACCENT_COLOR = "#ffb703"

PANEL_STYLE = {
    "backgroundColor": "#eceef1",
    "border": f"1.5px solid {GENOMIC_BORDER}",
    "borderRadius": "12px",
    "padding": "18px 20px",
}

# A panel that should stretch to fill the height of its flex row (used for
# the Input Files / Filters / Reference panels so the two side-by-side
# blocks end up the same height).
PANEL_STYLE_FILL = {
    **PANEL_STYLE,
    "flex": "1",
    "display": "flex",
    "flexDirection": "column",
    "minHeight": "0",
    "overflowY": "auto",
}

# Small inline warning/info banner (e.g. shown below the Filters header).
INFO_BOX_STYLE = {
    "position": "relative",
    "backgroundColor": "rgba(255, 183, 3, 0.15)",
    "border": f"1px solid {ACCENT_COLOR}",
    "borderRadius": "8px",
    "padding": "10px 12px 10px 34px",
    "marginBottom": "14px",
    "fontFamily": "'DM Mono', 'Courier New', monospace",
    "fontSize": "11px",
    "lineHeight": "1.5",
    "color": GENOMIC_BORDER,
}

INFO_BOX_ICON_STYLE = {
    "position": "absolute",
    "top": "10px",
    "left": "10px",
    "width": "16px",
    "height": "16px",
    "borderRadius": "50%",
    "backgroundColor": ACCENT_COLOR,
    "color": "#ffffff",
    "fontSize": "11px",
    "fontWeight": "700",
    "fontFamily": "'DM Mono', 'Courier New', monospace",
    "display": "flex",
    "alignItems": "center",
    "justifyContent": "center",
    "lineHeight": "1",
}


def panel_header(text: str) -> dict:
    """Returns a style dict; pair with the bullet span in the callback file."""
    return {**LABEL_STYLE_LIGHT, "marginBottom": "12px", "display": "block"}

# ---------------------------------------------------------------------------
# Layout
# ---------------------------------------------------------------------------

def create_config_layout():
    return html.Div(
        style={
            "width": "100%",
            "height": "100vh",
            "overflow": "hidden",
            "backgroundColor": "#f7f8fa",
            "backgroundImage": "url('/assets/modview_landscape.png')",
            "backgroundSize": "cover",
            "backgroundPosition": "center",
            "backgroundRepeat": "no-repeat",
            "fontFamily": "'DM Mono', 'Courier New', monospace",
            "display": "flex",
            "flexDirection": "column",
        },
        children=[
            _config_header(),
            html.Div(
                style={
                    "maxWidth": "1100px",
                    "width": "100%",
                    "margin": "0 auto",
                    "padding": "0 20px 20px",
                    "flex": "1",
                    "minHeight": "0",
                    "display": "flex",
                    "flexDirection": "column",
                },
                children=[
                    dcc.Tabs(
                        id="alignment-tabs",
                        value="genomic",
                        style={"borderBottom": "none", "flex": "0 0 auto"},
                        children=[
                            dcc.Tab(
                                label="Genomic", value="genomic",
                                style=GENOMIC_TAB_STYLE,
                                selected_style=GENOMIC_TAB_SELECTED_STYLE,
                            ),
                            dcc.Tab(
                                label="Transcriptomic", value="transcriptomic",
                                style=TRANSCRIPTOMIC_TAB_STYLE,
                                selected_style=TRANSCRIPTOMIC_TAB_SELECTED_STYLE,
                            ),
                        ],
                    ),
                    html.Div(
                        id="config-tab-content",
                        style={
                            "flex": "1",
                            "minHeight": "0",
                            "display": "flex",
                            "flexDirection": "column",
                        },
                    ),
                    html.Button(
                        "Run analysis",
                        id="run-button",
                        n_clicks=0,
                        style=RUN_BUTTON_STYLE,
                    ),
                ],
            ),
            # -- file browser modal + its state --
            dcc.Store(id="browser-open-store", data=False),
            dcc.Store(id="browser-target-store", data=None),
            dcc.Store(id="browser-dir-store", data=None),
            dcc.Store(id="browser-selected-store", data=[]),
            create_file_browser_modal(),
        ],
    )


def _config_header():
    return html.Div(
        style={
            "display": "flex",
            "alignItems": "baseline",
            "gap": "14px",
            "padding": "24px 28px",
            "borderBottom": "2px solid #2c3e50",
            "backgroundColor": "#ffffff",
            "marginBottom": "20px",
            "flex": "0 0 auto",
        },
        children=[
            html.Span(
                "modview",
                style={
                    "fontSize": "22px", "fontWeight": "700",
                    "letterSpacing": "0.05em", "textTransform": "uppercase",
                    "color": "#2c3e50",
                    "fontFamily": "'DM Mono', 'Courier New', monospace",
                },
            ),
            html.Span("//", style={"color": "#bdc3c7", "fontSize": "22px"}),
            html.Span(
                "configure analysis",
                style={
                    "fontSize": "15px", "color": "#7f8c8d",
                    "fontFamily": "'DM Mono', 'Courier New', monospace",
                },
            ),
        ],
    )

BROWSE_BUTTON_STYLE = {
    "height": "34px",
    "padding": "0 14px",
    "backgroundColor": "rgba(255,255,255,0.1)",
    "border": "1px solid #003049",
    "borderRadius": "8px",
    "color": "#ffffff",
    "fontFamily": "'DM Mono', 'Courier New', monospace",
    "fontSize": "12px",
    "cursor": "pointer",
    "marginLeft": "8px",
    "whiteSpace": "nowrap",
}

# Browse buttons that sit on the genomic tab's white panels — same shape as
# BROWSE_BUTTON_STYLE (used by the dark file-browser modal) but with the
# navy-on-white treatment instead of white-on-dark.
GENOMIC_BROWSE_BUTTON_STYLE = {
    **BROWSE_BUTTON_STYLE,
    "backgroundColor": "#ffffff",
    "border": f"1px solid {GENOMIC_BORDER}",
    "color": GENOMIC_BORDER,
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