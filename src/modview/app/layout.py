from dash import html, dcc


def create_layout(fig, modview):
    return html.Div(
        style={
            "width": "100%",
            "maxWidth": "100vw",
            "minHeight": "100vh",
            "margin": "0",
            "padding": "0",
            "backgroundColor": "#f7f8fa",
            "fontFamily": "'DM Mono', 'Courier New', monospace",
            "boxSizing": "border-box",
            "overflowX": "hidden"
        },
        children=[
            _header(modview),
            _controls(modview),
            html.Div(
                id="error-message",
                style={
                    "display": "flex",
                    "justifyContent": "center",
                    "color": "#e74c3c",
                    "fontFamily": "'DM Mono', 'Courier New', monospace",
                    "fontWeight": "600",
                    "fontSize": "13px",
                    "letterSpacing": "0.03em",
                    "minHeight": "16px",
                    "marginBottom": "2px"
                }
            ),
            html.Div(
                dcc.Graph(
                    id="modview-graph",
                    figure=fig,
                    clear_on_unhover=True,
                    config={"displaylogo": False, "responsive": False}
                ),
                style={"padding": "0", "overflow": "auto"}
            ),
            dcc.Store(
                id="range-store",
                data={"start": modview.start + 1, "end": modview.end}
            )
        ]
    )


def _header(modview):
    return html.Div(
        style={
            "display": "flex",
            "alignItems": "center",
            "justifyContent": "space-between",
            "padding": "18px 28px 14px 28px",
            "borderBottom": "2px solid #2c3e50",
            "backgroundColor": "#ffffff",
            "marginBottom": "20px"
        },
        children=[
            html.Div(
                style={"display": "flex", "alignItems": "baseline", "gap": "14px"},
                children=[
                    html.Span(
                        "modview",
                        style={
                            "fontSize": "22px",
                            "fontWeight": "700",
                            "letterSpacing": "0.05em",
                            "textTransform": "uppercase",
                            "color": "#2c3e50",
                            "fontFamily": "'DM Mono', 'Courier New', monospace"
                        }
                    ),
                    html.Span(
                        "//",
                        style={"color": "#bdc3c7", "fontSize": "22px"}
                    ),
                    html.Span(
                        modview.name,
                        style={
                            "fontSize": "22px",
                            "fontWeight": "700",
                            "color": "#2c3e50",
                            "letterSpacing": "-0.01em",
                            "fontFamily": "'DM Mono', 'Courier New', monospace"
                        }
                    ),
                ]
            ),
            html.Div(
                style={"display": "flex", "alignItems": "center", "gap": "10px"},
                children=[
                    html.Span(
                        f"{modview.chromosome + ":" if modview.start != 0 else ""}{modview.start + 1:,}–{modview.end:,}",
                        #f"{modview.chromosome}:{modview.start:,}–{modview.end:,}",
                        style={
                            "fontSize": "12px",
                            "color": "#7f8c8d",
                            "letterSpacing": "0.04em",
                            "fontFamily": "'DM Mono', 'Courier New', monospace"
                        }
                    ),
                    html.Span(
                        f"strand {modview.strand}" if modview.strand else "no strand",
                        style={
                            "fontSize": "11px",
                            "fontWeight": "600",
                            "color": "#ffffff",
                            "backgroundColor": "#2c3e50",
                            "padding": "3px 10px",
                            "borderRadius": "20px",
                            "letterSpacing": "0.06em",
                            "fontFamily": "'DM Mono', 'Courier New', monospace"
                        }
                    )
                ]
            )
        ]
    )


def _controls(modview):
    input_style = {
        "width": "180px",
        "height": "34px",
        "padding": "0 10px",
        "fontSize": "13px",
        "fontFamily": "'DM Mono', 'Courier New', monospace",
        "border": "1.5px solid #dde1e7",
        "borderRadius": "8px",
        "backgroundColor": "#ffffff",
        "color": "#2c3e50",
        "outline": "none",
        "MozAppearance": "textfield"
    }
    label_style = {
        "color": "#7f8c8d",
        "fontFamily": "'DM Mono', 'Courier New', monospace",
        "fontWeight": "600",
        "fontSize": "11px",
        "letterSpacing": "0.1em",
        "textTransform": "uppercase"
    }

    return html.Div(
        style={
            "display": "flex",
            "justifyContent": "center",
            "marginBottom": "4px"
        },
        children=[
            html.Div(
                style={
                    "display": "flex",
                    "alignItems": "center",
                    "gap": "10px",
                    "backgroundColor": "#ffffff",
                    "border": "1.5px solid #dde1e7",
                    "borderRadius": "40px",
                    "padding": "8px 18px",
                    "boxShadow": "0 2px 8px rgba(44,62,80,0.07)"
                },
                children=[
                    html.Span("Start", style=label_style),
                    dcc.Input(
                        id="start-input",
                        type="number",
                        value=modview.start + 1,
                        style=input_style
                    ),
                    html.Div(
                        style={
                            "width": "1px",
                            "height": "24px",
                            "backgroundColor": "#dde1e7",
                            "margin": "0 4px"
                        }
                    ),
                    html.Span("End", style=label_style),
                    dcc.Input(
                        id="end-input",
                        type="number",
                        value=modview.end,
                        style=input_style
                    ),
                    html.Button(
                        "Apply",
                        id="apply-button",
                        n_clicks=0,
                        style={
                            "height": "34px",
                            "padding": "0 22px",
                            "backgroundColor": "#2c3e50",
                            "color": "#ffffff",
                            "border": "none",
                            "borderRadius": "20px",
                            "fontFamily": "'DM Mono', 'Courier New', monospace",
                            "fontWeight": "700",
                            "fontSize": "12px",
                            "letterSpacing": "0.08em",
                            "textTransform": "uppercase",
                            "cursor": "pointer",
                            "marginLeft": "4px"
                        }
                    ),
                    html.Button(
                        "Reset",
                        id="reset-button",
                        n_clicks=0,
                        style={
                            "height": "34px",
                            "padding": "0 22px",
                            "backgroundColor": "#e74c3c",
                            "color": "#ffffff",
                            "border": "none",
                            "borderRadius": "20px",
                            "fontFamily": "'DM Mono', 'Courier New', monospace",
                            "fontWeight": "700",
                            "fontSize": "12px",
                            "letterSpacing": "0.08em",
                            "textTransform": "uppercase",
                            "cursor": "pointer",
                            "marginLeft": "4px"
                        }
                    )
                ]
            )
        ]
    )