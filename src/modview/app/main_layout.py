from dash import html, dcc, Input, Output
from modview.app.landing_interface import create_config_layout


def create_main_layout():
    return html.Div(
        style={
            "width": "100%",
            "minHeight": "100vh",
        },
        children=[
            dcc.Store(id="screen-store", data="config"),
            html.Div(id="screen-container"),
        ],
    )


def register_router_callbacks(app):
    @app.callback(
        Output("screen-container", "children"),
        Input("screen-store", "data"),
    )
    def render_screen(screen):
        if screen == "plot":
            return _plot_placeholder()
        return create_config_layout()

    @app.callback(
        Output("screen-store", "data"),
        Input("run-button", "n_clicks"),
        prevent_initial_call=True,
    )
    def go_to_plot(n_clicks):
        return "plot"


def _plot_placeholder():
    return html.Div(
        style={
            "display": "flex",
            "flexDirection": "column",
            "alignItems": "center",
            "justifyContent": "center",
            "height": "100vh",
            "gap": "12px",
            "fontFamily": "'DM Mono', 'Courier New', monospace",
        },
        children=[
            html.Span(
                "Pipeline wiring not connected yet",
                style={"fontSize": "16px", "fontWeight": "700", "color": "#2c3e50"},
            ),
            html.Span(
                "This is where the real plot (create_layout + your pipeline output) will render.",
                style={"fontSize": "13px", "color": "#7f8c8d"},
            ),
        ],
    )