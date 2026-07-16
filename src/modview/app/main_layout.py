from dash import html, dcc, Input, Output
from modview.app.landing_interface import create_config_layout
from modview.app.layout import create_layout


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


def register_router_callbacks(app, state):
    @app.callback(
        Output("screen-container", "children"),
        Input("screen-store", "data"),
    )
    def render_screen(screen):
        if screen == "plot" and state.modview is not None:
            return create_layout(state.fig, state.modview)
        return create_config_layout()