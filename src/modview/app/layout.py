from dash import html, dcc
from modview.REFACTORING.app.app import app
from modview.REFACTORING.app.state import fig, modview, mapped
from modview.REFACTORING.plotting.target_plot import TargetPlot
from modview.REFACTORING.plotting.region_plot import RegionPlot

def create_layout():
    return html.Div(
        style={"width": "95vw", "height": "100vh", "margin": "auto"},
        children=[
            html.H1(
                "Modification Landscape View",
                style={"marginBottom": "10px", "color": "#2c3e50",
                       "fontFamily": "Arial, sans-serif"}
            ),
            html.P(
                f"{modview.chromosome}:{modview.start}-{modview.end}",
                style={"color": "#2c3e50", "fontFamily": "Arial, sans-serif"}
            ),
            _range_controls(),
            html.Div(id="error-message", style={
                "display": "flex", "justifyContent": "center",
                "color": "red", "fontFamily": "Arial, sans-serif",
                "fontWeight": "bold", "fontSize": "x-large"
            }),
            dcc.Graph(
                id="modview-graph",
                figure=fig,
                clear_on_unhover=True
            ),
            dcc.Store(
                id="range-store",
                data={"start": modview.start, "end": modview.end}
            )
        ]
    )

def _range_controls():
    return html.Div(
        style={"display": "flex", "justifyContent": "center",
               "gap": "10px", "marginBottom": "20px"},
        children=[
            _labeled_input("Start:", "start-input", modview.start),
            _labeled_input("End:", "end-input", modview.end),
            html.Div(
                html.Button(
                    "Apply", id="apply-button", n_clicks=0,
                    style={
                        "color": "white", "fontFamily": "Arial, sans-serif",
                        "font-weight": "bold", "background-color": "#2c3e50",
                        "border-radius": "30px"}
                ),
                style={"display": "flex", "alignItems": "center", "gap": "6px"}
            )
        ]    
    )

def _labeled_input(label: str, input_id: str, value: int):
    return html.Div(
        style={"display": "flex", "alignItems": "center","gap": "6px"},
        children=[
            html.Label(label, htmlFor=input_id,
                       style={"color": "#2c3e50", "fontFamily": "Arial, sans-serif", 
                              "font-weight": "bold"}),
            dcc.Input(id=input_id, type="number", value=value,
                      style={"width": "120px"})
        ]
    )