from dash import html, dcc

def create_layout(fig, modview):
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
            _range_controls(modview),
            html.Div(id="error-message", style={
                "display": "flex", "justifyContent": "center",
                "color": "red", "fontFamily": "Arial, sans-serif",
                "fontWeight": "bold", "fontSize": "x-large"
            }),
            dcc.Graph(
                id="modview-graph",
                figure=fig,
                clear_on_unhover=True,
                style={"height": "100vh"}
            ),
            dcc.Store(
                id="range-store",
                data={"start": modview.start, "end": modview.end}
            )
        ]
    )

def _range_controls(modview):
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
                        "fontWeight": "bold", "backgroundColor": "#2c3e50",
                        "borderRadius": "30px", "height": "36px",
                        "padding": "0 20px", "border": "none",
                        "fontSize": "14px", "cursor": "pointer"
                    }
                ),
                style={"display": "flex", "alignItems": "center", "gap": "6px"}
            )
        ]    
    )

def _labeled_input(label: str, input_id: str, value: int):
    return html.Div(
        style={"display": "flex", "alignItems": "center", "gap": "6px"},
        children=[
            html.Label(label, htmlFor=input_id,
                       style={"color": "#2c3e50", "fontFamily": "Arial, sans-serif",
                              "fontWeight": "bold"}),
            dcc.Input(id=input_id, type="number", value=value,
                      style={"width": "200px", "height": "36px", 
                             "padding": "0 8px", "fontSize": "14px",
                             "MozAppearance": "textfield"})
        ]
    )