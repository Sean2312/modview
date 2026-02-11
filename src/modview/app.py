from modview.pipeline import ModPipeline
from dash import Dash, html, dcc, callback, Output, Input, State, no_update
import plotly.graph_objects as go
from modview.plotting.modview_layout_double_stranded import modview_layout_double_stranded
from modview.plotting.modview_layout_single_stranded import modview_layout_single_stranded
from modview.plotting.add_traces_double_stranded import add_traces_double_stranded
from modview.plotting.add_traces_single_stranded import add_traces_single_stranded
from modview.plotting.add_sequence import add_sequence
from modview.config import NUCLEOTIDE_COLORS, WINDOW_SIZE

hek_a = "/Users/lennartbraun/Master/modview/tests/data/HEK_A_genome.bed"
hek_b = "/Users/lennartbraun/Master/modview/tests/data/HEK_B_genome.bed"
uhrr_1 = "/Users/lennartbraun/Master/modview/tests/data/UHRR_1_genome.bed"
uhrr_2 = "/Users/lennartbraun/Master/modview/tests/data/UHRR_2_genome.bed"
uhrr_3 = "/Users/lennartbraun/Master/modview/tests/data/UHRR_3_genome.bed"

pipeline = ModPipeline()
pipeline.load_bed_files({
    "HEK" : [hek_a, hek_b],
    "UHRR" : [uhrr_1, uhrr_2, uhrr_3]
})
pipeline.filter_bed_files(min_coverage=20, min_modification_frequency=10.0)
pipeline.load_reference("/Users/lennartbraun/Master/modview/tests/data/gencode.v49.annotation.gtf")
pipeline.load_fasta("/Users/lennartbraun/Master/modview/tests/data/GRCh38.primary_assembly.genome.fa")
pipeline.add_target(gene_name="BRCA1")
#pipeline.add_target(transcript_id="ENST00000357654.9")
#pipeline.add_target(genomic_position=("2", 67281276, 68510772))

modview = pipeline.map_modifications_to_target()

is_genomic_region_target = True if pipeline.filter_mode not in ["gene", "transcript"] else False

if is_genomic_region_target:
    fig = modview_layout_double_stranded(modview)
    fig_final = add_traces_double_stranded(fig, modview)
else:
    fig = modview_layout_single_stranded(modview)
    fig = add_traces_single_stranded(fig, modview)
    fig_final = add_sequence(fig, modview)


app = Dash(__name__)

start_global = modview.gene_start
end_global = modview.gene_end

app.layout = html.Div(
    style={"width": "95vw", "height": "100vh", "margin": "auto"},
    children=[
        html.H1(
            "Modification Landscape View",
            style={
                "marginBottom": "10px",  
                "color": "#2c3e50",     
                "fontFamily": "Arial, sans-serif"
            }
        ),
        html.P(
            f"{modview.chromosome}:{modview.gene_start}-{modview.gene_end}",
            style={
                "color": "#2c3e50", 
                "fontFamily": "Arial, sans-serif"
            }
        ),
        html.Div(
            style={"display": "flex", "justifyContent": "center", "gap": "10px", "marginBottom": "20px"},
            children=[
                html.Div(
                    style={"display": "flex", "alignItems": "center", "gap": "6px"},
                    children=[
                        html.Label("Start:", htmlFor="start-input", style={"color": "#2c3e50", "fontFamily": "Arial, sans-serif", "font-weight": "bold"}),
                        dcc.Input(
                            id="start-input",
                            type="number",
                            value=modview.gene_start,
                            style={"width": "120px"}
                        )
                    ]
                ),
                html.Div(
                    style={"display": "flex", "alignItems": "center", "gap": "6px"},
                    children=[
                        html.Label("End:", htmlFor="end-input", style={"color": "#2c3e50", "fontFamily": "Arial, sans-serif", "font-weight": "bold"}),
                        dcc.Input(
                            id="end-input",
                            type="number",
                            value=modview.gene_end,
                            style={"width": "120px"}
                        )
                    ]
                ),
                html.Div(
                    style={"display": "flex", "alignItems": "center", "gap": "6px"},
                    children=[
                        html.Button(
                            "Apply",
                            id="apply-button",
                            n_clicks=0,
                            style={"color": "white", "fontFamily": "Arial, sans-serif", "font-weight": "bold", "background-color": "#2c3e50", "border-radius": "30px"}
                        )
                    ]
                )
            ]
        ),
        html.Div(
            id="error-message", 
            style={"display": "flex", "justifyContent": "center", "color": "red", "fontFamily": "Arial, sans-serif", "font-weight": "bold", "font-size": "x-large"},
        ),
        dcc.Graph(
            id="modview-graph",
            figure=fig_final,
            clear_on_unhover=True
        ),
        dcc.Store(
            id="range-store",
            data={
                "start": start_global,
                "end": end_global
            }
        )
    ]
)

# Button -> update store
@callback(
    Output("range-store", "data", allow_duplicate=True),
    Output("start-input", "value", allow_duplicate=True),
    Output("end-input", "value", allow_duplicate=True),
    Output("error-message", "children"),
    Input("apply-button", "n_clicks"),
    State("start-input", "value"),
    State("end-input", "value"),
    State("range-store", "data"),
    prevent_initial_call=True
)

def apply_inputs(_, start, end, stored_range):
    current_start = stored_range["start"]
    current_end = stored_range["end"]

    if start is None and end is None:
        return no_update
    if start is None:
        start = current_start
    if end is None:
        end = current_end

    if not (modview.gene_start <= start <= modview.gene_end):
        return (
            no_update,
            current_start,
            current_end, 
            "Start is outside target range"
        )
    if not (modview.gene_start <= end <= modview.gene_end):
        return (
            no_update,
            current_start,
            current_end,
            "End is outside target range"
        )
    if start >= end: 
        return (
            no_update,
            current_start,
            current_end,
            "Start must be smaller than end"
        )
    
    return (
        {"start": int(start),"end": int(end)},
        start,
        end,
        ""
    )

# Graph zoom/pan -> update store 
@callback(
    Output("range-store", "data", allow_duplicate=True),
    Output("error-message", "children", allow_duplicate=True),
    Input("modview-graph", "relayoutData"),
    prevent_initial_call=True
)

def graph_relayout(relayout):
    if not relayout: 
        return no_update
    
    if "xaxis.range[0]" in relayout:
        start = int(relayout["xaxis.range[0]"])
        end = int(relayout["xaxis.range[1]"])
    elif "xaxis.range" in relayout:
        start = int(relayout["xaxis.range"][0])
        end = int(relayout["xaxis.range"][1])
    elif "xaxis.autorange" in relayout:
        return {"start": start_global, "end": end_global}
    else:
        return no_update
    
    return {"start": start, "end": end}, ""

# Store -> update graph (axis + sequence)
@callback(
    Output("modview-graph", "figure"),
    Input("range-store", "data"),
    State("modview-graph", "figure")
)

def update_figure(range_data, fig_dict):
    if not range_data:
        return no_update
    
    start = range_data["start"]
    end = range_data["end"]
    window = abs(end - start)

    fig = go.Figure(fig_dict)

    # update x-axis range 
    fig.update_xaxes(range=[start, end])

    # remove old sequence trace
    fig.data = tuple(trace for trace in fig.data if trace.name != "__sequence__")

    n_files = len(modview.bed_files)
    seq_row = n_files + 1 

    if window <= WINDOW_SIZE:
        window_seq = modview.sequence[start - start_global: end - end_global]
        x_positions = list(range(start, end))

        fig.add_trace(
            go.Scatter(
                x=x_positions,
                y=[0] * len(x_positions),
                mode="text",
                text=list(window_seq),
                textfont=dict(
                    family="monospace",
                    size=16,
                    color=[NUCLEOTIDE_COLORS.get(b, "black") for b in window_seq]
                ),
                showlegend=False,
                name="__sequence__",
                xaxis=f"x{seq_row}" if seq_row > 1 else "x",
                yaxis=f"y{seq_row}" if seq_row > 1 else "y",
                hoverinfo="text",
                hovertext=[
                    f"Position: {i}<br>Base: {b}"
                    for i, b in zip(x_positions, window_seq)
                ]
            )
        )
    
    else: 
        fig.add_trace(
            go.Scatter(
                x=[(start + end) / 2],
                y=[0],
                mode="text",
                text=["Sequence hidden (window too large)"],
                textfont=dict(size=14, color="gray"),
                showlegend=False,
                name="__sequence__",
                xaxis=f"x{seq_row}" if seq_row > 1 else "x",
                yaxis=f"y{seq_row}" if seq_row > 1 else "y",
                hoverinfo="skip"
            )
        )
    
    return fig

# Store -> update input fields 
@callback(
    Output("start-input", "value", allow_duplicate=True),
    Output("end-input", "value", allow_duplicate=True),
    Input("range-store", "data"),
    prevent_initial_call=True
)

def update_input_field(range_data):
    if not range_data:
        return no_update, no_update
    return range_data["start"], range_data["end"]


if __name__ == "__main__":
    app.run(debug=True)