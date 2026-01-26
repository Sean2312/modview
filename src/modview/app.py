from dash import Dash, html, dcc, callback, Output, Input, State
from modview.pipeline import ModPipeline
from modview.plotting.base_figure import base_figure
from modview.plotting.add_traces import add_traces
from modview.plotting.add_sequence import add_sequence
from modview.config import WINDOW_SIZE, NUCLEOTIDE_COLORS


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

pipeline.filter_bed_files()
pipeline.load_reference("/Users/lennartbraun/Master/modview/tests/data/gencode.v49.annotation.gtf")
pipeline.load_fasta("/Users/lennartbraun/Master/modview/tests/data/GRCh38.primary_assembly.genome.fa")
#modview = pipeline.filter_reference_chrom_pos("14", 21498138, 21511340)
modview = pipeline.filter_reference_by_gene(gene_name="METTL3")
#modview = pipeline.filter_reference_by_transcript(transcript_id="ENST00000298717.9")

modview = pipeline.annotate()

fig = base_figure(modview)
fig = add_traces(fig, modview)
fig = add_sequence(fig, modview)


app = Dash(__name__)

app.layout = html.Div(
    style={"width": "95%", "margin": "auto"},
    children=[
        html.H1("Modification Landscape"),
        dcc.Graph(
            id="modview-graph",
            figure=fig,
            clear_on_unhover=True
        ),
        dcc.Store(
            id="range-store",
            data={
                "start": 0,
                "end": modview.gene_end - modview.gene_start
            }
        )
    ]
)

@callback(
    Output("modview-graph", "figure"),
    Output("range-store", "data"),
    Input("modview-graph", "relayoutData"),
    State("modview-graph", "figure"),
    State("range-store", "data")
)
def update_sequence(relayout, fig_dict, stored_range):
    print(f"\n=== CALLBACK TRIGGERED ===")
    print(f"Relayout data: {relayout}")
    
    # Current x-range
    start = stored_range["start"]
    end = stored_range["end"]

    if relayout:
        if "xaxis.range[0]" in relayout:
            start = int(relayout["xaxis.range[0]"])
            end = int(relayout["xaxis.range[1]"])
        elif "xaxis.range" in relayout:
            start = int(relayout["xaxis.range"][0])
            end = int(relayout["xaxis.range"][1])

    window = abs(end - start)
    
    print(f"Start: {start}, End: {end}, Window: {window}")
    print(f"WINDOW_SIZE: {WINDOW_SIZE}")
    print(f"Should show sequence: {window <= WINDOW_SIZE}")

    # Work with the figure dict directly
    # Find and remove the old sequence trace by name
    new_data = []
    for trace in fig_dict['data']:
        if trace.get('name') != "__sequence__":
            new_data.append(trace)
    
    print(f"Number of traces before adding sequence: {len(new_data)}")
    
    # Sequence row index
    n_files = len(modview.bedfiles)
    seq_row = n_files + 1
    
    print(f"Sequence row: {seq_row}")
    
    # Create new sequence trace
    if window <= WINDOW_SIZE:
        # FIXED: modview.sequence is already the gene sequence, not the full chromosome
        # So we just slice it directly with the relative coordinates
        window_seq = modview.sequence[start:end]
        
        print(f"Sequence length: {len(window_seq)}")
        print(f"First 10 chars: {window_seq[:10]}")
        
        # Calculate positions relative to the current view
        x_positions = list(range(start, end))
        
        print(f"X positions range: {x_positions[0]} to {x_positions[-1] if x_positions else 'empty'}")
        
        new_trace = {
            'type': 'scatter',
            'x': x_positions,
            'y': [0] * len(x_positions),
            'mode': 'text',
            'text': list(window_seq),
            'textfont': {
                'family': 'monospace',
                'size': 16,
                'color': [NUCLEOTIDE_COLORS.get(b, 'black') for b in window_seq]
            },
            'showlegend': False,
            'name': '__sequence__',
            'xaxis': f'x{seq_row}' if seq_row > 1 else 'x',
            'yaxis': f'y{seq_row}' if seq_row > 1 else 'y',
            'hoverinfo': 'text',
            'hovertext': [f'Relative pos: {i}<br>Base: {b}' 
                         for i, b in zip(x_positions, window_seq)]
        }
        print(f"Created sequence trace with {len(x_positions)} points")
    else:
        new_trace = {
            'type': 'scatter',
            'x': [(start + end) / 2],
            'y': [0],
            'mode': 'text',
            'text': ['Sequence hidden (window too large)'],
            'textfont': {'size': 14, 'color': 'gray'},
            'showlegend': False,
            'name': '__sequence__',
            'xaxis': f'x{seq_row}' if seq_row > 1 else 'x',
            'yaxis': f'y{seq_row}' if seq_row > 1 else 'y',
            'hoverinfo': 'skip'
        }
        print(f"Created placeholder trace")
    
    new_data.append(new_trace)
    fig_dict['data'] = new_data
    
    print(f"Total traces after adding sequence: {len(new_data)}")
    print(f"=== CALLBACK COMPLETE ===\n")

    return fig_dict, {"start": start, "end": end}

if __name__ == "__main__":
    app.run(debug=True)