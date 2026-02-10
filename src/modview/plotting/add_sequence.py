import plotly.graph_objects as go
from modview.data_structures_new import ModView
from modview.config_new import WINDOW_SIZE, NUCLEOTIDE_COLORS

def add_sequence(fig: go.Figure, modview: ModView) -> go.Figure:
    start = modview.gene_start
    end = modview.gene_end
    range = abs(start - end)
    sequence = modview.sequence
    n_files = len(modview.bed_files)
    sequence_row = n_files + 1
    
    if range <= WINDOW_SIZE:
        window_seq = sequence[start:end]
        x = list(range(start, end))
        text = list(window_seq)
        nucleotide_color = [NUCLEOTIDE_COLORS[i] for i in window_seq]

        fig.add_trace(
            go.Scatter(
                x=x,
                y=[0] * len(x),
                mode="text",
                text=text,
                textfont=dict(
                    familiy="monospace",
                    size=11,
                    color=nucleotide_color
                ),
                showlegend=False,
                name="__sequence__"
            ),
            row=sequence_row, col=1
        )
    
    else: 
        fig.add_trace(
            go.Scatter(
                x=[range / 2],
                y=[0],
                mode="text",
                text=["Sequence hidden (window too large)"],
                textfont=dict(size=12, color="gray"),
                showlegend=False,
                name="__sequence__"
            ),
            row=sequence_row, col=1
        )

    return fig