import plotly.graph_objects as go
from plotly.subplots import make_subplots
from modview.data_structures import ModView
from modview.config import MODIFICATION_COLORS

def modview_layout_single_stranded(modview: ModView):
    n_files = len(modview.bed_files)
    total_rows = n_files + 2
    target_row = total_rows
    sequence_row = total_rows - 1

    #row_heigths = [0.70 for _ in modview.bed_files]
    #row_heigths.extend([0.08, 0.08])

    gene_row_height = 0.02
    sequence_row_height = 0.02
    remaining_height = 1.0 - (gene_row_height + sequence_row_height)

    track_height = remaining_height / len(modview.bed_files)

    row_heights = [track_height] * len(modview.bed_files)
    row_heights.extend([sequence_row_height, gene_row_height])

    fig = make_subplots(
        rows=total_rows,
        cols=1,
        shared_xaxes=True,
        row_heights=row_heights,
        vertical_spacing=0.03
    )

    fig.add_shape(
        type="rect",
        x0=modview.gene_start,
        x1=modview.gene_end,
        y0=-1,
        y1=1,
        fillcolor="#2C3E50",
        line=dict(width=0),
        row=total_rows,
        col=1
    )

    for exon_start, exon_end in modview.exons:
        fig.add_shape(
            type="rect",
            x0=exon_start,
            x1=exon_end,
            y0=-2,
            y1=2,
            fillcolor="#007FFF",
            line=dict(width=0),
            row=total_rows,
            col=1
)
    
    fig.update_xaxes(
        range=[modview.gene_start, modview.gene_end],
        title_text=f"<b>{modview.gene_name} ({modview.strand})<b>",
        title_font=dict(size=16),
        showgrid=False,
        row=target_row,
        col=1
    )

    fig.update_yaxes(
        range=[-2, 2],
        fixedrange=True,
        visible=False,
        showgrid=False,
        row=target_row,
        col=1
    )

    fig.update_yaxes(
        range=[-1, 1],
        fixedrange=True,
        visible=False,
        row=sequence_row,
        col=1
    )

    fig.update_layout(
        plot_bgcolor="rgba(0, 0, 0, 0)",
        paper_bgcolor="rgba(0, 0, 0, 0)",
        modebar_remove=["select", "autoScale", "lasso2d"]
    )

    return fig

