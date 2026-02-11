import plotly.graph_objects as go
from plotly.subplots import make_subplots
from modview.data_structures import ModView
from modview.config import MODIFICATION_COLORS

def modview_layout_double_stranded(modview: ModView) -> go.Figure:
    n_files = len(modview.bed_files)
    total_rows = n_files + 3
    target_row_forward = total_rows - 1
    target_row_reverse = total_rows

    row_heights = [0.70 for _ in modview.bed_files]
    row_heights.extend([0.08, 0.08, 0.08])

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
        row=target_row_forward,
        col=1
    )

    for exon_start_forward, exon_end_forward in modview.exons_forward:
        fig.add_shape(
            type="rect",
            x0=exon_start_forward,
            x1=exon_end_forward,
            y0=-2,
            y1=2,
            fillcolor="#007FFF",
            line=dict(width=0),
            row=target_row_forward,
            col=1
        )
    
    fig.add_shape(
        type="rect",
        x0=modview.gene_start,
        x1=modview.gene_end,
        y0=-1,
        y1=1,
        fillcolor="#2C3E50",
        line=dict(width=0),
        row=target_row_reverse,
        col=1
    )

    for exon_start_reverse, exon_end_reverse in modview.exons_reverse:
        fig.add_shape(
            type="rect",
            x0=exon_start_reverse,
            x1=exon_end_reverse,
            y0=-2,
            y1=2,
            fillcolor="#007FFF",
            line=dict(width=0),
            row=target_row_reverse,
            col=1
        )
    
    fig.update_xaxes(
        range=[modview.gene_start, modview.gene_end],
        showgrid=False,
        row=target_row_forward,
        col=1
    )
    
    fig.update_xaxes(
        range=[modview.gene_start, modview.gene_end],
        title_text=f"<b>{modview.chromosome}:{modview.gene_start}-{modview.gene_end}<b>",
        title_font=dict(size=16),
        showgrid=False,
        row=target_row_reverse,
        col=1
    )

    fig.update_yaxes(
        range=[-2, 2],
        fixedrange=True,
        visible=True,
        showticklabels=False,
        showgrid=False,
        title_text="<b>+<b>", 
        title_font=dict(size=18, color="red"),
        row=target_row_forward,
        col=1
    )

    fig.update_yaxes(
        range=[-2, 2],
        fixedrange=True,
        visible=True,
        showticklabels=False,
        showgrid=False,
        title_text="<b>|<b>",
        title_font=dict(size=16, color="red"), 
        row=target_row_reverse,
        col=1
    )

    fig.update_layout(
        plot_bgcolor="rgba(0, 0, 0, 0)",
        paper_bgcolor="rgba(0, 0, 0, 0)",
        modebar_remove=["select", "autoScale"]
    )

    return fig


    
        
