import plotly.graph_objects as go
from plotly.subplots import make_subplots
from modview.data_structures import ModView

def initialize_modview(modview: ModView) -> go.Figure:
    """
    Initialize a ModView figure that is represented by a gene body.
    """
    n_files = len(modview.bedfiles)
    total_rows = n_files + 1

    row_heights = [0.70 for _ in modview.bedfiles]  
    row_heights.append(0.08)  
    
    fig = make_subplots(
        rows=total_rows,
        cols=1,
        shared_xaxes=True,
        row_heights=row_heights,
        vertical_spacing=0.03
    )

    gene_length = modview.gene_end - modview.gene_start
    gene_row = total_rows

    fig.add_shape(
        type="line",
        x0=0, x1=gene_length,
        y0=0.5, y1=0.5,
        line=dict(color="#2C3E50", width=6),
        row=total_rows, col=1
    )

    for exon_start, exon_end in modview.exons: 
        fig.add_shape(
            type="rect",
            x0=exon_start - modview.gene_start,
            x1=exon_end - modview.gene_start,
            y0=0.3,
            y1=0.7,
            fillcolor="#3498DB",
            line=dict(color="#2980B9", width=1),
            row=total_rows, col=1
        )
    
    fig.update_xaxes(
        range=[0, gene_length],
        title_text=f"<b>{modview.gene_name}<b>",
        title_font=dict(size=13),
        showgrid=True,
        gridwidth=1,
        gridcolor='rgba(128,128,128,0.1)',
        row=total_rows, col=1
    )

    fig.update_yaxes(
        range=[0, 1],
        fixedrange=True,
        showticklabels=False,
        showgrid=False,
        row=total_rows, col=1
    )

    modification_colors = {
        "a": ["m6A", "#003f5c"],
        "69426": ["Am", "#58508d"],
        "17596": ["Ino", "#8a508f"],
        "17802": ["pseU", "#bc5090"],
        "19227": ["Um", "#de5a79"],
        "19229": ["Gm", "#ff6361"],
        "19228": ["Cm", "#ff8531"],
        "m": ["m5C", "#ffa600"]
    }

    for mod_name, mod_color in modification_colors.values():
        fig.add_trace(go.Scatter(
            x=[None],
            y=[None],
            mode='markers',
            marker=dict(size=10, color=mod_color),
            name=mod_name,
            showlegend=True
        ))

    fig.update_layout(
        title=dict(
            text=f"<b>Genome Modification View</b><br>" + 
                 f"<sub>{modview.chromosome}:{(modview.gene_start):,}-{modview.gene_end:,}</sub>",
            font=dict(size=18, color="#2C3E50"),
        ),
        height=350 + 180 * n_files,
        hovermode='x unified',
        template='plotly_white',
        showlegend=True,
        plot_bgcolor='rgba(250,250,250,0.5)',
        paper_bgcolor='white',
        font=dict(family="Arial, sans-serif", size=11, color="#34495E"),
        margin=dict(l=80, r=150, t=100, b=60),
        legend=dict(
            x=1.02,
            y=1,
            xanchor='left',
            yanchor='top',
            bgcolor='rgba(255, 255, 255, 0.95)',
            bordercolor="white",
            #bordercolor='#34495E',
            borderwidth=1.5,
            itemclick=False,
            itemdoubleclick=False,
            font=dict(
                family="Arial, sans-serif",
                size=15,
                color="#2C3E50"
            ),
            title=dict(
                text="<b>Modifications</b>",
                font=dict(size=15, color="#2C3E50"),
                side='top'
            ),
            itemsizing='constant',
            itemwidth=50,
            orientation='v',
            valign='middle',
            # Add some visual breathing room
            tracegroupgap=8
        )
    )

    for annotation in fig['layout']['annotations']:
        annotation['font'] = dict(size=12, color="#2C3E50")

    return fig
