import plotly.graph_objects as go
from modview.data_structures import ModView
from modview.config import MODIFICATION_TYPES

def add_traces_spreadsheet(fig: go.Figure, modview: ModView) -> go.Figure:
    for i, bedfile in enumerate(modview.bed_files):
        df = bedfile.dataframe
        pos = df["Start"].to_list()
        modification = df["mod_type"].to_list()
        bar_colors = [MODIFICATION_TYPES.get(m) for m in modification]
        modification_freq = df["mod_freq_diff"].to_list()
        strand = df["Strand"].to_list()
        print(strand)

        row = i + 1

        fig.add_trace(go.Bar(
            x=pos,
            y=modification_freq,
            marker=dict(
                color=bar_colors,
                line=dict(width=0)
            ),
            name=f"{bedfile.name} modification frequency",
            width=1,
            showlegend=False,
            hovertemplate=
                '<b>Position:</b> %{x:d}<br>'
                '<b>Type:</b> %{customdata[0]}<br>'
                '<b>Modification Frequency Difference:</b> %{customdata[1]:.2f}<br>'
                '<b>Strand:<b> %{customdata[2]}'
                '<extra></extra>',
            customdata=list(zip(
                modification,  
                modification_freq,
                strand                                               
            ))
        ), row=row, col=1)

        fig.update_yaxes(
            title_text=f"<b>{bedfile.name}<b>",
            title_font=dict(size=15),
            showgrid=True,
            gridwidth=1,
            gridcolor='rgba(128,128,128,0.15)',
            zeroline=True,
            zerolinewidth=1,
            zerolinecolor='rgba(128,128,128,0.3)',
            fixedrange=True,
            row=row, col=1
        )
        
        fig.update_xaxes(
            showgrid=True,
            gridwidth=1,
            gridcolor='rgba(128,128,128,0.1)',
            showspikes=False,
            row=row, col=1
        )
        
        fig.update_layout(
            barcornerradius="15",
            hovermode="x unified",
            hoverdistance=5,
            hoverlabel=dict(
                bgcolor="white",
                font_size=16
            ),
            xaxis=dict(
            hoverformat=None  
            )
        )

    return fig