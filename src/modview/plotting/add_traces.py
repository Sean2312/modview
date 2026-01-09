import plotly.graph_objects as go
from plotly.subplots import make_subplots
from modview.data_structures import ModView

 
def add_traces(fig: go.Figure, modview: ModView) -> go.Figure:
    """
    Add coverage and modification frequency traces.
    """

    modification_colors = {
        "a" : ["m6A", "#003f5c"],
        "69426" : ["Am", "#58508d"],
        "17596" : ["Ino", "#8a508f"],
        "17802" : ["pseU", "#bc5090"],
        "19227" : ["Um", "#de5a79"],
        "19229" : ["Gm" , "#ff6361"],
        "19228" : ["Cm", "#ff8531"],
        "m" : ["m5C", "#ffa600"]
    }
    
    for i, bedfile in enumerate(modview.bedfiles):
        df = bedfile.dataframe
        pos = (df["Start"] - modview.gene_start).to_list()
        modification = df["Modified_Base_Code"].to_list()
        modfreq_bar_colors = [modification_colors.get(m)[1] for m in modification]
        coverage = df["Score"].to_list()
        modfreq = df["Percent_Modified"].to_list()
        modfreq_proportional = [(m/100)*c for m, c in zip(modfreq, coverage)]

        row = i + 1

        fig.add_trace(go.Scatter(
            x=pos,
            y=modfreq,
            mode='markers',
            marker=dict(
                size=7,
                color=modfreq_bar_colors,
            ),
            name=f"{bedfile.name} modification frequency",
            showlegend=False,
            hovertemplate=
                '<b>Type:</b> %{customdata[0]}<br>'
                '<b>Modification Frequency:</b> %{customdata[1]:.2f}%<br>'
                '<b>Coverage:</b> %{customdata[2]}'
                '<extra></extra>',
            customdata=list(zip(
                [modification_colors.get(m)[0] for m in modification],  
                modfreq,
                coverage                                                 
            ))
        ), row=row, col=1)

        # Create lines connecting scatter to baseline
        for j in range(len(pos)):
            fig.add_shape(
                type="line",
                x0=pos[j],
                x1=pos[j],
                y0=0,
                y1=modfreq[j],
                xref=f"x{row}",
                yref=f"y{row}",
                line=dict(
                    color=modfreq_bar_colors[j],
                    width=1.5
                )
            )

        fig.update_yaxes(
            title_text=f"<b>{bedfile.name}<b>",
            title_font=dict(size=15),
            showgrid=True,
            gridwidth=1,
            gridcolor='rgba(128,128,128,0.15)',
            zeroline=True,
            zerolinewidth=1,
            zerolinecolor='rgba(128,128,128,0.3)',
            range=[0, 100],
            row=row, col=1
        )
        
        fig.update_xaxes(
            showgrid=True,
            gridwidth=1,
            gridcolor='rgba(128,128,128,0.1)',
            row=row, col=1
        )
        
        fig.update_layout(
            barmode="overlay",
            barcornerradius="15"
        )

    return fig


