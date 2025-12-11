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

        fig.add_trace(go.Bar(
            x=pos,
            y=coverage,
            marker=dict(
                color="gray",
                line=dict(width=0),
                opacity=0.85
            ),
            name=f"{bedfile.name} coverage",
            width=1,
            showlegend=False,
            hovertemplate='<b>Position:</b> %{x}<br>' +
                         '<b>Coverage:</b> %{y}<br>' +
                         '<extra></extra>'
        ), row=row, col=1)

        # Overlay bar
        fig.add_trace(go.Bar(
            x=pos,
            y=modfreq_proportional,
            marker=dict(
                color=modfreq_bar_colors,
                line=dict(width=0),
                opacity=0.85
            ),
            name=f"{bedfile.name} modification frequency",
            width=1,
            showlegend=False,
            hovertemplate='<b>Position:</b> %{x}<br>' +
                         '<b>Mod Freq:</b> %{customdata[1]}%<br>' +
                         '<b>Type:<b> %{customdata[0]}<br>' +
                         '<extra></extra>',
            customdata=list(zip(
                [modification_colors.get(m)[0] for m in modification],  
                modfreq                                                 
            ))
        ), row=row, col=1)

        fig.update_yaxes(
            title_text=f"<b>{bedfile.name}<b>",
            title_font=dict(size=11),
            showgrid=True,
            gridwidth=1,
            gridcolor='rgba(128,128,128,0.15)',
            zeroline=True,
            zerolinewidth=1,
            zerolinecolor='rgba(128,128,128,0.3)',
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


