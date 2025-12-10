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
    
    coverage_colors = [
        "#FF0800", "#FF4F00", "#00FF00", "#007FFF", 
        "#8F00FF", "#993300", "#FFBF00", "#8C92AC"
    ]
    
    
    for i, bedfile in enumerate(modview.bedfiles):
        df = bedfile.dataframe
        pos = (df["Start"] - modview.gene_start).to_list()
        modification = df["Modified_Base_Code"].to_list()
        modfreq_bar_colors = [modification_colors.get(m)[1] for m in modification]
        coverage = df["Score"].to_list()
        modfreq = df["Percent_Modified"].to_list()

        coverage_row = 2*i + 1
        modfreq_row = 2*i + 2

        fig.add_trace(go.Bar(
            x=pos,
            y=coverage,
            marker=dict(
                color=coverage_colors[i],
                line=dict(width=0),
                opacity=0.85
            ),
            name=f"{bedfile.name} coverage",
            width=3,
            hovertemplate='<b>Position:</b> %{x}<br>' +
                         '<b>Coverage:</b> %{y}<br>' +
                         '<extra></extra>'
        ), row=coverage_row, col=1)

        fig.add_trace(go.Bar(
            x=pos,
            y=modfreq,
            marker=dict(
                color=modfreq_bar_colors,
                #color=modfreq_colors[i],
                line=dict(width=0),
                opacity=0.85
            ),
            name=f"{bedfile.name} modification frequency",
            width=3,
            hovertemplate='<b>Position:</b> %{x}<br>' +
                         '<b>Mod Freq:</b> %{y}%<br>' +
                         '<b>Type:<b> %{customdata}<br>' +
                         '<extra></extra>',
            customdata=[modification_colors.get(m)[0] for m in modification]
        ), row=modfreq_row, col=1)

        fig.update_yaxes(
            title_text="<b>Coverage</b>",
            title_font=dict(size=11),
            showgrid=True,
            gridwidth=1,
            gridcolor='rgba(128,128,128,0.15)',
            zeroline=True,
            zerolinewidth=1,
            zerolinecolor='rgba(128,128,128,0.3)',
            row=coverage_row, col=1
        )
        
        fig.update_yaxes(
            title_text="<b>Mod %</b>",
            title_font=dict(size=11),
            showgrid=True,
            gridwidth=1,
            gridcolor='rgba(128,128,128,0.15)',
            zeroline=True,
            zerolinewidth=1,
            zerolinecolor='rgba(128,128,128,0.3)',
            range=[0, 100],
            row=modfreq_row, col=1
        )

        fig.update_xaxes(
            showgrid=True,
            gridwidth=1,
            gridcolor='rgba(128,128,128,0.1)',
            row=coverage_row, col=1
        )
        
        fig.update_xaxes(
            showgrid=True,
            gridwidth=1,
            gridcolor='rgba(128,128,128,0.1)',
            row=modfreq_row, col=1
        )

    return fig


