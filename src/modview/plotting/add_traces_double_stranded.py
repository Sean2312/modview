import plotly.graph_objects as go
from modview.data_structures import ModView
from modview.config import MODIFICATION_COLORS
import polars as pl

def add_traces_double_stranded(fig: go.Figure, modview: ModView) -> go.Figure:
    for i, bedfile in enumerate(modview.bed_files):
        df = bedfile.dataframe
        row = i + 1
        n_files = len(modview.bed_files)
        total_rows = n_files + 3
        sequence_row = total_rows - 2


        forward_df = df.filter(
            pl.col("Strand") == "+"
        )
        forward_strands = forward_df["Strand"].to_list()
        forward_pos = forward_df["Start"].to_list()
        forward_modification = forward_df["Modified_Base_Code"].to_list()
        forward_bar_color = [MODIFICATION_COLORS.get(m)[1] for m in forward_modification]
        forward_coverage = forward_df["Score"].to_list()
        forward_modification_freq = forward_df["Percent_Modified"].to_list()

        reverse_df = df.filter(
            pl.col("Strand") == "-"
        )
        reverse_strands = reverse_df["Strand"].to_list()
        reverse_pos = reverse_df["Start"].to_list()
        reverse_modification = reverse_df["Modified_Base_Code"].to_list()
        reverse_bar_color = [MODIFICATION_COLORS.get(m)[1] for m in reverse_modification]
        reverse_coverage = reverse_df["Score"].to_list()
        reverse_modification_freq = reverse_df["Percent_Modified"].to_list()

        fig.add_trace(go.Bar(
            x=forward_pos,
            y=forward_modification_freq,
            marker=dict(
                color=forward_bar_color,
                line=dict(width=0)
            ),
            width=1,
            showlegend=False,
            hovertemplate=
                '<b>Position:</b> %{x:d}<br>'
                '<b>Type:</b> %{customdata[0]}<br>'
                '<b>Modification Frequency:</b> %{customdata[1]:.2f}%<br>'
                '<b>Coverage:</b> %{customdata[2]}<br>'
                '<b>Strand:</b> %{customdata[3]}'
                '<extra></extra>',
            customdata=list(zip(
                [MODIFICATION_COLORS.get(m)[0] for m in forward_modification],
                forward_modification_freq,
                forward_coverage,
                forward_strands
            ))
        ), row=row, col=1)

        fig.add_trace(go.Bar(
            x=reverse_pos,
            y=[-y for y in reverse_modification_freq],
            marker=dict(
                color=reverse_bar_color,
                line=dict(width=0)
            ),
            width=1,
            showlegend=False,
            hovertemplate=
                '<b>Position:</b> %{x:d}<br>'
                '<b>Type:</b> %{customdata[0]}<br>'
                '<b>Modification Frequency:</b> %{customdata[1]:.2f}%<br>'
                '<b>Coverage:</b> %{customdata[2]}<br>'
                '<b>Strand:</b> %{customdata[3]}'
                '<extra></extra>',
            customdata=list(zip(
                [MODIFICATION_COLORS.get(m)[0] for m in reverse_modification],
                reverse_modification_freq,
                reverse_coverage,
                reverse_strands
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
            range=[-100, 100],
            fixedrange=True,
            tickmode="array",
            tickvals=[-100, -50, 0, 50, 100],
            ticktext=["100", "50", "0", "50", "100"],
            row=i + 1, col=1
        )

        fig.update_xaxes(
            showgrid=True,
            gridwidth=True,
            gridcolor='rgba(128,128,128,0.1)',
            row=i + 1, col=1
        )

    fig.update_yaxes(
        range=[-1, 1],
        fixedrange=True,
        visible=False,
        showticklabels=False,
        row=sequence_row,
        col=1
    )
            
    fig.update_layout(
        barcornerradius="15",
        hovermode="x unified",
        hoverdistance=50
    )

    
    return fig