import plotly.graph_objects as go

from modview.plotting.base_plot import BasePlot
from plotly.subplots import make_subplots
from modview.config.bedmethyl import ModkitBedMethyl
from modview.config.view import View

class TargetPlot(BasePlot):
    def _init_subplots(self) -> go.Figure:
        n = self._n_files()
        total_rows = n + 2
        self._target_row = total_rows

        remaining = 1.0 - (self.TARGET_ROW_HEIGHT + self.SEQUENCE_ROW_HEIGHT)
        track_heigth = remaining / n

        row_heights = [track_heigth] * n
        row_heights.extend([self.SEQUENCE_ROW_HEIGHT, self.TARGET_ROW_HEIGHT])

        return make_subplots(
            rows=total_rows, cols=1,
            shared_xaxes=True,
            row_heights=row_heights,
            vertical_spacing=self.VERTICAL_SPACING
        )

    def _draw_target_tracks(self) -> None:
        self._draw_target_body(row=self._target_row)
        self._draw_exons(exons=self.modview.exons, row=self._target_row)
    
    def _draw_modification_tracks(self) -> None:
        for i, bedfile in enumerate(self.mapped):
            df = bedfile.dataframe.sort("Percent_Modified", descending=True)
            row = i + 1

            x = df["Start"].to_list()
            modified_base_code = df["Modified_Base_Code"].to_list()
            coverage = df["Score"].to_list()
            modification_freq = df["Percent_Modified"].to_list()
            strand = df["Strand"].to_list()
            bar_colors = [ModkitBedMethyl.MODIFICATION_COLORS.get(m)[1] for m in modified_base_code]

            self.fig.add_trace(go.Bar(
                x=x, y=modification_freq,
                marker=dict(
                    color=bar_colors, 
                    line=dict(width=0)
                ),
                width=1, showlegend=False,
                hovertemplate=
                    '<b>Position:</b> %{x:d}<br>'
                    '<b>Type:</b> %{customdata[0]}<br>'
                    '<b>Modification Frequency:</b> %{customdata[1]:.2f}%<br>'
                    '<b>Coverage:</b> %{customdata[2]}<br>'
                    '<b>Strand:<b> %{customdata[3]}'
                    '<extra></extra>',
                customdata=list(zip(
                    [ModkitBedMethyl.MODIFICATION_COLORS.get(m)[0] for m in modified_base_code],
                    modification_freq,
                    coverage,
                    strand
                ))
            ), row=row, col=1)

    def _style_axes(self) -> None:
        condition_colors = {}
        color_index = 0

        for bedfile in self.mapped:
            if bedfile.condition not in condition_colors:
                condition_colors[bedfile.condition] = View.CONDITION_COLORS[color_index % len(View.CONDITION_COLORS)]
                color_index += 1

        self.fig.update_xaxes(
            range=[self.modview.start, self.modview.end],
            minallowed=self.modview.start,
            maxallowed=self.modview.end,
            showgrid=False,
            row=self._target_row, col=1
        )
        self.fig.update_yaxes(
            range=[-2, 2], fixedrange=True,
            visible=False, showgrid=False,
            row=self._target_row, col=1
        )

        for i, bedfile in enumerate(self.mapped):
            row = i + 1
            name_truncated = bedfile.name[:14] + "..." if len(bedfile.name) > 14 else bedfile.name 
            self.fig.update_xaxes(
                minallowed=self.modview.start,
                maxallowed=self.modview.end,
                showgrid=True,
                gridwidth=1, gridcolor="rgba(128, 128, 128, 0.1)",
                showspikes=False,
                row=row, col=1
            )
            self.fig.update_yaxes(
                title_text=f'<span style="color:{condition_colors[bedfile.condition]}">▌</span> <b>{name_truncated}<b>', title_font=(dict(size=11)),
                showgrid=True,
                gridwidth=1, gridcolor="rgba(128, 128, 128, 0.15)",
                zeroline=True,
                zerolinewidth=1, zerolinecolor="rgba(128, 128, 128, 0.3)",
                range=[0 ,100], fixedrange=True,
                row=row, col=1
            )
            
        self.fig.update_layout(
            barcornerradius="15",
            hovermode="x unified",
            hoverdistance=5,
            hoverlabel=dict(
                namelength=-1,
                bgcolor="white",
                font_size=16
            )
        )