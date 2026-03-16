import polars as pl
import plotly.graph_objects as go

from modview.plotting.base_plot import BasePlot
from plotly.subplots import make_subplots
from modview.config.bedmethyl import ModkitBedMethyl
from modview.config.view import View

class RegionPlot(BasePlot):
    def _init_subplots(self) -> go.Figure:
        n = self._n_files()
        total_rows = n + 3
        self._target_row_forward = total_rows - 1
        self._target_row_reverse = total_rows

        remaining = 1.0 - (self.TARGET_ROW_HEIGHT * 2 + self.SEQUENCE_ROW_HEIGHT)
        track_height = remaining / n

        row_heights = [track_height] * n
        row_heights.extend([self.SEQUENCE_ROW_HEIGHT, self.TARGET_ROW_HEIGHT, self.TARGET_ROW_HEIGHT])

        return make_subplots(
            rows=total_rows, cols=1,
            shared_xaxes=True,
            row_heights=row_heights,
            vertical_spacing=self.VERTICAL_SPACING
        )
    
    def _draw_target_tracks(self) ->None:
        exons_forward, exons_reverse = [], []
        for exon in self.modview.exons:
            if exon.strand == "+":
                exons_forward.append(exon)
            else:
                exons_reverse.append(exon)

        self._draw_target_body(row=self._target_row_forward)
        self._draw_target_body(row=self._target_row_reverse)
        self._draw_exons(exons=exons_forward, row=self._target_row_forward)
        self._draw_exons(exons=exons_reverse, row=self._target_row_reverse)
    
    def _draw_modification_tracks(self) -> None:
        for i, bedfile in enumerate(self.mapped):
            df = bedfile.dataframe
            row = i + 1

            df_forward = df.filter(
                pl.col("Strand") == "+"
            )
            x_forward = df_forward["Start"].to_list()
            modified_base_code_forward = df_forward["Modified_Base_Code"].to_list()
            coverage_forward = df_forward["Score"].to_list()
            modification_freq_forward = df_forward["Percent_Modified"].to_list()
            strand_forward = df_forward["Strand"].to_list()
            bar_colors_forward = [ModkitBedMethyl.MODIFICATION_COLORS.get(m)[1] for m in modified_base_code_forward]

            df_reverse = df.filter(
                pl.col("Strand") == "-"
            )
            x_reverse = df_reverse["Start"].to_list()
            modified_base_code_reverse = df_reverse["Modified_Base_Code"].to_list()
            coverage_reverse = df_reverse["Score"].to_list()
            modification_freq_reverse = df_reverse["Percent_Modified"].to_list()
            strand_reverse = df_reverse["Strand"].to_list()
            bar_colors_reverse = [ModkitBedMethyl.MODIFICATION_COLORS.get(m)[1] for m in modified_base_code_reverse]

            self.fig.add_trace(go.Bar(
                x=x_forward, y=modification_freq_forward,
                marker=dict(
                    color=bar_colors_forward,
                    line=dict(width=0)
                ),
                width=1, showlegend=False,
                hovertemplate=
                    '<b>Position:</b> %{x:d}<br>'
                    '<b>Type:</b> %{customdata[0]}<br>'
                    '<b>Modification Frequency:</b> %{customdata[1]:.2f}%<br>'
                    '<b>Coverage:</b> %{customdata[2]}<br>'
                    '<b>Strand:</b> %{customdata[3]}'
                    '<extra></extra>',
                customdata=list(zip(
                    [ModkitBedMethyl.MODIFICATION_COLORS.get(m)[0] for m in modified_base_code_forward],
                    modification_freq_forward,
                    coverage_forward,
                    strand_forward
                ))
            ), row=row, col=1)
            self.fig.add_trace(go.Bar(
                x=x_reverse, y=[-y for y in modification_freq_reverse],
                marker=dict(
                    color=bar_colors_reverse,
                    line=dict(width=0)
                ),
                width=1, showlegend=False,
                hovertemplate=
                    '<b>Position:</b> %{x:d}<br>'
                    '<b>Type:</b> %{customdata[0]}<br>'
                    '<b>Modification Frequency:</b> %{customdata[1]:.2f}%<br>'
                    '<b>Coverage:</b> %{customdata[2]}<br>'
                    '<b>Strand:</b> %{customdata[3]}'
                    '<extra></extra>',
                customdata=list(zip(
                    [ModkitBedMethyl.MODIFICATION_COLORS.get(m)[0] for m in modified_base_code_reverse],
                    modification_freq_reverse,
                    coverage_reverse,
                    strand_reverse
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
            row=self._target_row_forward, col=1
        )
        self.fig.update_xaxes(
            range=[self.modview.start, self.modview.end],
            minallowed=self.modview.start,
            maxallowed=self.modview.end,
            showgrid=False,
            row=self._target_row_reverse, col=1
        )
        self.fig.update_yaxes(
            range=[-2, 2], fixedrange=True,
            visible=True, showticklabels=False,
            showgrid=False, 
            title_text="<b>+<b>",
            title_font=dict(size=16, color="red"),
            row=self._target_row_forward, col=1
        )
        self.fig.update_yaxes(
            range=[-2, 2], fixedrange=True,
            visible=True, showticklabels=False,
            showgrid=False,
            title_text="<b>|<b>",
            title_font=dict(size=16, color="red"),
            row=self._target_row_reverse, col=1
        )

        for i, bedfile in enumerate(self.mapped):
            row = i + 1
            name_truncated = bedfile.name[:14] + "..." if len(bedfile.name) > 14 else bedfile.name 
            self.fig.update_xaxes(
                minallowed=self.modview.start,
                maxallowed=self.modview.end,
                showgrid=True,
                gridwidth=1, gridcolor="rgba(128, 128, 128, 0.1)",
                row=row, col=1
            )
            self.fig.update_yaxes(
                title_text=f'<span style="color:{condition_colors[bedfile.condition]}">▌</span> <b>{name_truncated}<b>', title_font=(dict(size=11)),
                showgrid=True,
                gridwidth=1, gridcolor="rgba(128, 128, 128, 0.15)",
                zeroline=True,
                zerolinewidth=1, zerolinecolor="rgba(128, 128, 128, 0.3)",
                range=[-100 ,100], fixedrange=True,
                tickmode="array", 
                tickvals=[-100, -50, 0, 50, 100], ticktext=["100", "50", "0", "50", "100"],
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