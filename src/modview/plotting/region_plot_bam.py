import polars as pl 
import plotly.graph_objects as go

from modview.plotting.base_plot import BasePlot
from plotly.subplots import make_subplots
from modview.config.bedmethyl import ModkitBedMethyl
from modview.config.view import View

class RegionPlotBam(BasePlot):
    def _init_subplots(self) -> go.Figure:
        n = self._n_files()
        total_rows = n + 3
        #TODO: Maybe split sequence in forward and reverse 
        self._sequence_row = total_rows - 2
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
        for i, bamfile in enumerate(self.mapped):
            df = bamfile.dataframe
            row = i + 1

            df_forward = df.filter(pl.col("Strand") == "+")
            df_reverse = df.filter(pl.col("Strand") == "-")

            df_forward_ranked = (
                df_forward
                .sort(["Start", "Percent_Modified"], descending=[False, True])
                .with_columns(
                    pl.int_range(pl.len()).over("Start").alias("_rank")
                )
            )

            df_reverse_ranked = (
                df_reverse
                .sort(["Start", "Percent_Modified"], descending=[False, True])
                .with_columns(
                    pl.int_range(pl.len()).over("Start").alias("_rank")
                )
            )

            # Bug 1 fix: was reading df["_rank"] (wrong dataframe, no _rank column)
            max_rank_forward = df_forward_ranked["_rank"].max() if not df_forward_ranked.is_empty() else -1
            max_rank_reverse = df_reverse_ranked["_rank"].max() if not df_reverse_ranked.is_empty() else -1

            # Bug 2+3 fix: data extraction and add_trace live inside the rank loops
            for rank in range(0, max_rank_forward + 1):
                sub_forward = df_forward_ranked.filter(pl.col("_rank") == rank)
                if sub_forward.is_empty():
                    continue

                x_forward = sub_forward["Start"].to_list()
                modified_base_code_forward = sub_forward["Modified_Base_Code"].to_list()
                n_valid_cov_forward = sub_forward["Score"].to_list()
                modification_freq_forward = sub_forward["Percent_Modified"].to_list()
                strand_forward = sub_forward["Strand"].to_list()
                bar_colors_forward = [
                    ModkitBedMethyl.MODIFICATION_COLORS.get(m)[1]
                    for m in modified_base_code_forward
                ]

                modification_freq_forward_adj = [
                    (mf / 100.0) * cov
                    for mf, cov in zip(modification_freq_forward, n_valid_cov_forward)
                ]

                self.fig.add_trace(go.Bar(
                    x=x_forward,
                    y=modification_freq_forward_adj,
                    marker=dict(color=bar_colors_forward, line=dict(width=0)),
                    width=1,
                    showlegend=False,
                    hovertemplate=(
                        '<b>Position:</b> %{x:d}<br>'
                        '<b>Type:</b> %{customdata[0]}<br>'
                        '<b>Modification Frequency:</b> %{customdata[1]:.2f}%<br>'
                        '<b>N_Valid_Coverage:</b> %{customdata[2]}<br>'
                        '<b>Strand:</b> %{customdata[3]}'
                        '<extra></extra>'
                    ),
                    customdata=list(zip(
                        [ModkitBedMethyl.MODIFICATION_COLORS.get(m)[0] for m in modified_base_code_forward],
                        modification_freq_forward,
                        n_valid_cov_forward,
                        strand_forward,
                    ))
                ), row=row, col=1)

            for rank in range(0, max_rank_reverse + 1):
                sub_reverse = df_reverse_ranked.filter(pl.col("_rank") == rank)
                if sub_reverse.is_empty():
                    continue

                x_reverse = sub_reverse["Start"].to_list()
                modified_base_code_reverse = sub_reverse["Modified_Base_Code"].to_list()
                n_valid_cov_reverse = sub_reverse["Score"].to_list()
                modification_freq_reverse = sub_reverse["Percent_Modified"].to_list()
                strand_reverse = sub_reverse["Strand"].to_list()
                bar_colors_reverse = [
                    ModkitBedMethyl.MODIFICATION_COLORS.get(m)[1]
                    for m in modified_base_code_reverse
                ]

                modification_freq_reverse_adj = [
                    (mf / 100.0) * cov
                    for mf, cov in zip(modification_freq_reverse, n_valid_cov_reverse)
                ]

                self.fig.add_trace(go.Bar(
                    x=x_reverse,
                    y=[-y for y in modification_freq_reverse_adj],
                    marker=dict(color=bar_colors_reverse, line=dict(width=0)),
                    width=1,
                    showlegend=False,
                    hovertemplate=(
                        '<b>Position:</b> %{x:d}<br>'
                        '<b>Type:</b> %{customdata[0]}<br>'
                        '<b>Modification Frequency:</b> %{customdata[1]:.2f}%<br>'
                        '<b>N_Valid_Coverage:</b> %{customdata[2]}<br>'
                        '<b>Strand:</b> %{customdata[3]}'
                        '<extra></extra>'
                    ),
                    customdata=list(zip(
                        [ModkitBedMethyl.MODIFICATION_COLORS.get(m)[0] for m in modified_base_code_reverse],
                        modification_freq_reverse,
                        n_valid_cov_reverse,
                        strand_reverse,
                    ))
                ), row=row, col=1)

            # Coverage overlay (same as before — outside rank loops, once per file)
            coverage_x = list(range(self.modview.start, self.modview.end))
            self.fig.add_trace(go.Scatter(
                x=coverage_x,
                y=bamfile.coverage,
                mode="lines",
                line=dict(color="rgba(44, 62, 80, 0.6)", width=1.5, shape="hvh"),
                fill="tozeroy",
                fillcolor="rgba(44, 62, 80, 0.12)",
                showlegend=False,
                hovertemplate='<b>BAM Coverage:</b> %{y:d}<extra></extra>',
            ), row=row, col=1)

            self.fig.add_trace(go.Scatter(
                x=coverage_x,
                y=[-y for y in bamfile.coverage],
                mode="lines",
                line=dict(color="rgba(44, 62, 80, 0.6)", width=1.5, shape="hvh"),
                fill="tozeroy",
                fillcolor="rgba(44, 62, 80, 0.12)",
                showlegend=False,
                hoverinfo="skip"
            ), row=row, col=1)

    def _style_axes(self) -> None:
        condition_colors = {}
        color_index = 0

        for bamfile in self.mapped:
            if bamfile.condition not in condition_colors:
                condition_colors[bamfile.condition] = View.CONDITION_COLORS[color_index % len(View.CONDITION_COLORS)]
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
            range=[-2, 2],
            fixedrange=True,
            visible=True,
            showticklabels=False,
            showgrid=False, 
            title_text="<b>+<b>",
            title_font=dict(size=16, color="red"),
            row=self._target_row_forward, col=1
        )

        self.fig.update_yaxes(
            range=[-2, 2],
            fixedrange=True,
            visible=True,
            showticklabels=False,
            showgrid=False,
            title_text="<b>|<b>",
            title_font=dict(size=16, color="red"),
            row=self._target_row_reverse, col=1
        )

        for i, bamfile in enumerate(self.mapped):
            row = i + 1
            name_truncated = bamfile.name[:14] + "..." if len(bamfile.name) > 14 else bamfile.name 

            self.fig.update_xaxes(
                minallowed=self.modview.start,
                maxallowed=self.modview.end,
                showgrid=True,
                gridwidth=1, gridcolor="rgba(128, 128, 128, 0.1)",
                row=row, col=1
            )
            self.fig.update_yaxes(
                title_text=(
                    f'<span style="color:{condition_colors[bamfile.condition]}">▌</span> ' 
                    f'<b>{name_truncated}<b>'
                ),
                title_font=(dict(size=11)),
                showgrid=True,
                gridwidth=1,
                gridcolor="rgba(128, 128, 128, 0.15)",
                zeroline=True,
                zerolinewidth=1,
                zerolinecolor="rgba(128, 128, 128, 0.3)",
                fixedrange=True,
                #tickmode="array", 
                #tickvals=[-100, -50, 0, 50, 100],
                #ticktext=["100", "50", "0", "50", "100"],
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