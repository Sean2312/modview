from modview.plotting.base_plot import BasePlot
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from modview.config.bedmethyl import ModkitBedMethyl
from modview.config.view import View
import polars as pl


class TargetPlotBam(BasePlot):
    def _init_subplots(self) -> go.Figure:
        n = self._n_files()
        total_rows = n + 2
        self._target_row = total_rows
        self._sequence_row = total_rows - 1

        remaining = 1.0 - (self.TARGET_ROW_HEIGHT + self.SEQUENCE_ROW_HEIGHT)
        track_height = remaining / n
        row_heights = [track_height] * n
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
        for i, bamfile in enumerate(self.mapped):
            row = i + 1
            #df = bamfile.dataframe.sort("Percent_Modified", descending=True)

            df = (
                bamfile.dataframe
                .sort(["Start", "Percent_Modified"], descending=[False, True])
                .with_columns(
                    pl.int_range(pl.len()).over("Start").alias("_rank")
                )
            )
            max_rank = df["_rank"].max()

            for rank in range(0, max_rank + 1):
                sub = df.filter(pl.col("_rank") == rank)
                if sub.is_empty():
                    continue

                x = sub["Start"].to_list()
                modified_base_code = sub["Modified_Base_Code"].to_list()
                n_valid_cov = sub["Score"].to_list()
                modification_freq = sub["Percent_Modified"].to_list()
                strand = sub["Strand"].to_list()
                bar_colors = [ModkitBedMethyl.MODIFICATION_COLORS.get(m)[1] for m in modified_base_code]

                # Make modification frequency proportional to coverage
                modification_freq_adj = [
                    (mf / 100.0) * cov
                    for mf, cov in zip(modification_freq, n_valid_cov)
                ]

                self.fig.add_trace(go.Bar(
                    x=x,
                    y=modification_freq_adj,
                    marker=dict(
                        color=bar_colors,
                        line=dict(width=0)
                    ),
                    width=1,
                    showlegend=False,
                    hovertemplate=
                        '<b>Position:</b> %{x:d}<br>'
                        '<b>Type:</b> %{customdata[0]}<br>'
                        '<b>Modification Frequency:</b> %{customdata[1]:.2f}%<br>'
                        '<b>N_Valid_Coverage (Modkit):</b> %{customdata[2]}<br>'
                        '<b>Strand:</b> %{customdata[3]}<br>'
                        '<extra></extra>',
                    customdata=list(zip(
                        [ModkitBedMethyl.MODIFICATION_COLORS.get(m)[0] for m in modified_base_code],
                        modification_freq,
                        n_valid_cov,
                        strand
                    ))
                ), row=row, col=1)
    
            coverage_x = list(range(self.modview.start, self.modview.end))
            self.fig.add_trace(go.Scatter(
                x=coverage_x,
                y=bamfile.coverage,
                mode="lines",
                line=dict(color="rgba(44, 62, 80, 0.6)", width=1.5, shape="hvh"),
                fill="tozeroy",
                fillcolor="rgba(44, 62, 80, 0.12)",
                showlegend=False,
                hovertemplate=
                    '<b>BAM Coverage:</b> %{y:d}'
                    '<extra></extra>',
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

        for i, bamfile in enumerate(self.mapped):
            row = i + 1
            name_truncated = bamfile.name[:14] + "…" if len(bamfile.name) > 14 else bamfile.name
            color = condition_colors[bamfile.condition]

            self.fig.update_xaxes(
                minallowed=self.modview.start,
                maxallowed=self.modview.end,
                showgrid=True,
                gridwidth=1, gridcolor="rgba(128,128,128,0.1)",
                showspikes=False,
                row=row, col=1
            )

            self.fig.update_yaxes(
                title_text=(
                    f'<span style="color:{color}">▌</span> '
                    f'<b>{name_truncated}</b>'
                ),
                title_font=dict(size=11),
                fixedrange=True,
                showgrid=True,
                gridwidth=1, gridcolor="rgba(128,128,128,0.15)",
                zeroline=True,
                zerolinewidth=1, zerolinecolor="rgba(128,128,128,0.3)",
                secondary_y=False,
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