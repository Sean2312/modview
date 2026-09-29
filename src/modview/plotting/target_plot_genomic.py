import plotly.graph_objects as go
from plotly.subplots import make_subplots
from modview.plotting.base_plot import BasePlot

class TargetPlotGenomicBed(BasePlot):

    def _init_subplots(self) -> go.Figure:
        n = self._n_files()
        total_rows = n + 2
        self._target_row = total_rows
        self._sequence_row = total_rows - 1

        row_heights = self._compute_row_heights()

        return make_subplots(
            rows=total_rows,
            cols=1,
            shared_xaxes=True,
            row_heights=row_heights,
            vertical_spacing=self.VERTICAL_SPACING
        )
    
    def _draw_target_tracks(self) -> None:
        self._draw_target_body(row=self._target_row)
        self._draw_exons(exons=self.modview.exons, row=self._target_row)

    def _draw_modification_tracks(self) -> None:
        for i, bedfile in enumerate(self.mapped):
            row = i + 1
            self._draw_ranked_bars(
                df=bedfile.dataframe,
                row=row,
                reverse=False,
                adjusted=False,
                coverage_label="Coverage",
                position_label="Position",
            )
 
    def _style_axes(self) -> None:
        condition_colors = self._build_condition_colors()
 
        self.fig.update_xaxes(
            range=[self.modview.start + 1, self.modview.end],
            minallowed=self.modview.start + 1,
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
            name_truncated = bedfile.name[:14] + "…" if len(bedfile.name) > 14 else bedfile.name
            color = condition_colors[bedfile.condition]
 
            self.fig.update_xaxes(
                minallowed=self.modview.start + 1,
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
                showgrid=True,
                gridwidth=1, gridcolor="rgba(128,128,128,0.15)",
                zeroline=True,
                zerolinewidth=1, zerolinecolor="rgba(128,128,128,0.3)",
                range=[0, 100], fixedrange=True,
                row=row, col=1
            )
 
        self.fig.update_layout(
            barcornerradius="15",
            hovermode="x unified",
            hoverdistance=5,
            hoverlabel=dict(namelength=-1, bgcolor="white", font_size=16)
        )

class TargetPlotGenomicBam(TargetPlotGenomicBed):

    def _draw_modification_tracks(self) -> None:
        for i, bamfile in enumerate(self.mapped):
            row = i + 1
            self._draw_ranked_bars(
                df=bamfile.dataframe,
                row=row,
                reverse=False,
                adjusted=True,
                coverage_label="N_Valid_Coverage",
                position_label="Position",
            )
            self._draw_coverage_track(bamfile, row=row)

    def _draw_coverage_track(self, bamfile, row: int, reverse: bool = False) -> None:
        start = self.modview.start
        end = self.modview.end
        coverage_x = list(range(start + 1, end + 1))  # BED 0-based -> 1-based (IGV-style) display
        coverage_y = bamfile.coverage

        if reverse:
            coverage_y = [-y for y in coverage_y]
            hover = "<b>BAM Coverage:</b> %{customdata:d}<extra></extra>"
            custom = bamfile.coverage
        else:
            hover = "<b>BAM Coverage:</b> %{y:d}<extra></extra>"
            custom = None

        self.fig.add_trace(go.Scatter(
            x=coverage_x,
            y=coverage_y,
            mode="lines",
            line=dict(
                color="rgba(44, 62, 80, 0.6)",
                width=1.5,
                shape="hvh"
            ),
            fill="tozeroy",
            fillcolor="rgba(44, 62, 80, 0.12)",
            showlegend=False,
            hovertemplate=hover,
            customdata=custom,
            hoverinfo="skip" if reverse else None,
        ), row=row, col=1)

    def _style_axes(self) -> None:
        condition_colors = self._build_condition_colors()

        self.fig.update_xaxes(
            range=[self.modview.start + 1, self.modview.end],
            minallowed=self.modview.start + 1,
            maxallowed=self.modview.end,
            showgrid=False,
            row=self._target_row, col=1
        )
        self.fig.update_yaxes(
            range=[-2, 2], fixedrange=True,
            visible=False, showgrid=False,
            row=self._target_row, col=1
        )

        global_max_coverage = max(
            (max(bamfile.coverage) for bamfile in self.mapped if bamfile.coverage),
            default=0
        )
        y_ceiling = global_max_coverage * 1.05 if global_max_coverage > 0 else 1

        for i, bamfile in enumerate(self.mapped):
            row = i + 1
            name_truncated = bamfile.name[:14] + "…" if len(bamfile.name) > 14 else bamfile.name
            color = condition_colors[bamfile.condition]

            self.fig.update_xaxes(
                minallowed=self.modview.start + 1,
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
                showgrid=True,
                gridwidth=1, gridcolor="rgba(128,128,128,0.15)",
                zeroline=True,
                zerolinewidth=1, zerolinecolor="rgba(128,128,128,0.3)",
                range=[0, y_ceiling], fixedrange=True,
                row=row, col=1
            )

        self.fig.update_layout(
            barcornerradius="15",
            hovermode="x unified",
            hoverdistance=5,
            hoverlabel=dict(namelength=-1, bgcolor="white", font_size=16)
        )

