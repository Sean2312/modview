import polars as pl
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from modview.plotting.base_plot import BasePlot


class RegionPlotGenomicBed(BasePlot):

    def _init_subplots(self) -> go.Figure:
        n = self._n_files()
        total_rows = n + 3
        self._sequence_row = total_rows - 2
        self._target_row_forward = total_rows - 1
        self._target_row_reverse = total_rows

        row_heights = self._compute_row_heights()

        return make_subplots(
            rows=total_rows, cols=1,
            shared_xaxes=True,
            row_heights=row_heights,
            vertical_spacing=self.VERTICAL_SPACING
        )

    def _n_target_rows(self) -> int:
        return 2

    def _draw_target_tracks(self) -> None:
        exons_forward = [e for e in self.modview.exons if e.strand == "+"]
        exons_reverse = [e for e in self.modview.exons if e.strand == "-"]

        self._draw_target_body(row=self._target_row_forward)
        self._draw_target_body(row=self._target_row_reverse)
        self._draw_exons(exons=exons_forward, row=self._target_row_forward)
        self._draw_exons(exons=exons_reverse, row=self._target_row_reverse)

    def _draw_modification_tracks(self) -> None:
        for i, bedfile in enumerate(self.mapped):
            df = bedfile.dataframe
            row = i + 1

            df_forward = df.filter(pl.col("Strand") == "+")
            df_reverse = df.filter(pl.col("Strand") == "-")

            self._draw_ranked_bars(
                df=df_forward, row=row, reverse=False, adjusted=False,
                coverage_label="Coverage", position_label="Position",
            )
            self._draw_ranked_bars(
                df=df_reverse, row=row, reverse=True, adjusted=False,
                coverage_label="Coverage", position_label="Position",
            )

    def _style_axes(self) -> None:
        condition_colors = self._build_condition_colors()

        for target_row in (self._target_row_forward, self._target_row_reverse):
            self.fig.update_xaxes(
                range=[self.modview.start + 1, self.modview.end],
                minallowed=self.modview.start + 1,
                maxallowed=self.modview.end,
                showgrid=False,
                row=target_row, col=1
            )
            self.fig.update_yaxes(
                range=[-2, 2], fixedrange=True,
                visible=True, showticklabels=False,
                showgrid=False,
                row=target_row, col=1
            )

        self.fig.update_yaxes(
            title_text="<b>+</b>",
            title_font=dict(size=16, color="red"),
            row=self._target_row_forward, col=1
        )
        self.fig.update_yaxes(
            title_text="<b>|</b>",
            title_font=dict(size=16, color="red"),
            row=self._target_row_reverse, col=1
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
                range=[-100, 100], fixedrange=True,
                tickmode="array",
                tickvals=[-100, -50, 0, 50, 100],
                ticktext=["100", "50", "0", "50", "100"],
                row=row, col=1
            )

        self.fig.update_layout(
            barcornerradius="15",
            hovermode="x unified",
            hoverdistance=5,
            hoverlabel=dict(namelength=-1, bgcolor="white", font_size=16)
        )


class RegionPlotGenomicBam(RegionPlotGenomicBed):

    def _draw_modification_tracks(self) -> None:
        for i, bamfile in enumerate(self.mapped):
            df = bamfile.dataframe
            row = i + 1

            df_forward = df.filter(pl.col("Strand") == "+")
            df_reverse = df.filter(pl.col("Strand") == "-")

            self._draw_ranked_bars(
                df=df_forward, row=row, reverse=False, adjusted=True,
                coverage_label="N_Valid_Coverage", position_label="Position",
            )
            self._draw_ranked_bars(
                df=df_reverse, row=row, reverse=True, adjusted=True,
                coverage_label="N_Valid_Coverage", position_label="Position",
            )

            self._draw_coverage_track(bamfile, row=row, reverse=False)
            self._draw_coverage_track(bamfile, row=row, reverse=True)

    def _draw_coverage_track(self, bamfile, row: int, reverse: bool = False) -> None:
        start = self.modview.start
        end = self.modview.end
        coverage_x = list(range(start + 1, end + 1))  # BED 0-based -> 1-based (IGV-style) display

        # NOTE: assumes bamfile.coverage_forward / bamfile.coverage_reverse
        # exist as separate strand-split arrays — see open question above.
        # Falls back to the single combined `coverage` array if not present,
        # which reproduces the old (arguably incorrect) mirrored-total behavior.
        if hasattr(bamfile, "coverage_forward") and hasattr(bamfile, "coverage_reverse"):
            coverage_y = bamfile.coverage_reverse if reverse else bamfile.coverage_forward
        else:
            coverage_y = bamfile.coverage

        if reverse:
            coverage_y = [-y for y in coverage_y]
            hover = "<b>BAM Coverage (-):</b> %{customdata:d}<extra></extra>"
            custom = [abs(y) for y in coverage_y]
        else:
            hover = "<b>BAM Coverage (+):</b> %{y:d}<extra></extra>"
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
        super()._style_axes()

        def sample_max(bamfile) -> int:
            if hasattr(bamfile, "coverage_forward") and hasattr(bamfile, "coverage_reverse"):
                return max(
                    max(bamfile.coverage_forward, default=0),
                    max(bamfile.coverage_reverse, default=0),
                )
            return max(bamfile.coverage, default=0)

        global_max_cov = max((sample_max(b) for b in self.mapped), default=0)
        y_ceiling = global_max_cov * 1.05 if global_max_cov > 0 else 1

        for i, bamfile in enumerate(self.mapped):
            row = i + 1
            self.fig.update_yaxes(
                range=[-y_ceiling, y_ceiling], fixedrange=True,
                tickmode="array",
                tickvals=[-y_ceiling, -y_ceiling / 2, 0, y_ceiling / 2, y_ceiling],
                ticktext=[
                    f"{y_ceiling:.0f}", f"{y_ceiling / 2:.0f}", "0",
                    f"{y_ceiling / 2:.0f}", f"{y_ceiling:.0f}"
                ],
                row=row, col=1
            )