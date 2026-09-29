import polars as pl
from typing import Optional
import plotly.graph_objects as go
from abc import ABC, abstractmethod
from modview.config.view import View
from modview.config.modkit_bedmethyl import ModkitBedMethyl
from modview.core.models import ModView, BedFile, BamFile, Exon

class BasePlot(ABC):
    TARGET_COLOR = "#2C3E50"
    EXON_COLOR = "#007FFF"
    BACKGROUND_COLOR = "#f7f8fa"
    VERTICAL_SPACING = 0.03

    TARGET_ROW_PX = 40
    SEQUENCE_ROW_PX = 90

    MIN_TRACK_PX = 150
    FULL_SCREEN_PX = 850

    def __init__(
        self,
        modview: ModView,
        mapped: list[BedFile | BamFile]
    ):
        self.modview = modview
        self.mapped = mapped
        self.fig: Optional[go.Figure] = None

    def _n_target_rows(self) -> int:
        return 1

    def _compute_total_height(self) -> float:
        n = self._n_files()
        overhead = self.SEQUENCE_ROW_PX + self._n_target_rows() * self.TARGET_ROW_PX
        min_needed = n * self.MIN_TRACK_PX + overhead
        return max(self.FULL_SCREEN_PX, min_needed)

    def _compute_row_heights(self) -> list[float]:
        n = self._n_files()
        total_height = self._compute_total_height()
        overhead = self.SEQUENCE_ROW_PX + self._n_target_rows() * self.TARGET_ROW_PX
        track_px = (total_height - overhead) / n

        row_heights = [track_px / total_height] * n
        row_heights.append(self.SEQUENCE_ROW_PX / total_height)
        row_heights.extend([self.TARGET_ROW_PX / total_height] * self._n_target_rows())
        return row_heights

    def draw(self) -> go.Figure:
        self.fig = self._init_subplots()
        self._draw_target_tracks()
        self._draw_modification_tracks()
        self._draw_fasta_track()
        self._style_axes()
        self._apply_layout()
        return self.fig

    @abstractmethod
    def _init_subplots(self) -> go.Figure: ...

    @abstractmethod
    def _draw_target_tracks(self) -> None: ...

    @abstractmethod
    def _draw_modification_tracks(self) -> None: ...

    @abstractmethod
    def _style_axes(self) -> None: ...

    def _draw_target_body(self, row: int) -> None:
        self.fig.add_shape(
            type="rect",
            x0=self.modview.start + 1,  # BED 0-based -> 1-based (IGV-style) display
            x1=self.modview.end,
            y0=-1, y1=1,
            fillcolor=self.TARGET_COLOR,
            line=dict(width=0),
            row=row, col=1
        )

    def _draw_exons(self, exons: list[Exon], row: int) -> None:
        for exon in exons:
            self.fig.add_shape(
                type="rect",
                x0=exon.start + 1,  # BED 0-based -> 1-based (IGV-style) display
                x1=exon.end,
                y0=-2, y1=2,
                fillcolor=self.EXON_COLOR,
                line=dict(width=0),
                row=row, col=1
            )

    def _draw_ranked_bars(
        self,
        df,
        row: int,
        reverse: bool = False,
        adjusted: bool = False,
        show_strand: bool = True,
        coverage_label: str = "Coverage",
        position_label: str = "Position",
    ) -> None:
        if df.is_empty():
            return

        df_ranked = (
            df.sort(["Start", "Percent_Modified"], descending=[False, True])
            .with_columns(pl.int_range(pl.len()).over("Start").alias("_rank"))
        )
        max_rank = df_ranked["_rank"].max()

        for rank in range(0, max_rank + 1):
            sub = df_ranked.filter(pl.col("_rank") == rank)
            if sub.is_empty():
                continue

            x = sub["End"].to_list()  # End == Start + 1: numerically the 1-based (IGV-style) position
            modified_base_code = sub["Modified_Base_Code"].to_list()
            coverage = sub["Score"].to_list()
            modification_freq = sub["Percent_Modified"].to_list()
            bar_colors = [
                ModkitBedMethyl.MODIFICATION_COLORS.get(m)[1]
                for m in modified_base_code
            ]

            if adjusted:
                y_values = [(mf / 100.0) * cov for mf, cov in zip(modification_freq, coverage)]
            else:
                y_values = list(modification_freq)

            y = [-v for v in y_values] if reverse else y_values

            hover_lines = [
                f'<b>{position_label}:</b> ' + '%{x:d}<br>',
                '<b>Type:</b> %{customdata[0]}<br>',
                '<b>Modification Frequency:</b> %{customdata[1]:.2f}%<br>',
                f'<b>{coverage_label}:</b> ' + '%{customdata[2]}',
            ]
            customdata_cols = [
                [ModkitBedMethyl.MODIFICATION_COLORS.get(m)[0] for m in modified_base_code],
                modification_freq,
                coverage,
            ]

            if show_strand:
                strand = sub["Strand"].to_list()
                hover_lines.append('<br><b>Strand:</b> %{customdata[3]}')
                customdata_cols.append(strand)

            hovertemplate = "".join(hover_lines) + '<extra></extra>'

            self.fig.add_trace(go.Bar(
                x=x,
                y=y,
                marker=dict(color=bar_colors, line=dict(width=0)),
                width=1,
                showlegend=False,
                hovertemplate=hovertemplate,
                customdata=list(zip(*customdata_cols)),
            ), row=row, col=1)

    def _draw_fasta_track(self) -> None:
        start = self.modview.start
        end = self.modview.end
        span = abs(end - start)
        sequence = self.modview.sequence
        sequence_row = self._sequence_row

        if span <= View.WINDOW_SIZE:
            window_sequence = sequence  # already the fetched window; 0-indexed, len == end - start
            x = list(range(start + 1, end + 1))  # BED 0-based -> 1-based (IGV-style) display
            string = list(window_sequence)
            color = [View.NUCLEOTIDE_COLORS[i] for i in window_sequence]

            self.fig.add_trace(go.Scatter(
                x=x, y=[0] * len(x),
                mode="text", text=string,
                textfont=dict(
                    family="monospace",
                    size=11,
                    color=color
                ),
                showlegend=False, name="__sequence__"
            ), row=sequence_row, col=1)
        else:
            midpoint = start + 1 + span / 2
            self.fig.add_trace(go.Scatter(
                x=[midpoint], y=[0],
                mode="text",
                text=["Sequence hidden (window too large)"],
                textfont=dict(size=12, color="gray"),
                showlegend=False, name="__sequence__",
            ), row=sequence_row, col=1)

        self.fig.update_xaxes(
            minallowed=self.modview.start + 1,
            maxallowed=self.modview.end,
        )

        self.fig.update_yaxes(
            range=[-1, 1], fixedrange=True,
            visible=False,
            row=sequence_row, col=1
        )

    def _build_condition_colors(self) -> dict:
        condition_colors = {}
        color_index = 0
        for f in self.mapped:
            if f.condition not in condition_colors:
                condition_colors[f.condition] = (
                    View.CONDITION_COLORS[color_index % len(View.CONDITION_COLORS)]
                )
                color_index += 1
        return condition_colors

    def _apply_layout(self) -> None:
        self.fig.update_layout(
            height=self._compute_total_height(),
            margin=dict(t=40, r=80, b=40, l=120),
            plot_bgcolor="white",
            paper_bgcolor=self.BACKGROUND_COLOR,
            modebar_remove=["select", "autoscale", "lasso2d", "resetScale2d", "toImage"],
            barmode="overlay"
        )

    def _n_files(self) -> int:
        return len(self.mapped)