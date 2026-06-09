import plotly.graph_objects as go

from abc import ABC, abstractmethod
from typing import Optional
from modview.core.models import ModView, BedFile, Exon
from modview.config.view import View

class BasePlot(ABC):
    TARGET_COLOR = "#2C3E50"
    EXON_COLOR = "#007FFF"
    #BACKGROUND_COLOR = "rgba(0, 0, 0, 0.02)"
    BACKGROUND_COLOR = "#f7f8fa"
    VERTICAL_SPACING = 0.03
    TARGET_ROW_HEIGHT = 0.02
    SEQUENCE_ROW_HEIGHT = 0.06

    def __init__(self, modview: ModView, mapped: list[BedFile]):
        self.modview = modview
        self.mapped = mapped
        self.fig: Optional[go.Figure] = None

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
            x0=self.modview.start,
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
                x0=exon.start,
                x1=exon.end,
                y0=-2, y1=2,
                fillcolor=self.EXON_COLOR,
                line=dict(width=0),
                row=row, col=1
            )
    
    def _draw_fasta_track(self) -> None:
        start = self.modview.start
        end = self.modview.end
        range = abs(end - start)
        sequence = self.modview.sequence
        n = len(self.mapped)
        sequence_row = n + 1

        if range <= View.WINDOW_SIZE:
            window_sequence = sequence[start:end]
            x = list(range(start, end))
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
            self.fig.add_trace(go.Scatter(
                x=[range / 2], y=[0],
                mode="text", 
                text=["Sequence hidden (window too large)"],
                textfont=dict(size=12, color="gray"),
                showlegend=False, name="__sequence__",
            ), row=sequence_row, col=1)
        
        self.fig.update_xaxes(
            minallowed=self.modview.start,
            maxallowed=self.modview.end,
        )

        self.fig.update_yaxes(
            range=[-1, 1], fixedrange=True,
            visible=False,
            row=sequence_row, col=1
        )

    def _apply_layout(self) -> None:
        n = self._n_files()
        height = max(600, n * 200 + 150)

        self.fig.update_layout(
            height=height,
            margin=dict(t=40, r=80, b=40, l=120),
            plot_bgcolor="white",
            paper_bgcolor=self.BACKGROUND_COLOR,
            modebar_remove=["select", "autoscale", "lasso2d", "resetScale2d", "toImage"],
            barmode="overlay" #! This is neede for multiple modification display
        )

    def _n_files(self) -> int:
        return len(self.mapped)

    