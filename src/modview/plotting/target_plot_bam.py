import plotly.graph_objects as go
import polars as pl
from modview.plotting.base_plot import BasePlot
from modview.plotting.base_plot_bam import BasePlotBam
from plotly.subplots import make_subplots
#TODO: Create Bam config with modification colors 
from modview.config.bedmethyl import ModkitBedMethyl
from modview.config.view import View

class TargetPlotBam(BasePlotBam):

    def _init_subplots(self) -> go.Figure:
        n = self._n_files()
        total_rows = n + 2
        self._target_row = total_rows
        self._sequence_row = total_rows - 1   # ← set here so base class uses it

        remaining = 1.0 - (self.TARGET_ROW_HEIGHT + self.SEQUENCE_ROW_HEIGHT)
        track_height = remaining / n

        row_heights = [track_height] * n
        row_heights.extend([self.SEQUENCE_ROW_HEIGHT, self.TARGET_ROW_HEIGHT])

        specs = [[{"secondary_y": True}]] * n
        specs += [[{"secondary_y": False}], [{"secondary_y": False}]]

        return make_subplots(
            rows=total_rows, cols=1,
            shared_xaxes=True,
            row_heights=row_heights,
            vertical_spacing=self.VERTICAL_SPACING,
            specs=specs
        )

    def _draw_target_tracks(self) -> None:
        self._draw_target_body(row=self._target_row)
        self._draw_exons(exons=self.modview.exons, row=self._target_row)

    def _draw_modification_tracks(self) -> None:
        for i, bamfile in enumerate(self.mapped):
            row = i + 1

            df = bamfile.dataframe.sort("Percent_Modified", descending=True)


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
            ), row=row, col=1, secondary_y=False)

            # Dummy traces for legend
            seen = set()
            for mod_code in df["Modified_Base_Code"].unique().to_list():
                label, color = ModkitBedMethyl.MODIFICATION_COLORS.get(
                    mod_code, (str(mod_code), "gray")
                )
                if label not in seen:
                    seen.add(label)
                    self.fig.add_trace(go.Bar(
                        x=[], y=[],
                        name=label,
                        marker=dict(color=color),
                        showlegend=(i == 0),
                        legendgroup=label,
                    ), row=row, col=1)

            # Coverage on secondary y-axis
            coverage_x = list(range(self.modview.start, self.modview.end))
            self.fig.add_trace(go.Scatter(
                x=coverage_x,
                y=bamfile.coverage,
                mode="lines",
                line=dict(color="rgba(44, 62, 80, 0.6)", width=1.5, shape="hvh"),
                fill="tozeroy",
                fillcolor="rgba(44, 62, 80, 0.12)",
                showlegend=False,
                name=f"{bamfile.name} coverage",
                hovertemplate='<b>Coverage:</b> %{y:d}<extra></extra>',
            ), row=row, col=1, secondary_y=True)

    def _style_axes(self) -> None:
        condition_colors = {}
        color_index = 0
        for bamfile in self.mapped:
            if bamfile.condition not in condition_colors:
                condition_colors[bamfile.condition] = (
                    View.CONDITION_COLORS[color_index % len(View.CONDITION_COLORS)]
                )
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
                range=[0, 100],                        
                fixedrange=True,
                showgrid=True,
                gridwidth=1, gridcolor="rgba(128,128,128,0.15)",
                zeroline=True,
                zerolinewidth=1, zerolinecolor="rgba(128,128,128,0.3)",
                secondary_y=False,
                row=row, col=1
            )
            self.fig.update_yaxes(
                title_text="coverage",
                title_font=dict(size=10, color="rgba(44,62,80,0.6)"),
                tickfont=dict(size=9, color="rgba(44,62,80,0.5)"),
                showgrid=False,
                zeroline=True,
                zerolinecolor="rgba(44,62,80,0.2)",
                zerolinewidth=1,
                fixedrange=True,
                secondary_y=True,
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