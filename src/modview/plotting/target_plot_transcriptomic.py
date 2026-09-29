import plotly.graph_objects as go
from modview.plotting.target_plot_genomic import TargetPlotGenomicBed


class TargetPlotTranscriptomicBed(TargetPlotGenomicBed):

    def _draw_target_tracks(self) -> None:
        transcript_len = len(self.modview.sequence)

        # draw backbone across full transcript
        self.fig.add_shape(
            type="rect",
            x0=1, x1=transcript_len,  # 0-based -> 1-based (IGV-style) display
            y0=-1, y1=1,
            fillcolor=self.TARGET_COLOR,
            line=dict(width=0),
            row=self._target_row, col=1
        )

        # project exons into transcript-local coordinates
        # exons are sorted by genomic start in extract_exons(); on minus strand
        # the first exon in transcript order is the last genomic exon, so we
        # reverse for minus strand
        exons = self.modview.exons
        if exons and exons[0].strand == "-":
            exons = list(reversed(exons))

        offset = 0
        for exon in exons:
            exon_len = exon.end - exon.start
            self.fig.add_shape(
                type="rect",
                x0=offset + 1, x1=offset + exon_len,  # same
                y0=-2, y1=2,
                fillcolor=self.EXON_COLOR,
                line=dict(width=0),
                row=self._target_row, col=1
            )
            offset += exon_len

    def _draw_modification_tracks(self) -> None:
        for i, bedfile in enumerate(self.mapped):
            row = i + 1
            self._draw_ranked_bars(
                df=bedfile.dataframe,
                row=row,
                reverse=False,
                adjusted=False,
                show_strand=False,  # transcript-local coords: strand is not meaningful here
                coverage_label="Coverage",
                position_label="Transcript Position",
            )

    def _style_axes(self):
        """Override to use transcript-local x-range"""
        condition_colors = self._build_condition_colors()
        transcript_len = len(self.modview.sequence)

        self.fig.update_xaxes(
            range=[1, transcript_len],
            minallowed=1,
            maxallowed=transcript_len,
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
                minallowed=1,
                maxallowed=transcript_len,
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


class TargetPlotTranscriptomicBam(TargetPlotTranscriptomicBed):

    def _draw_modification_tracks(self) -> None:
        for i, bamfile in enumerate(self.mapped):
            row = i + 1
            self._draw_ranked_bars(
                df=bamfile.dataframe,
                row=row,
                reverse=False,
                adjusted=True,
                show_strand=False,  # transcript-local coords: strand is not meaningful here
                coverage_label="N_Valid_Coverage",
                position_label="Transcript Position",
            )
            self._draw_coverage_track(bamfile, row=row)

    def _draw_coverage_track(self, bamfile, row: int, reverse: bool = False) -> None:
        start = self.modview.start
        end = self.modview.end
        coverage_x = list(range(start + 1, end + 1))  # 0-based -> 1-based (IGV-style) display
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

    def _style_axes(self):
        """Override to scale to coverage"""
        condition_colors = self._build_condition_colors()
        transcript_len = len(self.modview.sequence)

        self.fig.update_xaxes(
            range=[1, transcript_len],
            minallowed=1,
            maxallowed=transcript_len,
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
                minallowed=1,
                maxallowed=transcript_len,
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