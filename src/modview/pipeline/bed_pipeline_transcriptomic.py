import polars as pl
from pathlib import Path

from modview.reader.bed_reader import BedReader
from modview.filter.bed_filter import BedFilter
from modview.pipeline.base_pipeline import BasePipeline
from modview.mapper.transcriptomic_mapper import TranscriptomicMapper
from modview.reader.fasta_reader.transcriptomic_fasta_reader import TranscriptomicFastaReader
from modview.plotting.target_plot_transcriptomic import TargetPlotTranscriptomicBed


class BedPipelineTranscriptomic(BasePipeline):

    def load_files(self, files_by_condition: dict[str, list[str | Path]]) -> "BedPipelineTranscriptomic":
        self.samples = BedReader().load(files_by_condition)
        self._build_contig_indices()
        return self

    def filter(
        self,
        min_coverage: int = None,
        min_modification_frequency: float = None
    ) -> "BedPipelineTranscriptomic":
        if not self.samples:
            raise ValueError("No samples loaded into pipeline")
        self.samples = BedFilter(min_coverage, min_modification_frequency).apply(self.samples)
        return self

    def load_fasta(self, path: str | Path) -> "BedPipelineTranscriptomic":
        self._fasta = TranscriptomicFastaReader(path)
        return self

    def set_target(self, transcript_id: str = None) -> "BedPipelineTranscriptomic":
        if self._reference is None:
            raise ValueError("No reference loaded")
        if self._fasta is None:
            raise ValueError("No FASTA loaded")
        if transcript_id is None:
            raise ValueError("Transcriptomic pipelines require a transcript_id")

        self._reference.filter_by_transcript(transcript_id)
        self._region = self._reference.extract_region()  # genomic coords initially

        self._sequence = self._fasta.fetch(self._region)
        self._fasta.close()

        # override with transcript-local coordinates, same as BamPipelineTranscriptomic
        self._region.start = 0
        self._region.end = len(self._sequence)

        self._post_set_target()
        self._filter_samples_by_region()
        return self

    def _post_set_target(self) -> None:
        pass  # calls already exist in the file; nothing to compute

    def _filter_samples_by_region(self) -> None:
        transcript_id = self._region.name

        for sample in self.samples.values():
            df = sample.dataframe
            full_contig = sample.contig_index.get(transcript_id)

            if full_contig is None:
                # no matching contig for this transcript in this sample;
                # leave as an empty frame so TranscriptomicMapper's existing
                # "No data found for sample X" handling picks it up gracefully
                sample.dataframe = df.filter(pl.lit(False))
                continue

            sample.dataframe = df.filter(
                (pl.col("Chromosome") == full_contig) &
                (pl.col("Start") >= self._region.start) &
                (pl.col("End") <= self._region.end)
            )

    def _map(self) -> "BedPipelineTranscriptomic":
        if self._region is None:
            raise ValueError("No target set")
        self._mapped = TranscriptomicMapper().map(self.samples, self._reference)
        return self

    def _build_contig_indices(self) -> None:
        """Build transcript_id -> full pipe-delimited contig header per sample,
        by inspecting the distinct Chromosome values already present in each file."""
        for sample in self.samples.values():
            df = sample.dataframe
            if hasattr(df, "collect"):
                contigs = df.select("Chromosome").unique().collect()["Chromosome"].to_list()
            else:
                contigs = df["Chromosome"].unique().to_list()
            sample.contig_index = {c.split("|")[0]: c for c in contigs}

    def _get_plot(self):
        return TargetPlotTranscriptomicBed(self._modview, self._mapped)