import polars as pl
from pathlib import Path
from modview.filter.bed_filter import BedFilter
from modview.reader.bed_reader import BedReader
from modview.pipeline.base_pipeline import BasePipeline
from modview.mapper.genomic_mapper import GenomicMapper
from modview.plotting.region_plot_genomic import RegionPlotGenomicBed
from modview.plotting.target_plot_genomic import TargetPlotGenomicBed
from modview.reader.fasta_reader.genomic_fasta_reader import GenomicFastaReader

class BedPipelineGenomic(BasePipeline):

    def load_files(
        self,
        files_by_condition: dict[str, list[str | Path]],
    ) -> "BedPipelineGenomic":
        self.samples = BedReader().load(files_by_condition)
        return self
    
    def filter(
        self,
        min_coverage: int = None,
        min_modification_frequency: float = None
    ) -> "BedPipelineGenomic":
        if not self.samples:
            raise ValueError("No samples loaded into pipeline")
        self.samples = (
            BedFilter(min_coverage, min_modification_frequency)
            .apply(self.samples)
        )
        return self
    
    def load_fasta(self, path: str | Path) -> "BedPipelineGenomic":
        self._fasta = GenomicFastaReader(path)
        return self
    
    def set_target(
            self,
            gene_name: str = None,
            transcript_id: str = None,
            genomic_position: tuple[str, int, int] = None
    ) -> "BedPipelineGenomic":
        if self._reference is None:
            raise ValueError(f"No reference loaded")
        if self._fasta is None:
            raise ValueError("No FASTA loaded")
        
        if gene_name:
            self._reference.filter_by_gene(gene_name)
        elif transcript_id:
            self._reference.filter_by_transcript(transcript_id)
        elif genomic_position:
            chrom, start, end = genomic_position
            chrom = "chr" + chrom if not chrom.startswith("chr") else chrom
            self._reference.filter_by_position(chrom, start, end)
        else:
            raise ValueError("Provide one of: gene_name, transcript_id, genomic_position")
        
        self._region = self._reference.extract_region()
        self._sequence = self._fasta.fetch(self._region)
        self._fasta.close()
        self._post_set_target()
        self._filter_samples_by_region()
        return self
    
    def _post_set_target(self) -> None:
        pass # No post processing needed for .bed

    def _filter_samples_by_region(self) -> None:
        region = self._region
        for sample in self.samples.values():
            if region.strand:
                sample.dataframe = sample.dataframe.filter(
                    (pl.col("Chromosome") == region.chromosome) &
                    (pl.col("Start") >= region.start) &
                    (pl.col("End") < region.end) &
                    (pl.col("Strand") == region.strand)
                )
            else: 
                sample.dataframe = sample.dataframe.filter(
                    (pl.col("Chromosome") == region.chromosome) &
                    (pl.col("Start") >= region.start) &
                    (pl.col("End") < region.end)  
                )
    
    def _map(self) -> "BedPipelineGenomic":
        if self._region is None: 
            raise ValueError("No target set")
        self._mapped = GenomicMapper().map(self.samples, self._reference)
        return self

    def _get_plot(self):
        if self._region.strand is None:
            return RegionPlotGenomicBed(self._modview, self._mapped)
        return TargetPlotGenomicBed(self._modview, self._mapped)