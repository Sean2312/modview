import polars as pl
import plotly.graph_objects as go
from abc import ABC, abstractmethod

from pathlib import Path
from typing import Optional
from modview.core.models import Region
from modview.readers.base_reader import BaseReader
from modview.readers.bed_reader import BedReader
from modview.analysis.filters import BedFilter
from modview.reference.gencode_genome import GencodeGenomeReference
from modview.readers.fasta_reader_genome import FastaReaderGenome
from modview.mappers.genomic_mapper import GenomicMapper
from modview.core.models import ModView
from modview.plotting.region_plot import RegionPlot
from modview.plotting.target_plot import TargetPlot 
from modview.plotting.target_plot_bam_new import TargetPlotBam
import re
from modview.readers.bam_reader import BamReader
from modview.readers.bed_reader import BedReader
from modview.core.models import BedFile, BamFile
from modview.plotting.region_plot_bam import RegionPlotBam

class BasePipeline(ABC): 
    def __init__(self):
        self.samples = {}
        self._reference: Optional[GencodeGenomeReference] = None
        self._fasta: Optional[FastaReaderGenome] = None
        self._region: Optional[Region] = None
        self._sequence: Optional[str] = None
        self._mapped = None
        self._modview: Optional[ModView] = None
    
    @abstractmethod
    def load_files(self, files_by_condition, **kwargs) -> "BasePipeline": ...

    @abstractmethod
    def filter(self, **kwargs) -> "BasePipeline": ...

    def _post_set_target(self) -> None:
        pass # BamPipeline overrides this for post-processing

    def load_reference(
            self,
            path: str | Path,
            sep="\t"
    ) -> "BasePipeline":
        #TODO: Change to GencodeReference if genome and transcriptome loading are identical
        self._reference = GencodeGenomeReference(path, sep)
        return self
    
    def load_fasta(
            self,
            path: str | Path
    ) -> "BasePipeline":
        #TODO: Change to FastaReader if genome and transcriptome loading is identical
        self._fasta = FastaReaderGenome(path) 
        return self
    
    def set_target(
            self,
            gene_name: str = None,
            transcript_id: str = None,
            genomic_position: tuple[str, int, int] = None
    ) -> "BasePipeline":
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
        print(self._region)
        self._sequence = self._fasta.fetch(self._region)
        self._fasta.close()
        self._post_set_target()
        self._filter_samples_by_region()
        return self
    
    def visualize(self) -> go.Figure:
        self._map()
        self._build()

        sample = next(iter(self.samples.values()))
        if isinstance(sample, BedFile):
            if self._region.strand is None:
                plot = RegionPlot(modview=self._modview, mapped=self._mapped)
                fig = plot.draw()
                return fig
            else:
                plot = TargetPlot(modview=self._modview, mapped=self._mapped)
                fig = plot.draw()
                return fig
        if isinstance(sample, BamFile):
            if self._region.strand is None:
                plot = RegionPlotBam(modview=self._modview, mapped=self._mapped)
                fig = plot.draw()
                return fig
            else: 
                plot = TargetPlotBam(modview=self._modview, mapped=self._mapped)
                fig = plot.draw()
                return fig
    
    def _map(self) -> "BasePipeline": 
        if self._region is None: 
            raise ValueError("No target set")
        self._mapped = GenomicMapper().map(self.samples, self._reference)
        return self
    
    def _build(self) -> "BasePipeline":
        if self._mapped is None: 
            raise ValueError("Data not mapped")
        exons = self._reference.extract_exons()

        self._modview = ModView(
            name=self._region.name,
            chromosome=self._region.chromosome,
            start=self._region.start,
            end=self._region.end,
            strand=self._region.strand,
            exons=exons,
            sequence=self._sequence
        )
        return self
    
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
    
