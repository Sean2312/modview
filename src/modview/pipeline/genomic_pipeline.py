from pathlib import Path
from typing import Optional
import polars as pl
import plotly.graph_objects as go

from modview.REFACTORING.core.models import Region
from modview.REFACTORING.core.base_reader import BaseReader
from modview.REFACTORING.readers.bed_reader import BedReader
from modview.REFACTORING.analysis.filters import BedFilter
from modview.REFACTORING.reference.gencode_genome import GencodeGenomeReference
from modview.REFACTORING.readers.fasta_reader_genome import FastaReaderGenome
from modview.REFACTORING.mappers.genomic_mapper import GenomicMapper
from modview.REFACTORING.core.models import ModView
from modview.REFACTORING.plotting.region_plot import RegionPlot
from modview.REFACTORING.plotting.target_plot import TargetPlot 

class GenomicPipeline: 
    def __init__(self):
        self.samples = {}
        self._reference: Optional[GencodeGenomeReference] = None
        self._fasta: Optional[FastaReaderGenome] = None
        self._region: Optional[Region] = None
        self._sequence: Optional[str] = None
        self._mapped = None
        self._modview: Optional[ModView] = None

    def load_files(
                self,
                files_by_condition: dict[str, list[str | Path]],
                reader: BaseReader = None,
                sep: str = "\t"
    ) -> "GenomicPipeline":
        reader = reader or BedReader()
        self.samples = reader.load(files_by_condition, sep)
        return self
    
    def load_reference(
              self,
              path: str | Path,
              sep: str = "\t"
    ) -> "GenomicPipeline":
        self._reference = GencodeGenomeReference(path, sep)
        return self
    
    def load_fasta(
            self,
            path: str | Path,
    ) -> "GenomicPipeline":
        self._fasta = FastaReaderGenome(path)
        return self
    
    def filter(
            self,
            min_coverage: int = None,
            min_modification_frequency: float = None
    ) -> "GenomicPipeline":
        if not self.samples:
            raise ValueError("No samples loaded. Call load_files() first.")
        bed_filter = BedFilter(min_coverage, min_modification_frequency)
        self.samples = bed_filter.apply(self.samples)
        return self
    
    def set_target(
            self,
            gene_name: str = None,
            transcript_id: str = None,
            genomic_position: tuple[str, int, int] = None
    ) -> "GenomicPipeline":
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

        self._filter_samples_by_region()

        return self
    
    def _map(self) -> "GenomicPipeline": 
        if self._region is None: 
            raise ValueError("No target set")
        mapper = GenomicMapper()
        self._mapped = mapper.map(self.samples, self._reference)
        return self

    def _build(self) -> "GenomicPipeline":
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
    
    def visualize(self) -> go.Figure:
        self._map()
        self._build()

        if self._region.strand is None:
            plot = RegionPlot(modview=self._modview, mapped=self._mapped)
            fig = plot.draw()
            return fig
        else:
            plot = TargetPlot(modview=self._modview, mapped=self._mapped)
            fig = plot.draw()
            return fig


    def _filter_samples_by_region(self) -> None:
        region = self._region
        for bedfile in self.samples.values():
            if region.strand:
                bedfile.dataframe = bedfile.dataframe.filter(
                    (pl.col("Chromosome") == region.chromosome) &
                    (pl.col("Start") >= region.start) &
                    (pl.col("End") < region.end) &
                    (pl.col("Strand") == region.strand)
                )
            else:
                bedfile.dataframe = bedfile.dataframe.filter(
                    (pl.col("Chromosome") == region.chromosome) &
                    (pl.col("Start") >= region.start) &
                    (pl.col("End") < region.end)
                )


