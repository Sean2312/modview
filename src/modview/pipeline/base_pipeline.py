import plotly.graph_objects as go
from abc import ABC, abstractmethod
from typing import Optional
from pathlib import Path

from modview.core.models import ModView, Region
from modview.reader.gtf_reader.gencode_gtf_reader import GencodeGTFReader
from modview.reader.fasta_reader.genomic_fasta_reader import GenomicFastaReader
from modview.reader.fasta_reader.transcriptomic_fasta_reader import TranscriptomicFastaReader

class BasePipeline(ABC):
    def __init__(self):
        self.samples = {}
        self._reference: Optional[GencodeGTFReader] = None
        self._fasta: Optional[GenomicFastaReader | TranscriptomicFastaReader] = None
        self._region: Optional[Region] = None
        self._sequence: Optional[str] = None
        self._mapped = None
        self._modview: Optional[ModView] = None
    
    @property
    def modview(self):
        return self._modview
    
    @property
    def mapped(self):
        return self._mapped
    
    @abstractmethod
    def load_files(self, files_by_condition, **kwargs) -> "BasePipeline": ...

    @abstractmethod
    def filter(self, **kwargs) -> "BasePipeline": ...

    @abstractmethod
    def load_fasta(self, path) -> "BasePipeline": ...

    @abstractmethod
    def _filter_samples_by_region(self) -> None: ...

    @abstractmethod
    def _map(self) -> "BasePipeline": ...

    @abstractmethod
    def _get_plot(self): ...

    def _post_set_target(self) -> None:
        pass

    def load_reference(self, path: str | Path, sep="\t") -> "BasePipeline":
        self._reference = GencodeGTFReader(path, sep)
        return self
    
    def visualize(self) -> go.Figure:
        self._map()
        self._build()
        return self._get_plot().draw()
    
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