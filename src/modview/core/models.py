import pysam
import polars as pl
from enum import Enum
from pathlib import Path
from typing import Optional
from dataclasses import dataclass

@dataclass
class BedFile:
    name: str
    dataframe: pl.DataFrame
    condition: Optional[str] = None

    def validate(self) -> bool:
        if self.dataframe is None:
            raise ValueError(f"Sample {self.name} has no dataframe")
        if self.dataframe.is_empty():
            raise ValueError(f"Sample {self.name} has an empty dataframe")
        
@dataclass
class BamFile: 
    name: str
    file: Path 
    bam: pysam.AlignmentFile
    condition: str = None
    all_reads: list = None
    reads: list = None
    dataframe: pl.DataFrame = None
    coverage: list[int] = None
    transcript_index: dict = None
    full_contig: str = None
                    
@dataclass
class Exon: 
    start: int 
    end: int 
    strand: str

@dataclass
class ModView: 
    name: str
    chromosome: str
    start: int 
    end: int 
    strand: Optional[str]
    exons: Optional[list[Exon]]
    sequence: Optional[str]   

class FilterMode(Enum):
    GENE = "gene"
    TRANSCRIPT = "transcript"
    POSITION = "position"

@dataclass
class Target:
    mode: FilterMode
    gene_name: Optional[str] = None
    transcript_id: Optional[str] = None
    chromosome: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None

    def to_string(self) -> str:
        return f"{self.chromosome}:{self.start}-{self.end}"

@dataclass
class Region:
    chromosome: str
    start: int
    end: int 
    strand: Optional[str] = None
    name: Optional[str] = None