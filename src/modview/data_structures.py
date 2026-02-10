import polars as pl 
from typing import Optional
from dataclasses import dataclass

@dataclass
class BedFile:
    """Represents a single bedMethyl file with RNA modification data"""
    name: str
    dataframe: pl.DataFrame
    condition: Optional[str] = None

    def validate(self) -> bool:
        if self.dataframe is None:
            raise ValueError(f"Sample {self.name} has not dataframe")
        if self.dataframe.is_empty():
            raise ValueError(f"Sample {self.name} has an empty dataframe")
        return True

@dataclass
class FilterConfig:
    """Configuration for filtering bedMethyl files"""
    min_coverage: int
    min_modification_frequency: float

@dataclass
class ModView:
    """Instance for visualizing data"""
    chromosome: str
    gene_name: str
    gene_start: int
    gene_end: int
    strand: Optional[str]
    exons: Optional[list[tuple[int, int]]]
    exons_forward: Optional[list[tuple[int, int]]]
    exons_reverse: Optional[list[tuple[int, int]]]
    sequence: Optional[str]
    bed_files: Optional[list[BedFile]] = None