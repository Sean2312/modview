from dataclasses import dataclass 
from typing import Optional
import polars as pl

@dataclass
class BedFile:
    """Represents a single .bed file with RNA modification data"""
    name: str
    condition: Optional[str] = None
    modification: Optional[str] = None
    dataframe: Optional[pl.DataFrame] = None 

    def validate(self) -> bool:
        if self.dataframe is None: 
            raise ValueError(f"Sample {self.name} has no dataframe") 
        if self.dataframe.is_empty():
            raise ValueError(f"Sample {self.name} has an empty dataframe")
        return True
    
@dataclass
class FilterConfig:
    """Configuration for filtering RNA modification data"""
    min_coverage: int = 20
    min_modification_frequency: float = 10.0

    def __post_init__(self):
        if not 0 <= self.min_modification_frequency <= 100:
            raise ValueError("Modification frequency must be between 0 and 100")
        if self.min_coverage < 0: 
            raise ValueError("Coverage must be non-negative")

@dataclass
class ModView:
    """Instance for visualizing data""" 
    chromosome: str
    gene_name: str
    gene_start: int
    gene_end: int
    exons: list[tuple[int, int]]
    bedfiles: Optional[list[BedFile]] = None
    fasta: Optional[str] = None  