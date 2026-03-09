from dataclasses import dataclass
from pathlib import Path
from typing import Optional
from modview.REFACTORING.core.models import Region, Target, FilterMode
import pysam

@dataclass
class FastaReaderGenome:

    def __init__(self, path: Path | str):
        self.path = Path(path)
        self._fasta: Optional[pysam.FastaFile] = None
        self._validate()
        self._load()
    
    def _validate(self) -> None:
        if not self.path.exists():
            raise ValueError(f"FASTA file not found: {self.path}")
        if not self.path.is_file():
            raise ValueError(f"Path is not a file: {self.path}")
        if self.path.suffix not in [".fa"]:
            raise ValueError(f"Invalid FASTA format: {self.path.suffix}")
        
    def _load(self) -> None:
        fai_path = Path(str(self.path) + ".fai")
        if not fai_path.exists():
            print(f"Index not found, creating .fai for {self.path.name}...")

        try:
            self._fasta = pysam.FastaFile(str(self.path))
            print(f"Loaded FASTA: {self.path.name}")
        except Exception as e: 
            raise ValueError(f"Error loading FASTA {self.path}: {e}")
    
    def fetch(self, region: Region) -> str:
        if self._fasta is None:
            raise ValueError("No FASTA file loaded")
        if region.chromosome not in self._fasta.references:
            raise ValueError(f"{region.chromosome} not found in FASTA")
        
        chrom_length = self._fasta.get_reference_length(region.chromosome)
        if region.start < 0 or region.end < 0: 
            raise ValueError(f"Coordinates must be non negative")
        if region.start >= region.end:
            raise ValueError(f"Start ({region.start}) must be less than end ({region.end})")
        if region.end > chrom_length:
            raise ValueError(f"End ({region.end}) exceeds chromosome length: ({chrom_length})")
        
        try:
            seq = self._fasta.fetch(region.chromosome, region.start, region.end)
            print(f"Fetched sequence {region.chromosome}:{region.start}-{region.end} "
                  f"(length: {len(seq)})")
            return seq
        except Exception as e: 
            raise ValueError(f"Error fetching FASTA sequence: {e}")
    
    def close(self):
        if self._fasta.is_open():
            self._fasta.close()
        