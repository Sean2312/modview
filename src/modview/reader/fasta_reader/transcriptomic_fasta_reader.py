import pysam
from dataclasses import dataclass
from pathlib import Path
from typing import Optional
from modview.core.models import Region

@dataclass
class TranscriptomicFastaReader:

    def __init__(self, path: Path | str):
        self.path = Path(path)
        self._fasta: Optional[pysam.FastaFile] = None
        self._transcript_index: dict = {}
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
            self._transcript_index = {
                ref.split("|")[0]: ref
                for ref in self._fasta.references
            }
            print(f"Loaded FASTA: {self.path.name}")
        except Exception as e: 
            raise ValueError(f"Error loading FASTA {self.path}: {e}")
    
    def fetch(self, region: Region) -> str:
        if self._fasta is None:
            raise ValueError("No FASTA file loaded")
        
        transcript_id = region.name
        full_header = self._transcript_index.get(transcript_id)

        if full_header is None:
            raise ValueError(f"Trancript {transcript_id} not found in FASTA")
        
        try: 
            seq = self._fasta.fetch(full_header)
            print(
                f"Fetched seuence {transcript_id}"
                f"(length: {len(seq)})"
            )
            return seq
        except Exception as e:
            raise ValueError(f"Error fetching FASTA sequence: {e}")
    
    def close(self) -> None:
        if self._fasta.is_open():
            self._fasta.close()