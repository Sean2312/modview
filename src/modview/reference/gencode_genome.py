from pathlib import Path
import polars as pl
from modview.REFACTORING.config.gencode_reference import GencodeReference
from modview.REFACTORING.core.models import Region, Target, FilterMode, Exon
from typing import Optional

class GencodeGenomeReference:
    def __init__(self, path: Path | str, sep: str = "\t"):
        self.path = Path(path)
        self._validate(self.path)
        self.reference = self._load(sep)
        self._target: Optional[Target] = None

    def _validate(self, path: Path) -> None:
        if not path.is_file():
            raise ValueError(f"Reference file not found: {path}")
        if path.suffix.lower() not in [".gtf", ".gff"]:
            raise ValueError(f"Invalid format: {path.suffix}")
    
    def _load(self, sep: str) -> pl.LazyFrame:
        return pl.scan_csv(
            self.path,
            separator=sep,
            has_header=False,
            comment_prefix="#",
            new_columns=GencodeReference.INITIAL_COLS
        ).select(GencodeReference.REDUCED_COLS)
    
    def filter_by_gene(self, gene_name: str) -> "GencodeGenomeReference":
        self._target = Target(
            mode = FilterMode.GENE,
            gene_name=gene_name
        )
        
        self.reference = self.reference.filter(
            pl.col("Additional_Key_Value_Pairs").str.contains(f'gene_name "{gene_name}"')
        )
        return self
    
    def filter_by_transcript(self, transcript_id: str) -> "GencodeGenomeReference":
        self._target = Target(
            mode=FilterMode.TRANSCRIPT,
            transcript_id=transcript_id
        )
        
        self.reference = self.reference.filter(
            pl.col("Additional_Key_Value_Pairs").str.contains(f'transcript_id "{transcript_id}"')
        )
        return self
    
    def filter_by_position(self, chromosome: str, start: int, end: int) -> "GencodeGenomeReference":
        self._target = Target(
            mode=FilterMode.POSITION,
            chromosome=chromosome,
            start=start,
            end=end
        )
        
        self.reference = self.reference.filter(
            (pl.col("Chromosome") == chromosome) & 
            (pl.col("Start") >= start) & 
            (pl.col("End") <= end)
        )
        return self
    
    def extract_region(self) -> Region:
        if self._target is None: 
            raise ValueError("No target set")
        
        mode = self._target.mode

        if mode == FilterMode.POSITION:
            return Region(
                chromosome=self._target.chromosome,
                start=self._target.start,
                end=self._target.end,
                strand=None,
                name=self._target.to_string()
            )
        
        elif mode in (FilterMode.GENE, FilterMode.TRANSCRIPT):
            feature_type = mode.value
            row = (
                self.reference
                .filter(pl.col("Feature_Type") == feature_type)
                .select(["Chromosome", "Start", "End", "Strand"])
                .limit(1)
                .collect()
                .to_dicts()
            )
            if not row:
                raise ValueError(f"Target {feature_type} could not be found in reference")
            
            return Region(
                chromosome=row[0]["Chromosome"],
                start=row[0]["Start"],
                end=row[0]["End"],
                strand=row[0]["Strand"],
                name=self._target.gene_name if mode == FilterMode.GENE else self._target.transcript_id
            )
    
    def extract_exons(self) -> list[Exon]:
        rows = (
            self.reference
            .filter(pl.col("Feature_Type") == "exon")
            .select(["Start", "End", "Strand"])
            .unique()
            .collect()
        )
        
        if rows.is_empty():
            raise ValueError("No exons found in reference")
        
        exons = [
            Exon(
                start=int(row["Start"]),
                end=int(row["End"]),
                strand=str(row["Strand"])
            )
            for row in rows.iter_rows(named=True) # Dict style access
        ]
        exons.sort(key=lambda exon: exon.start)
        return exons

