import polars as pl
from dataclasses import dataclass
from modview.core.models import BedFile, BamFile
from modview.reader.gtf_reader.gencode_gtf_reader import GencodeGTFReader

@dataclass
class GenomicMapper:
    
    def map(
        self,
        samples: dict[str, BedFile | BamFile], 
        reference: GencodeGTFReader
    ) -> list[BedFile | BamFile]:
        mapped_files = []
        for name, bedfile in samples.items():
            try:
                mapped = (
                    bedfile.dataframe.lazy()
                    .join_where(
                        reference.reference,
                        [
                            pl.col("Chromosome") == pl.col("Chromosome_right"),
                            # Start is BED 0-based, Start_right is raw GTF 1-based;
                            # compare via End (numerically == 1-based position) to avoid
                            # dropping the first base of the feature.
                            pl.col("End") >= pl.col("Start_right"),
                            pl.col("End") <= pl.col("End_right")
                        ]
                    )
                    .unique(subset=["Chromosome", "Start", "End", "Modified_Base_Code"])
                    .collect()
                )

                if mapped.is_empty():
                    print(f"No annotations found for sample '{name}'")
                    continue

                bedfile.dataframe = mapped
                mapped_files.append(bedfile)
                print(f"Annotated sample: {name} ({len(mapped)} positions)")
            
            except Exception as e:
                print(f"Error annotating {name}: {e}")
                continue
        
        if not mapped_files:
            raise ValueError("No sample successfully mapped to target")

        return mapped_files