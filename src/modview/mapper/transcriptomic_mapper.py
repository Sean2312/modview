import polars as pl 
from dataclasses import dataclass
from modview.core.models import BedFile, BamFile
from modview.reader.gtf_reader.gencode_gtf_reader import GencodeGTFReader

@dataclass
class TranscriptomicMapper:

    def map(
        self,
        samples: dict[str, BedFile | BamFile],
        reference: GencodeGTFReader
    ) -> list[BedFile | BamFile]:
        mapped_files = []

        for name, file in samples.items():
            try:
                df = file.dataframe
                if hasattr(df, "collect"):
                    df = df.collect()

                if df.is_empty():
                    print(f"No data found for sample '{name}'")
                    continue

                file.dataframe = df
                mapped_files.append(file)
                print(f"Mapped sample: {name} ({len(df)} positions)")

            except Exception as e:
                print(f"Error mapping {name}: {e}")
                continue

        if not mapped_files:
            raise ValueError("No sample successfully mapped to target")

        return mapped_files