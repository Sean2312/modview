from typing import Optional
from pathlib import Path
import polars as pl

from modview.data_structures import BedFile, FilterConfig, ModView
from modview.config import ModkitConfig, GencodeConfig
from modview.helper import _select_essential_columns, _initialize_modview


class ModPipeline:
    """Main pipeline for loading and processing RNA modification data"""

    def __init__(self):
        self.samples: dict[str, BedFile] = {}
        self.reference: Optional[pl.DataFrame] = None
        self.config: FilterConfig = FilterConfig() 
        self.filter_mode: Optional[str] = None

    def load_bed_files(
            self,
            files_by_condition: dict[str, list[str | Path]],
            sep: str = "\t",
        ) -> "ModPipeline":
        """
        Load .bed files grouped by experimental conditions (lazy evaluation)

        Args: 
            files_by_condition: Dict mapping condition names to lists of file paths
            sep: Column seperator in .bed files (default: tab)
        
        Returns:
            self: For method chaining

        Raises:
            ValueError: If no files provided or all files fail to load
            TypeError: If paths not provided as list/tuple
        """        

        if not files_by_condition:
            raise ValueError("No files provided. Expected non-empty dictionary.")
        
        bedfile_objects = {}
        failed_files = []

        for condition, paths in files_by_condition.items():
            if not isinstance(paths, (list, tuple)):
                raise TypeError(
                    f"Expected list of paths for condition '{condition}', "
                    f"got {type(paths).__name__}"
                )

            for path in paths: 
                result = self._load_single_bed_file(path, condition, sep)

                if result["success"]:
                    bedfile_objects[result["name"]] = result["bedfile"]
                else: 
                    failed_files.append((path, result["error"]))
        
        self._handle_load_results(bedfile_objects, failed_files, files_by_condition)
        self.samples = bedfile_objects

        return self
    
    def _load_single_bed_file(
            self,
            path: Path | str,
            condition: str,
            sep: str
    ) -> dict:
        """Load a single .bed file with error handling."""
        path = Path(path)

        if not path.exists():
            return {"success": False, "error": "File does not exist"}
        if not path.is_file():
            return {"success": False, "error": "Path is not a file"}
        if path.suffix.lower() != ".bed":
            return {"success": False, "error": f"Invalid extension: {path.suffix}"}
        
        try:
            df = pl.scan_csv(
                path,
                separator=sep,
                has_header=False,
                comment_prefix="#",
                new_columns=ModkitConfig.MODKIT_COLS
            ).select(ModkitConfig.ESSENTIAL_COLS)

            bedfile = BedFile(
                name=path.stem,
                condition=condition,
                dataframe=df
            )

            print(f"Loaded: {path.name} (condition: {condition})")

            return {
                "success": True,
                "name": path.name,
                "bedfile": bedfile
            }
        
        except pl.exceptions.PolarsError as e:
            return {"success": False, "error": f"Polars error: {str(e)}"}
        except Exception as e:
            return {"success": False, "error": f"Unexpected error {str(e)}"}
        
    def apply_filter_config(self, config: Optional[FilterConfig] = None) -> None:
        """
        Applies Filterconfig to lazily loaded BedFile dataframes.
        Default values of FilterConfig are: 
            - min_coverage = 20,
            - min_modification_frequency = 10.0
 
        :param config:
            FilterConfig containing min_coverage and min_modification_frequency.
        :side effect:
            Assigns filtered dataframe to BedFile.dataframe
        """

        if not self.samples:
            raise ValueError("No samples are loaded into the pipeline")
        if config:
            self.config = config

        for _, bedfile in self.samples.items():
            bedfile.dataframe = bedfile.dataframe.collect()
            bedfile.validate()

            total_count = len(bedfile.dataframe)

            bedfile.dataframe = bedfile.dataframe.filter(
                (pl.col("Score") >= self.config.min_coverage) &
                (pl.col("Percent_Modified") >= self.config.min_modification_frequency)   
            )
            bedfile.validate()

            count_filtered = len(bedfile.dataframe)
            count_removed = total_count - count_filtered
            removal_percentage = (count_removed / total_count * 100) if total_count > 0 else 0

            print(f"Successfully filtered: {bedfile.name}: {total_count} -> {count_filtered} positions ({removal_percentage:.1f}% removed)")
        
        return self

    def load_reference(self, gencode_path: Path, sep: str = "\t") -> None:
        """
        Lazily loads GENCODE reference and renames columns according to GENCODE conventions.

        :param gencode_path:
            Path to the reference .gtf or .gff file.
        :param sep:
            Separator used when reading the .gtf/.gff file. Default is tab.
        :side effect:
            Populates 'self.reference' with a polars LazyFrame of the gencode_path.
        """
    
        if not gencode_path:
            raise ValueError("No reference file provided")
        path = Path(gencode_path)

        if not path.is_file():
            raise ValueError(f"{path} is not a file")
        if path.suffix not in [".gtf", ".gff"]:
            raise ValueError(f"{path}: {path.suffix} is not a valid file format")
        # Size in bytes
        if path.stat().st_size == 0:
            raise ValueError(f"{path} is empty")

        GENCODE_COLUMNS = [
            "Chromosome", "Annotation_Source", "Feature_Type",
            "Start", "End", "Score(not used)", "Strand",
            "Genomic_Phase", "Additional_Key_Value_Pairs"
        ]

        try: 
            self.reference = pl.scan_csv(
                path,
                separator=sep,
                has_header=False,
                comment_prefix="#",
                new_columns=GENCODE_COLUMNS
            )

            print(f"Succesfully loaded: {path}")
            return self
        
        except Exception as e:
            raise ValueError(f"Error loading: {path}: {e}")
        
    def filter_reference(self, gene_name: Optional[str] = None, transcript_id: Optional[str] = None) -> None:
        """
        Lazily filters the reference for a specific gene_name or transcript_id. 

        :param gene_name:
            Name of the gene to filter the reference by.
        :param transcript_id:
            ID of the transcript to filter the refenrence by.
        :side effect: 
            Populates 'self.reference' with the lazily filtered reference.
        """

        # XOR: exactly one must be provided
        if (gene_name is None) == (transcript_id is None):
            raise ValueError("Provide exactly one of 'gene_name' or 'transcript_id'")
        
        if gene_name is not None:
            self.filter_mode = "gene"
            if not isinstance(gene_name, str) or not gene_name.strip():
                raise ValueError("gene_name must be non-empty string")
            condition = pl.col("Additional_Key_Value_Pairs").str.contains(f'gene_name "{gene_name}"')

        if transcript_id is not None:
            self.filter_mode = "transcript"
            if not isinstance(transcript_id, str) or not transcript_id.strip():
                raise ValueError("transcript_id must be non-empty string")
            condition = pl.col("Additional_Key_Value_Pairs").str.contains(f'transcript_id "{transcript_id}"')

        NECESSARY_COLS = [
            "Chromosome", "Feature_Type", "Start",
            "End", "Strand", "Additional_Key_Value_Pairs"
        ]

        self.reference = (
            self.reference
                .select(NECESSARY_COLS)
                .filter(condition)
        )

        if gene_name is not None: 
            print(f"Successfully applied filter: gene_name : {gene_name} ")
        else:
            print(f"Successfully applied filter: transcript_id : {transcript_id} ")

        return self
    
    def filter_reference_chrom_pos(self, chromosome: str, start: int, end: int):
        """
        Docstring für filter_reference_chrom_pos
        
        :param self: Beschreibung
        :param chromosome: Beschreibung
        :type chromosome: str
        :param start: Beschreibung
        :type start: int
        :param end: Beschreibung
        :type end: int
        """

        if chromosome == "":
            raise ValueError(f"Chromosome need to be a non-empty string")
        if not chromosome.startswith("chr"):
            chromosome = "chr" + chromosome

        if not (start <= end): 
            raise ValueError(f"Starting position needs to be smaller than the end position") 
        
        self.filter_mode = f"{chromosome}:{start}:{end}"
        
        NECESSARY_COLS = [
            "Chromosome", "Feature_Type", "Start",
            "End", "Strand", "Additional_Key_Value_Pairs"
        ]
        
        self.reference = (
            self.reference
                .select(NECESSARY_COLS)
                .filter(
                    (pl.col("Chromosome") == f"{chromosome}") 
                    & ((pl.col("Start") >= start) & (pl.col("End") <= end))
                )
        )

        print(f"Successfully applied filter for chromsome_position: chr{chromosome}:{start}-{end}")

        return self
        
    def annotate(self, modview: ModView) -> ModView: 
        """
        Annotates RNA modification samples to the filtered reference.

        :side-effect:
            Populates bedfile.dataframe with annotated positions.
            Stores all annotated BedFile objects in modview.bedfiles.
        """

        if not self.samples:
            raise ValueError("No .bed files are loaded")
        
        self.reference = self.reference.collect()

        if self.reference.is_empty():
            raise ValueError("Reference is empty")
        
        chromosome, name, start, end, exons = _initialize_modview(self.reference, self.filter_mode)
        modview = ModView(chromosome, name, start, end, exons)

        try:
            annotated_bedfiles = []

            for name, bedfile in self.samples.items():

                annotated = bedfile.dataframe.join_where(
                    self.reference,
                    [
                        pl.col("Chromosome") == pl.col("Chromosome_right"),
                        pl.col("Start") >= pl.col("Start_right"),
                        pl.col("End") <= pl.col("End_right")
                    ]
                )
                     
                unique_pos = annotated.unique(subset=["Chromosome", "Start", "End"])
                if unique_pos.is_empty():
                    raise ValueError(f"Empty annotation for sample {name}")

                # ! Don't mutate the original bedfile 
                bedfile.dataframe = unique_pos 
                annotated_bedfiles.append(bedfile)

                print(f"Successfully annotated sample '{name}'")

            modview.bedfiles = annotated_bedfiles 
            print(f"Successfully loaded {len(annotated_bedfiles)} annotated samples into ModView")

            return modview

        except Exception as e:
            print(f"Error annotating sample: {e}")


    def _handle_load_results(
            self,
            bedfile_objects: dict,
            failed_files: list,
            files_by_condition: dict
    ) -> None:
        """Handle loading reults and print summary."""
        if failed_files:
            error_summary = "\n".join(
                f" x {path.name}: {error}" for path, error in failed_files
            )
            print(f"\nWARNING: {len(failed_files)} file(s) failed:\n{error_summary}")

            if not bedfile_objects:
                raise ValueError(f"All files failed to load. See errors above.")
        
        total_files = sum(len(paths) for paths in files_by_condition.values())
        print(
            f"Summary: {len(bedfile_objects)}/{total_files} files loaded "
            f"across {len(files_by_condition)} conditions"
            f"\n{'-'*50}"
        )