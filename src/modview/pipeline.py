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
        self._reference_chromosome: Optional[str] = None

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

    def load_reference(
            self,
            gencode_path: Path | str,
            sep: str = "\t"
    ) -> "ModPipeline":
        """
        Load genomic reference annotation file (GTF/GFF format, lazy evaluation).

        Args:
            gencode_path: Path to GTF/GFF reference file
            sep: Colum separator (default: tab)

        Returns:
            ValueError: Self for method chaining
        
        Raises:
            ValueError: If file invalid or loading fails
        """
        path = Path(gencode_path)

        if not path.is_file():
            raise ValueError(f"Reference file not found: {path}")
        if path.suffix.lower() not in [".gtf", ".gff"]:
            raise ValueError(f"Invalid reference format: {path.suffix}")
        
        try:
            self.reference = pl.scan_csv(
                path,
                separator=sep,
                has_header=False,
                comment_prefix="#",
                new_columns=GencodeConfig.GENCODE_COLS
            ).select(GencodeConfig.ESSENTIAL_COLS)

            print(f"Loaded reference: {path.name}\n"
                  + "-"*50)
            return self

        except Exception as e:
            raise ValueError(f"Error loading reference {path}: {e}")    
        
    def filter_bed_files(
            self,
            config: Optional[FilterConfig] = None
    ) -> "ModPipeline":
        """
        Apply coverage and modification frequency filters (lazy evaluation).
        
        Filters applied to: 
            - Score (coverage): >= min_coverage 
            - Percent_Modified: >= min_modification_frequency 

        Args: 
            config: FilterConfig with thresholds (default: coverage= 20, mod_freq=10.0)
        
        Returns: 
            Self for method chaining

        Raises:
            ValueError: If no sample loaded
        """
        if not self.samples:
            raise ValueError("No samples loaded. Call load_bed_files() first.")
        
        if config:
            self.config = config
        
        for bedfile in self.samples.values():
            bedfile.dataframe = bedfile.dataframe.filter(
                (pl.col("Score") >= self.config.min_coverage) &
                (pl.col("Percent_Modified") >= self.config.min_modification_frequency)
            )
        
        print(
            f"Applied filters to .bed files: coverage>={self.config.min_coverage}, "
            f"mod_freq>={self.config.min_modification_frequency}\n"
            + "-" * 50)
        
        return self
        
    def filter_reference_by_gene(self, gene_name: str) -> "ModPipeline": 
        """
        Filter reference to specific gene (lazy evaluation).
        
        Args:
            gene_name: Gene name (e.g. 'BRCA1')
        
        Returns:
            Self for method chaining
        
        Raises: 
            ValueError: If gene_name empty or reference not loaded
        """
        self._validate_reference_loaded()
        if not gene_name:
            raise ValueError("Gene name cannot be empty")
        
        self.filter_mode = "gene"
        pattern = f'gene_name "{gene_name}"'

        self.reference = self.reference.filter(
            pl.col("Additional_Key_Value_Pairs").str.contains(pattern)
        )

        self._filter_bed_by_reference_chromosome()
        print(f"Filtered reference by gene: {gene_name}\n"
              + "-" * 50)

        return self

    def filter_reference_by_transcript(self, transcript_id: str) -> "ModPipeline":
        """
        Filters reference to specific transcript (lazy evaluation).

        Args:
            trnascript_id: Transcript ID (e.g. "ENST00000357654")
        
        Returns: 
            Self for method chaining
        
        Raises:
            ValueError: If transcript_id empty or reference not loaded 
        """
        self._validate_reference_loaded()
        if not transcript_id:
            raise ValueError("Transcript ID cannot be empty")
        
        self.filter_mode = "transcript"
        pattern = f'transcript_id "{transcript_id}"'

        self.reference = self.reference.filter(
            pl.col("Additional_Key_Value_Pairs").str.contains(pattern)
        )

        self._filter_bed_by_reference_chromosome()
        print(f"Filtered reference by transcript: {transcript_id}")

        return self

    def filter_reference_by_pos(
            self,
            chromosome: str,
            start: int,
            end: int
    ) -> "ModPipeline":
        """
        Filter reference to genomic position range (lazy evaluation).

        Args:
            chromosome: Chromosome name (with or without 'chr' prefix)
            start: Start position (0-based)
            end: End position (0-based, exclusive)
        
        Returns: 
            Self for method chaining
        
        Raises: 
            ValueError: If start > end or reference not loaded
        """
        self._validate_reference_loaded()
        if start > end:
            raise ValueError(f"Start ({start}) must be <= end ({end})")
        
        if not chromosome.startswith("chr"):
            chromosome = "chr" + chromosome
        
        self.filter_mode = f"{chromosome}:{start}:{end}"
        self._reference_chromosome = chromosome 

        self.reference = self.reference.filter(
            (pl.col("Chromosome") == chromosome)
            & (pl.col("Start") >= start)
            & (pl.col("End") <= end)   
        )

        self._filter_bed_by_reference_chromosome() #? Range could be spanning multiple chromosomes
        print(f"Filtered reference by position: {chromosome}:{start}-{end}")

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

    def _filter_bed_by_reference_chromosome(self) -> None:
        """
        Filter .bed files by chromosome from reference (lazy evaluation).
        """
        if self._reference_chromosome is None:
            self._reference_chromosome = (
                self.reference
                .select(pl.col("Chromosome").first())
                .collect()
                .item()
            )
        
        chromosome = self._reference_chromosome

        for bedfile in self.samples.values():
            bedfile.dataframe = bedfile.dataframe.filter(
                pl.col("Chromosome") == chromosome
            )

    def _validate_reference_loaded(self) -> None:
        """Validate that reference is loaded before filtering"""
        if self.reference is None:
            raise ValueError("No reference loaded. Call load_reference_() first.")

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