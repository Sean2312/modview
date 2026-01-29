from typing import Optional
from pathlib import Path
import polars as pl
import pysam

from modview.data_structures import BedFile, FilterConfig, ModView
from modview.config import ModkitConfig, GencodeConfig
from modview.helper import _merge_overlapping_intervals


class ModPipeline:
    """Main pipeline for loading and processing RNA modification data"""

    def __init__(self):
        self.samples: dict[str, BedFile] = {}
        self.reference: Optional[pl.DataFrame] = None
        self.config: FilterConfig = FilterConfig() 
        self.filter_mode: Optional[str] = None
        self.fasta: Optional[pysam.FastaFile] = None
        self.target_sequence: Optional[str] = None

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
            self: Self for method chaining
        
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
        
    def load_fasta(
            self,
            fasta_path: Path | str
    ) -> "ModPipeline":
        """
        Load a FASTA file and create an indexed pysam.FastaFile object.

        Automatically creates a .fai inedex file if it doesn't exist.
        The FASTA file remains open for efficient sequence retrieval.

        Args: 
            fasta_path: Path to FASTA file (.fa, .fasta, or .fas)
        
        Returns: 
            self: For method chaining
        
        Raises:
            ValueError: If file doesn't exist or has invalid format
        """
        path = Path(fasta_path)

        if not path.exists():
            raise ValueError(f"FASTA file not foung: {path}")
        if not path.is_file():
            raise ValueError(f"Path exists but is not a file: {path}")
        if path.suffix.lower() not in [".fa", ".fasta", ".fas"]:
            raise ValueError(f"Invalid FASTA format: {path.suffix}")
        
        fai_path = path.with_suffix(path.suffix + ".fai")
        if not fai_path.exists():
            print("Indexing FASTA file...")
        
        try:
            self.fasta = pysam.FastaFile(fasta_path)
            print(f"Loaded FASTA: {path.name}\n"+
                  "-"*50)
        
        except Exception as e:
            raise ValueError(f"Error loading FASTA {path}: {e}")
        
        return self
    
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

        self._filter_bed_by_target()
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

        self._filter_bed_by_target()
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

        self._filter_bed_by_target()
        print(f"Filtered reference by position: {chromosome}:{start}-{end}")

        return self
    
    def _fetch_fasta(
            self, 
            chromosome: str,
            start: int,
            end: int
    ) -> None:
        """
        Fetch nucleotide sequence from loaded FASTA file. 

        Args:
            chromosome: Chromosome name (with or without 'chr' prefix)
            start: Start position (0-based)
            end: End position (0-based, exclusive)
        
        Returns: 
            None
        """ 
        if self.fasta is None: 
            raise ValueError("No FASTA file loaded. Call load_fasta() first.")
        if start < 0 or end < 0:
            raise ValueError("Start and end positions must be non-negative")
        if start >= end: 
            raise ValueError("Starting positions must be less than end position")
        
        if not chromosome.startswith("chr"):
            chromosome = "chr" + chromosome

        try:
            seq = self.fasta.fetch(chromosome, start, end)
            self.target_sequence = seq
            self.fasta.close()
            print(f"Fechted sequence from FASTA file. Sequence length: {len(seq)}")
        
        except Exception as e:
            raise ValueError(f"Error fetching FASTA sequence: {e}")

        
    def annotate(self) -> ModView:
        """
        Annotate .bed files with reference and create ModView object.

        Returns:
            ValueError: If reference empty or annotation fails
        """
        reference_collected = self.reference.collect()

        if reference_collected.is_empty():
            raise ValueError(f"Reference is empty after filtering")
        
        # Initialize ModView metadata
        chromosome, name, start, end, strand, exons = self._extract_modview_metadata(reference_collected)
        sequence = self.target_sequence

        annotated_bedfiles = self._annotate_all_samples(reference_collected)

        # Create and popualte ModView
        modview = ModView(chromosome, name, start, end, strand, exons, sequence)
        modview.bedfiles = annotated_bedfiles

        print(f"Created ModView with {len(annotated_bedfiles)} annotated samples")

        return modview
    
    def _annotate_all_samples(
            self,
            reference_collected: pl.DataFrame
    ) -> list[BedFile]:
        """Annotate all .bed files with collected reference."""
        annotated_bedfiles = []
        reference_lazy = reference_collected.lazy()

        for name, bedfile in self.samples.items():
            try:
                annotated = (
                    bedfile.dataframe
                    .join_where(
                        reference_lazy,
                        [
                            pl.col("Chromosome") == pl.col("Chromosome_right"),
                            pl.col("Start") >= pl.col("Start_right"),
                            pl.col("End") <= pl.col("End_right")
                        ]
                    )
                    .unique(subset=["Chromosome", "Start", "End"])
                    .collect()
                )

                if annotated.is_empty():
                    print(f"WARNING: No annotations found for sample '{name}'")
                    continue

                bedfile.dataframe = annotated
                annotated_bedfiles.append(bedfile)

                print(f"Annotated sample: {name} ({len(annotated)} positions)")
            
            except Exception as e:
                print(f"Error annotating {name}: {e}")
                continue

        print('-' * 50)

        if not annotated_bedfiles:
            raise ValueError("No samples successfully annotated")
        
        return annotated_bedfiles

    def _filter_bed_by_target(self):
        """
        Docstring für _filter_bed_by_target_position
        
        :param self: Beschreibung
        :param target: Beschreibung
        :type target: str
        """
        try:
            target = self._extract_target_from_reference()

            for bedfile in self.samples.values():
                bedfile.dataframe = bedfile.dataframe.filter(
                    (pl.col("Chromosome") == target["Chromosome"]) &
                    (pl.col("Start") >= target["Start"]) &
                    (pl.col("End") < target["End"])
                )
            
            self._fetch_fasta(target["Chromosome"], target["Start"], target["End"])

        except Exception as e:
            raise ValueError(f"Error filtering .bed files by target: {e}")
        
    def _extract_target_from_reference(self) -> dict[str, str | int]:
        
        if ":" not in self.filter_mode:
            try:
                target = (
                    self.reference
                    .filter(pl.col("Feature_Type") == self.filter_mode)
                    .select(["Chromosome", "Start", "End"])
                    .collect() 
                    .to_dicts()[0]
                )

                return target
            
            except Exception as e: 
                raise ValueError(f"Error extracting target region from reference: {e}")
        
        else:
            try:
                target = {}
                parts = self.filter_mode.split(":")
                chromosome = parts[0]
                start = int(parts[1])
                end = int(parts[2])

                target["Chromosome"] = chromosome
                target["Start"] = start
                target["End"] = end

                return target
            
            except Exception as e:
                raise ValueError(f"Error extracting target region from reference: {e}")

    def _extract_modview_metadata(
            self,
            reference_df: pl.DataFrame
    ) -> tuple[str, str, int, int, list[tuple[int, int]]]:
        """Extract chromosome, name, boundaries, and exons from reference"""
        
        # Position-based filtering mode
        if self.filter_mode and self.filter_mode.startswith("chr"):
            parts = self.filter_mode.split(":")
            chromosome = parts[0]
            start = int(parts[1])
            end = int(parts[2])
            name = f"{chromosome}:{start}-{end}"

        # Gene/transcript-based filtering mode
        else:
            feature_row = reference_df.filter(
                pl.col("Feature_Type") == self.filter_mode
            )

            if feature_row.is_empty():
                raise ValueError(f"No {self.filter_mode}-level annotation found")
            
            # Extract name from metadata
            if self.filter_mode == "gene":
                pattern = r'gene_name "([^"]+)"'
            else: # Transcript
                pattern = r'transcript_id "([^"]+)"'
            
            name = (
                feature_row["Additional_Key_Value_Pairs"]
                .str.extract(pattern)
                .item()
            )

            strand= (
                feature_row
                .filter(pl.col("Additional_Key_Value_Pairs").str.contains(pattern))
                .select("Strand")
                .item()
            )

            chromosome = feature_row["Chromosome"].item()
            start = int(feature_row["Start"].min())
            end = int(feature_row["End"].max())

        exons = self._extract_exons(reference_df)

        return chromosome, name, start, end, strand, exons
    
    def _extract_exons(self, reference_df: pl.DataFrame) -> list[tuple[int, int]]:
        """Extract and merge overlapping exon intervals."""
        exon_rows = reference_df.filter(pl.col("Feature_Type") == "exon")

        if exon_rows.is_empty():
            raise ValueError("No exons found in reference")
        
        exon_ranges = [
            (int(row[0]), int(row[1]))
            for row in exon_rows.select(["Start", "End"]).unique().iter_rows()
        ]

        exon_ranges.sort()

        return _merge_overlapping_intervals(exon_ranges)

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