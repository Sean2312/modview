import polars as pl
import pysam
from typing import Optional
from pathlib import Path


from modview.data_structures import BedFile, ModView
from modview.config import ModkitConfig, GencodeConfig
from modview.helper import _merge_overlapping_intervals

class ModPipeline: 
    """Main Pipeline for loading and processing RNA modification data"""

    def __init__(self):
        self.samples = dict[str, BedFile] 
        self.reference = pl.DataFrame
        self.filter_mode = str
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
            raise ValueError("No files provided. Expected non-empty dictionary")
        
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

            print(f"Loaded reference: {path.name}")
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
            print(f"Loaded FASTA: {path.name}")
        
        except Exception as e:
            raise ValueError(f"Error loading FASTA {path}: {e}")
        
        return self
    
    def filter_bed_files(
            self,
            min_coverage: int = None,
            min_modification_frequency: float = None
    ) -> "ModPipeline":
        """
        Apply coverage and modification frequency filters (lazy evaluation).
    
        Filters applied to: 
            - Score (coverage): >= min_coverage 
            - Percent_Modified: >= min_modification_frequency 

        Args: 
            min_coverage: Positions where coverage < min_coverage are removed
            min_modification_frequency: Positions with modification frequency < min_modification_frequency are removed

        Returns: 
            Self for method chaining

        Raises:
            ValueError: If no sample loaded or invalid filter values
        """
        if not self.samples:
            raise ValueError("No samples loaded. Call load_bed_files() first.")
        
        if not min_coverage and not min_modification_frequency:
            raise ValueError(f"At least one filter value must be provided")
        
        if min_coverage is not None and min_coverage < 0:
            raise ValueError("Coverage must be non-negative")
        if min_modification_frequency is not None and not 0 <= min_modification_frequency <= 100:
            raise ValueError("Modification frequency must be between 0 and 100")
        
        conditions = []

        if min_coverage is not None:
            conditions.append(pl.col("Score") >= min_coverage)
        if min_modification_frequency is not None:
            conditions.append(pl.col("Percent_Modified") >= min_modification_frequency)
            
        filter_expr = conditions[0] if len(conditions) == 1 else conditions[0] & conditions[1]
        for bedfile in self.samples.values():
            bedfile.dataframe = bedfile.dataframe.filter(filter_expr)

        print(
            f"Applied filters to .bed files: coverage>={min_coverage}, "
            f"mod_freq>={min_modification_frequency}"
        )
        
        return self
    
    def add_target(
            self, 
            gene_name: str = None, 
            transcript_id: str = None,
            genomic_position: tuple[str, int, int] = None
    ) -> "ModPipeline":
        """    
        Filter reference by gene_name, transcript_id, or genomic position (lazy evaluation).
        Exactly one filter type must be provided.
    
        Args:
            gene_name: Gene name (e.g. 'BRCA1')
            transcript_id: Transcript ID (e.g. 'ENST00000357654.9')
            position: Tuple of (chromosome, start, end) for genomic position
    
        Returns:
            Self for method chaining
    
        Raises:
            ValueError: If not exactly one filter provided, or reference not loaded
        """
        if self.reference is None:
            raise ValueError("No reference loaded. Call load_reference() first")

        filters_provided = sum([
            gene_name is not None,
            transcript_id is not None,
            genomic_position is not None
        ])

        if filters_provided == 0: 
            raise ValueError("Must provide exactly one filter: gene_name, transcript_id or genomic_position")
        if filters_provided > 1:
            raise ValueError("Too many filter types provided. Choose one: gene_name, transcript_id or genomic_position")

        if gene_name:
            if len(gene_name.strip()) == 0:
                raise ValueError("Gene name cannot be empty")
            
            self.filter_mode = "gene"
            pattern = f'gene_name "{gene_name}"'
            self.reference = self.reference.filter(
                pl.col("Additional_Key_Value_Pairs").str.contains(pattern)
            )

            print(f"Filtered for target gene name: {gene_name}")
        elif transcript_id:
            if len(transcript_id.strip()) == 0:
                raise ValueError("Transcript ID cannot be empty")
            
            self.filter_mode = "transcript"
            pattern = f'transcript_id "{transcript_id}"'
            self.reference = self.reference.filter(
                pl.col("Additional_Key_Value_Pairs").str.contains(pattern)
            )

            print(f"Filtered for target transcript ID: {transcript_id}")
        elif genomic_position:
            chromosome, start, end = genomic_position
            if start >= end:
                raise ValueError(f"Start ({start}) must be < end ({end})")
            if start < 0 or end < 0:
                raise ValueError(f"Start and end positions must be non-negative")
            if not chromosome.startswith("chr"):
                chromosome = "chr" + chromosome

            self.filter_mode = f"{chromosome}:{start}-{end}"
            self.reference = self.reference.filter(
                (pl.col("Chromosome") == chromosome)
                & (pl.col("Start") >= start)
                & (pl.col("End") <= end)  
            )

            print(f"Filtered reference by target genomic position: {chromosome}:{start}-{end}")

        self._filter_bed_files_by_target()
        return self

    def _fetch_fasta(
            self,
            chromosome: str,
            start: int,
            end: int, 
    ) -> None:
        """
        Fetch nucleotide sequence from loaded FASTA file based on target's positional values.
         
        Args:
            chromosome: Chromosome name (with or without 'chr' prefix)
            start: Start position (0-based)
            end: End position (0-based, exclusive)
        """
        if self.fasta is None:
            raise ValueError("No FASTA file loaded. Call load_fasta() first.")

        try:
            seq = self.fasta.fetch(chromosome, start, end)
            self.target_sequence = seq
            self.fasta.close()

            print(f"Fechted sequence from FASTA file. Sequence length: {len(seq)}")
        except Exception as e:
            raise ValueError(f"Error fetching FASTA sequence: {e}")

    def map_modifications_to_target(self) -> ModView:
        """
        Maps RNA modification positions of bedMethyl files to the target region.
        Creates ModView object.

        Returns: 
            ModView: Object containing all the information for plotting 
        
        Raises:

        """        
        reference_collected = self.reference.collect()
        if reference_collected.is_empty():
            raise ValueError("Reference is empty after filtering")
        
        metadata = self._extract_modview_metadata(reference_collected)
        sequence = self.target_sequence

        mapped_bed_files = self._map_all_samples(reference_collected)

        if self.filter_mode not in ["gene", "transcript"]:
            modview = ModView(
                chromosome=metadata["Chromosome"],
                gene_name=metadata["Name"],
                gene_start=metadata["Start"],
                gene_end=metadata["End"],
                strand=metadata["Strand"],
                exons=None,
                exons_forward=metadata["Exons"][0],
                exons_reverse=metadata["Exons"][1],
                sequence=sequence
            )
        else: 
            modview = ModView(
                chromosome=metadata["Chromosome"],
                gene_name=metadata["Name"],
                gene_start=metadata["Start"],
                gene_end=metadata["End"],
                strand=metadata["Strand"],
                exons=metadata["Exons"],
                exons_forward=None,
                exons_reverse=None,
                sequence=sequence
            )

        modview.bed_files = mapped_bed_files
        print(f"Created ModView with {len(mapped_bed_files)} annotated samples")

        return modview
    
    def _map_all_samples(
            self,
            reference_collected: pl.DataFrame
    ) -> list[BedFile]:
        """
        Map RNA modification data of all bedMethyl files to the target region.
        
        Args: 
            reference_collected: Reference filtered for target region
        
        Returns: 
            list[BedFile]: List containing processed bedMethyl files
        """
        mapped_bed_files = []
        reference_lazy = reference_collected.lazy()
        
        for name, bedfile in self.samples.items():
            try:
                mapped = (
                    bedfile.dataframe
                    .join_where(
                        reference_lazy,
                        [
                            pl.col("Chromosome") == pl.col("Chromosome_right"),
                            pl.col("Start") >= pl.col("Start_right"),
                            pl.col("End") < pl.col("End_right")   
                        ]
                    )
                    .unique(subset=["Chromosome", "Start", "End"])
                    .collect()
                )
            
                if mapped.is_empty():
                    print(f"WARNING: No annotations found for sample '{name}'")
                    continue
                    
                bedfile.dataframe = mapped
                mapped_bed_files.append(bedfile)
                print(f"Annotated sample: {name} ({len(mapped)} positions)")
        
            except Exception as e:
                print(f"Error annotating {name}: {e}")
                continue
        
        if not mapped_bed_files:
            raise ValueError(f"No samples successfully mapped to target")
        
        return mapped_bed_files

    def _filter_bed_files_by_target(self) -> None:
        """
        Filter bedMethyl files by target's region (lazy evaluation).
        """
        try:
            target_region = self._extract_target_region_from_reference()

            if target_region["Strand"] is not None: 
                for bedfile in self.samples.values():
                    bedfile.dataframe = bedfile.dataframe.filter(
                        (pl.col("Chromosome") == target_region["Chromosome"]) &
                        (pl.col("Start") >= target_region["Start"]) &
                        (pl.col("End") < target_region["End"]) &
                        (pl.col("Strand") == target_region["Strand"])
                    )
            else:
                for bedfile in self.samples.values():
                    bedfile.dataframe = bedfile.dataframe.filter(
                        (pl.col("Chromosome") == target_region["Chromosome"]) &
                        (pl.col("Start") >= target_region["Start"]) &
                        (pl.col("End") < target_region["End"])
                    )
            
            self._fetch_fasta(target_region["Chromosome"], target_region["Start"], target_region["End"])

        except Exception as e:
            raise ValueError(f"Error filtering bedMethyl files by target region: {e}")

    def _extract_target_region_from_reference(self) -> dict[str, str | int]:
        """
        Extracts genomic coordinates of the target by collecting the reference filter query.
        Only one row is collected. 
        
        Returns: 
            dict: Dictionary of target's positional information (chromosome, start, end, strand).
        """
        if self.filter_mode in ["gene", "transcript"]:
            try:
                rows = (
                    self.reference
                    .filter(pl.col("Feature_Type") == self.filter_mode)
                    .select(["Chromosome", "Start", "End", "Strand"])
                    .limit(1)
                    .collect()
                    .to_dicts()
                )

                if not rows:
                    raise ValueError(f"Target {self.filter_mode} could not be found in reference")

                target_region = rows[0]

                print(f"Target region: {target_region}")
                return target_region

            except Exception as e:
                raise ValueError(f"Error extracting target region from reference: {e}")
        else: 
            try:
                target_region = {}
                chromosome, range = self.filter_mode.split(":")
                start = int(range.split("-")[0])
                end = int(range.split("-")[1])

                target_region["Chromosome"] = chromosome
                target_region["Start"] = start
                target_region["End"] = end
                target_region["Strand"] = None

                print(f"Target region: {target_region}")
                return target_region
            
            except Exception as e:
                raise ValueError(f"Error extracting target region from reference: {e}")

    def _extract_modview_metadata(
            self,
            reference_collected: pl.DataFrame
    ) -> dict[str: str | int | list[tuple[int, int]]]:
        """
        Extract chromosome, name, start, end, strand and exon ranges.
        Creates frame for our ModView.

        Args:
            reference_collected: Collected reference query after applying all filters
        
        Returns:
            dict[str: str | int | list[tuple[int, int]]]
        """
        if self.filter_mode and self.filter_mode not in ["gene", "transcript"]:
            chromosome, range = self.filter_mode.split(":")
            start = int(range.split("-")[0])
            end = int(range.split("-")[1])
            name = self.filter_mode
            strand = None
            exons = self._extract_exons_strand_specific(reference_collected)
        
        else:
            feature_row = reference_collected.filter(
                pl.col("Feature_Type") == self.filter_mode
            )

            if feature_row.is_empty():
                raise ValueError(f"No {self.filter_mode}-level annotation found")
            
            if self.filter_mode == "gene":
                pattern = r'gene_name "([^"]+)"'
            else:
                pattern = r'transcript_id "([^"]+)"'

            chromosome = feature_row["Chromosome"].item()
            start = int(feature_row["Start"].min())
            end = int(feature_row["End"].max())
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
            exons = self._extract_exons_strand_unspecific(reference_collected)
        
        modview_metadata = {
            "Chromosome" : chromosome,
            "Start" : start,
            "End" : end,
            "Name" : name,
            "Strand" : strand,
            "Exons" : exons,
        }

        return modview_metadata

    def _extract_exons_strand_unspecific(
            self,
            reference: pl.DataFrame
    ) -> list[tuple[int, int]]:
        """
        Extract exon ranges of target gene or transcript.

        Args:
            reference: Filtered reference

        Returns:
            list[tuple[int, int]]
            List containing exon_start, exon_end of each exon within target range.
        """
        exon_rows = reference.filter(pl.col("Feature_Type") == "exon")

        if exon_rows.is_empty():
            raise ValueError("No exons found in reference")
        
        exon_ranges = [
            (int(row[0]), int(row[1]))
            for row in exon_rows.select(["Start", "End"]).unique().iter_rows()
        ]
        exon_ranges.sort()

        return _merge_overlapping_intervals(exon_ranges)

    def _extract_exons_strand_specific(
            self,
            reference: pl.DataFrame
    ) -> tuple[list[tuple[int, int]], list[tuple[int, int]]]:
        """
        Extract exon ranges of forward and reverse strand.

        Args:
            reference: Filtered reference
        
        Returns: 
            tuple[list[tuple[int, int]], list[tuple[int, int]]]
            List containing exon_start, exon_end of each exon of that strand. 
        """
        forward_exon_rows = reference.filter(
            (pl.col("Feature_Type") == "exon") &
            (pl.col("Strand") == "+") 
        )
        reverse_exon_rows = reference.filter(
            (pl.col("Feature_Type") == "exon") &
            (pl.col("Strand") == "-") 
        )

        forward_exon_ranges = [
            (int(row[0]), int(row[1]))
            for row in forward_exon_rows.select(["Start", "End"]).unique().iter_rows()
        ]
        reverse_exon_ranges = [
            (int(row[0]), int(row[1]))
            for row in reverse_exon_rows.select(["Start", "End"]).unique().iter_rows()
        ]

        forward_exon_ranges.sort()
        reverse_exon_ranges.sort()
        
        return _merge_overlapping_intervals(forward_exon_ranges), _merge_overlapping_intervals(reverse_exon_ranges)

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
        )