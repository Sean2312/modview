from typing import Optional
from modview.data_structures import BedFile, FilterConfig, ModView
from modview.helper import _select_essential_columns, _initialize_modview
from pathlib import Path
import polars as pl
import pyranges as pr 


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
        ) -> None:
        """
        Loads multiple BED files grouped by condition type.
        Renaming columns according to MODKIT conventions.
    
        :param files_by_condition: 
            Dictionary mapping condition names to a list of file pahts.
        :param sep: 
            Separator used when reading the BED file. Default is tab.
        :side effect: 
            Populates 'self.samples' with the file names mapping to 'BedFile' objects.
        
        ? Lazy loading 
        """

        if not files_by_condition:
            raise ValueError("No files provided")
        
        MODKIT_COLUMNS = [
            "Chromosome", "Start", "End", "Modified_Base_Code", "Score",
            "Strand", "Start_dup", "End_dup", "Color", "Coverage",
            "Percent_Modified", "Nmod", "Ncanonical", "Nother",
            "Ndelete", "Nfail", "Ndiff", "Nnocall"
        ]
        
        bed_objects: dict[str, BedFile] = {}

        for condition, paths in files_by_condition.items():
            for path in paths:
                path = Path(path)

                if not path.is_file():
                    raise ValueError(f"{path} is not a valid file")
                if path.suffix != ".bed":
                    raise ValueError(f"{path} is not a .bed file")

                try:   
                    df = pl.read_csv(path, separator=sep, has_header=False, new_columns=MODKIT_COLUMNS)
                    df = _select_essential_columns(df)

                    bed = BedFile(name=path.stem, condition=condition, dataframe=df)
                    bed.validate()

                    bed_objects[path.name] = bed 
                    print(f"Successfully loaded: {path}")

                except Exception as e: 
                    print(f"Error reading {path} : {e}")
     
        self.samples = bed_objects
        
    def apply_filter_config(self, config: Optional[FilterConfig] = None) -> None:
        """
        Applies Filterconfig to BedFiles.
 
        :param config:
            Filterconfig containing min_coverage and min_modification_frequency.
            Default is min_coverage = 20, min_modification_frequency = 10.0.
        :side effect:
            Updates the DataFrames of BedFile objects in 'self.samples' to the filtered polars DataFrame
        """

        if not self.samples:
            raise ValueError("No samples are loaded into the pipeline")
        if config:
            self.config = config

        for _, bedfile in self.samples.items():
            bedfile.validate()

            df = bedfile.dataframe
            count = len(df)

            df_filtered = df.filter(
                (pl.col("Score") >= self.config.min_coverage) &
                (pl.col("Percent_Modified") >= self.config.min_modification_frequency) 
            )

            count_filtered = len(df_filtered)
            count_removed = count - count_filtered
            removal_percentage = (count_removed / count * 100) if count > 0 else 0

            bedfile.dataframe = df_filtered
            print(f"Successfully filtered: {bedfile.name}: {count} -> {count_filtered} positions ({removal_percentage:.1f}% removed)")

    def load_reference(self, gencode_path: Path, sep: str = "\t") -> None:
        """
        Loads GENCODE reference lazily and renames columns according to GENCODE convetions.

        :param gencode_path:
            Path to the reference .gtf or .gff file.
        :param sep:
            Separator used when reading the .gtf/.gff file. Default is tab.
        :side effect:
            Populates 'self.reference' with a polars LazyFrame of the gencode_path.

        TODO: Implement lazy loading of reference
        ! Implement trancriptome loading and chr:start-end loading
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
            # Lazy loading
            self.reference = pl.scan_csv(
                path,
                separator=sep,
                has_header=False,
                comment_prefix="#",
                new_columns=GENCODE_COLUMNS
            )

            print(f"Succesfully lazy loaded: {path}")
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

        TODO: Annotate will collect the queries and do annotation with pyranges 
        """

        if not self.samples:
            raise ValueError("No .bed files are loaded")
        
        # Execute all lazy operations
        self.reference = self.reference.collect()
        if self.reference.is_empty():
            raise ValueError("Reference is empty")
        
        chromosome, name, start, end, exons = _initialize_modview(self.reference, self.filter_mode)
        modview = ModView(chromosome, name, start, end, exons)

        try:
            # Convert GENCODE 1-based start to 0-based for PyRanges
            reference_zero_based = self.reference.with_columns(
                (pl.col("Start") - 1).alias("Start")
            )

            reference_pr = pr.PyRanges(reference_zero_based.to_pandas())

            annotated_bedfiles = []

            for name, bedfile in self.samples.items():

                df_pr = pr.PyRanges(bedfile.dataframe.to_pandas())
                annotated = df_pr.join(reference_pr, suffix="_gene", strandedness=None)

                annotated_pl = pl.from_pandas(annotated.df)

                unique_pos = annotated_pl.unique(subset=["Chromosome", "Start", "End"])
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

    # ! Add modification distinction 

