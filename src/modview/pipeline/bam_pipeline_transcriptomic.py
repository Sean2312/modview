import subprocess
import polars as pl
from pathlib import Path
from modview.reader.bam_reader import BamReader
from modview.filter.bam_filter import BamFilter
from modview.pipeline.base_pipeline import BasePipeline
from modview.config.modkit_bedmethyl import ModkitBedMethyl
from modview.mapper.transcriptomic_mapper import TranscriptomicMapper
from modview.plotting.target_plot_transcriptomic import TargetPlotTranscriptomicBam
from modview.reader.fasta_reader.transcriptomic_fasta_reader import TranscriptomicFastaReader

class BamPipelineTranscriptomic(BasePipeline):
    def __init__(self):
        super().__init__()
        self._filter = None

    def load_files(
        self,
        files_by_condition: dict[str, list[str | Path]],
    ) -> "BamPipelineTranscriptomic":
        self.samples = BamReader().load(files_by_condition)
        self._load_transcript_index()
        return self
        
    def filter(
        self,
        min_coverage: int = None,
        min_modification_frequency: float = None
    ) -> "BamPipelineTranscriptomic":
        if not self.samples:
            raise ValueError("No samples loaded into pipeline")
        self._filter = BamFilter(min_coverage, min_modification_frequency) # filter is applied after modkit computation
        return self
    
    def load_fasta(self, path: str | Path) -> "BamPipelineTranscriptomic":
        self._fasta = TranscriptomicFastaReader(path)
        return self
    
    def set_target(self, transcript_id: str = None) -> "BamPipelineTranscriptomic":
        if self._reference is None:
            raise ValueError("No reference loaded")
        if self._fasta is None:
            raise ValueError("No FASTA loaded")
        if transcript_id is None:
            raise ValueError("Transcriptomic pipelines require a transcript_id")

        self._reference.filter_by_transcript(transcript_id)
        self._region = self._reference.extract_region()  # gives genomic coords initially
    
        # fetch uses region.name (transcript ID) — coords don't matter for transcriptome fasta
        self._sequence = self._fasta.fetch(self._region)
        self._fasta.close()

        # now override with transcript-local coordinates
        self._region.start = 0
        self._region.end = len(self._sequence)

        self._post_set_target()
        self._filter_samples_by_region()
        return self 
    
    def _post_set_target(self) -> None:
        # oder of calls important (little fragile)
        self._extract_reads()
        self._compute_coverage()
        self._compute_bed_of_region()
        if self._filter:
            self._filter.apply(self.samples)
    
    def _filter_samples_by_region(self) -> None:
        pass  # modkit pileup in _post_set_target already scopes to the target region

    def _map(self) -> "BamPipelineTranscriptomic":
        if self._region is None:
            raise ValueError("No target set")
        self._mapped = TranscriptomicMapper().map(self.samples, self._reference)
        return self
    
    def _extract_reads(self) -> None:
        for bamfile in self.samples.values():
            contig = self._get_fetch_contig(bamfile)

            all_reads = [
                read for read in bamfile.bam.fetch(
                    contig,
                    self._region.start,
                    self._region.end
                )
                if not read.is_unmapped
                and not read.is_secondary
                and not read.is_supplementary
            ]
            bamfile.all_reads = all_reads

            if self._should_filter_strand():
                is_reverse = self._region.strand == "-"
                bamfile.reads = [
                    r for r in all_reads
                    if r.is_reverse == is_reverse
                    and r.has_tag("MM") and r.has_tag("ML")
                    and r.modified_bases_forward is not None
                ]
            else:
                bamfile.reads = [
                    r for r in all_reads
                    if r.has_tag("MM") and r.has_tag("ML")
                    and r.modified_bases_forward is not None
                ]

            print(f"Number of reads: {len(bamfile.reads)}")
            bamfile.bam.close()
    
    def _compute_coverage(self) -> None:
        start = self._region.start
        end = self._region.end
        region_len = end - start

        for bamfile in self.samples.values():
            coverage = [0] * region_len
            for read in bamfile.all_reads:
                for pos in read.get_reference_positions():
                    if start <= pos < end:
                        coverage[pos - start] += 1
            bamfile.coverage = coverage
    
    def _compute_bed_of_region(self) -> None:
        errors = []
        for bamfile in self.samples.values():
            output_filename = bamfile.name + "_MODKIT_region.bed"
            output_path = bamfile.file.with_name(output_filename)
            #! is pileup working 0-based? if not i need to add 1 t othe _region.start!
            region_string = self._get_region_string(bamfile)

            cmd = [
                "modkit", "pileup",
                "--threads", "32",
                "-r", str(self._fasta.path.resolve()),
                "--log-filepath", "modkit.log",
                "--filter-threshold", "A:0.8",
                "--mod-threshold", "a:0.98",
                "--region", region_string,
                str(bamfile.file),
                str(output_path),
            ]

            try:
                print("Running:", " ".join(cmd))
                subprocess.run(cmd, check=True)
                df = pl.scan_csv(
                    output_path,
                    separator="\t",
                    has_header=False,
                    comment_prefix="#",
                    new_columns=ModkitBedMethyl.INITIAL_COLS
                ).select(ModkitBedMethyl.REDUCED_COLS)
                bamfile.dataframe = df
            except subprocess.CalledProcessError as e:
                errors.append(f"Subprocess error for {bamfile.name}: {e}")
            except pl.exceptions.PolarsError as e:
                errors.append(f"Polars error: {e}")
                bamfile.dataframe = pl.LazyFrame()

        if errors:
            print("\n".join(errors))
        print(f"Computed {len(self.samples) - len(errors)}/{len(self.samples)} bedmethyl file(s)")

    def _load_transcript_index(self) -> None:
        """Build transcript_id -> full pipe-delimited contig header from BAM headers."""
        for bamfile in self.samples.values():
            bamfile.transcript_index = {
                contig.split("|")[0]: contig
                for contig in bamfile.bam.references
            }

    def _get_fetch_contig(self, bamfile) -> str:
        """Resolve clean transcript ID to full contig header for pysam.fetch()."""
        full_contig = bamfile.transcript_index.get(self._region.name)
        if full_contig is None:
            raise ValueError(
                f"Transcript {self._region.name} not found in BAM contigs. "
                f"Example contig: {next(iter(bamfile.transcript_index))}"
            )
        bamfile.full_contig = full_contig  # cache for _get_region_string
        return full_contig
    
    def _get_region_string(self, bamfile) -> str:
        """Use full contig header in modkit --region flag."""
        return f"{bamfile.full_contig}:{self._region.start}-{self._region.end}"
    
    def _should_filter_strand(self) -> bool:
        return False  # transcript coords have no meaningful strand
    
    # BamPipelineTranscriptomic
    def _get_plot(self):
        return TargetPlotTranscriptomicBam(self._modview, self._mapped)

