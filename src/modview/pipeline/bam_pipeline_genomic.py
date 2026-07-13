import subprocess
import polars as pl
from pathlib import Path
from modview.reader.bam_reader import BamReader
from modview.filter.bam_filter import BamFilter
from modview.pipeline.base_pipeline import BasePipeline
from modview.mapper.genomic_mapper import GenomicMapper
from modview.config.modkit_bedmethyl import ModkitBedMethyl
from modview.plotting.target_plot_genomic import TargetPlotGenomicBam
from modview.plotting.region_plot_genomic import RegionPlotGenomicBam
from modview.reader.fasta_reader.genomic_fasta_reader import GenomicFastaReader

class BamPipelineGenomic(BasePipeline):
    def __init__(self):
        super().__init__()
        self._filter = None

    def load_files(
        self,
        files_by_condition: dict[str, list[str | Path]],
    ) -> "BamPipelineGenomic":
        self.samples = BamReader().load(files_by_condition)
        return self
    
    def filter(
        self,
        min_coverage: int = None,
        min_modification_frequency: float = None
    ) -> "BamPipelineGenomic":
        if not self.samples:
            raise ValueError("No samples loaded into pipeline")
        self._filter = BamFilter(min_coverage, min_modification_frequency) # filter is applied after modkit computation
        return self
    
    def load_fasta(self, path: str | Path) -> "BamPipelineGenomic": 
        self._fasta = GenomicFastaReader(path)
        return self
    
    def set_target(
            self,
            gene_name: str = None,
            transcript_id: str = None,
            genomic_position: tuple[str, int, int] = None
    ) -> "BamPipelineGenomic":
        if self._reference is None:
            raise ValueError(f"No reference loaded")
        if self._fasta is None:
            raise ValueError("No FASTA loaded")
        
        if gene_name:
            self._reference.filter_by_gene(gene_name)
        elif transcript_id:
            self._reference.filter_by_transcript(transcript_id)
        elif genomic_position:
            chrom, start, end = genomic_position
            chrom = "chr" + chrom if not chrom.startswith("chr") else chrom
            self._reference.filter_by_position(chrom, start, end)
        else:
            raise ValueError("Provide one of: gene_name, transcript_id, genomic_position")
        
        self._region = self._reference.extract_region()
        self._sequence = self._fasta.fetch(self._region)
        self._fasta.close()
        self._post_set_target()
        self._filter_samples_by_region()
        return self
    
    def _post_set_target(self) -> None:
        self._extract_reads()
        self._compute_coverage()
        self._compute_bed_of_region()
        if self._filter:
            self._filter.apply(self.samples)

    def _filter_samples_by_region(self):
        pass # modkit pileup in _post_set_targer already scopes to the target region

    def _map(self) -> "BamPipelineGenomic":
        if self._region is None: 
            raise ValueError("No target set")
        self._mapped = GenomicMapper().map(self.samples, self._reference)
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
            coverage_forward = [0] * region_len
            coverage_reverse = [0] * region_len

            for read in bamfile.all_reads:
                target = coverage_reverse if read.is_reverse else coverage_forward
                for pos in read.get_reference_positions():
                    if start <= pos < end:
                        target[pos - start] += 1

            bamfile.coverage_forward = coverage_forward
            bamfile.coverage_reverse = coverage_reverse
            bamfile.coverage = [f + r for f, r in zip(coverage_forward, coverage_reverse)]
    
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

    def _get_fetch_contig(self, bamfile) -> str:
        return self._region.chromosome  # genomic default

    def _get_region_string(self, bamfile) -> str:
        return f"{self._region.chromosome}:{self._region.start}-{self._region.end}"  # genomic default
    
    def _should_filter_strand(self) -> bool:
        return bool(self._region.strand)  # genomic default: filter by strand
    
    # BamPipelineGenomic
    def _get_plot(self):
        if self._region.strand is None:
            return RegionPlotGenomicBam(self._modview, self._mapped)
        return TargetPlotGenomicBam(self._modview, self._mapped)