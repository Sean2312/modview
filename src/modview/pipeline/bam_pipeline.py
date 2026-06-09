from modview.pipeline.base_pipeline import BasePipeline
from modview.readers.bam_reader import BamReader 
from typing import Optional
import pysam
import polars as pl
from modview.analysis.filters import BamFilter
import subprocess
from pathlib import Path
from modview.config.bedmethyl import ModkitBedMethyl
from modview.analysis.filters import BedFilter

class BamPipeline(BasePipeline):
    def __init__(self):
        super().__init__()
        self._filter: BamFilter = None

    def load_files(
            self,
            files_by_condition,
    ) -> "BamPipeline":
        self.samples = BamReader().load(files_by_condition)
        return self

    def filter(
        self,
        min_coverage: int = None,
        min_modification_frequency: float = None
    ) -> "BamPipeline":
        if not self.samples:
            raise ValueError("No samples loaded in pipeline")
        self._filter = BamFilter(
            min_coverage,
            min_modification_frequency
        )
        return self
    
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
    
    def _post_set_target(self):
        self._extract_reads()
        self._compute_coverage()
        self._compute_bed_of_region()
        if self._filter:
            self._filter.apply(self.samples)
    
    def _extract_reads(self):
        for bamfile in self.samples.values():
            #TODO: Dont need to save all reads if only for coverage
            all_reads = [
                read for read in bamfile.bam.fetch(
                    self._region.chromosome,
                    self._region.start,
                    self._region.end
                )
                if not read.is_unmapped
                and not read.is_secondary
                and not read.is_supplementary
            ]
            bamfile.all_reads = all_reads

            if self._region.strand:
                strand = self._region.strand
                is_reverse = True if strand == "-" else False
                if is_reverse:
                    bamfile.reads = [
                        r for r in all_reads
                        if r.is_reverse
                        and r.has_tag("MM") and r.has_tag("ML")
                        and r.modified_bases_forward is not None
                    ]
                else: 
                    bamfile.reads = [
                        r for r in all_reads
                        if not r.is_reverse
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
    
    def _compute_bed_of_region(self) -> None:
        errors = []
        for bamfile in self.samples.values():
            output_filename = bamfile.name + "_MODKIT_region.bed"
            output_path = bamfile.file.with_name(output_filename)

            cmd = [
                "modkit",
                "pileup",
                "--threads",
                "32",
                "-r",
                str(self._fasta.path.resolve()),
                "--log-filepath",
                "modkit.log",
                "--filter-threshold",
                "A:0.8",
                "--mod-threshold",
                "a:0.98",
                "--region",
                f"{self._region.chromosome}:{str(self._region.start)}-{str(self._region.end)}",
                str(bamfile.file),
                str(output_path),
            ]
            
            try:
                print("Running:", " ".join(cmd))
                subprocess.run(
                    cmd,
                    check=True,
                    #stdout=subprocess.DEVNULL,
                    #stderr=subprocess.DEVNULL
                )

                df = pl.scan_csv(
                    output_path,
                    separator="\t",
                    has_header=False,
                    comment_prefix="#",
                    new_columns=ModkitBedMethyl.INITIAL_COLS
                ).select(ModkitBedMethyl.REDUCED_COLS)

                bamfile.dataframe = df
            except subprocess.CalledProcessError as e:
                errors.append(f"Subprocess error using modkit for {bamfile.name} : {e}")
            except pl.exceptions.PolarsError as e:
                errors.append(f"Polars error: {e}")
        
        if errors: 
            print(errors.join("\n"))
        print(f"Computed {len(self.samples.values()) - len(errors)}/{len(self.samples.values())} bedmethyl file(s) for region of interest.")
            
