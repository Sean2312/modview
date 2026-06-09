from modview.pipeline.base_pipeline import BasePipeline
from modview.readers.bed_reader import BedReader
from modview.analysis.filters import BedFilter

class BedPipeline(BasePipeline):
    def load_files(
            self,
            files_by_condition,
            sep="\t"
    ) -> "BedPipeline":
        self.samples = BedReader().load(files_by_condition, sep)
        return self
    
    def filter(
            self,
            min_coverage: int = None,
            min_modification_frequency: float = None
    ) -> "BedPipeline":
        if not self.samples:
            raise ValueError("No samples loaded into pipeline")
        self.samples = (
            BedFilter(min_coverage, min_modification_frequency)
            .apply(self.samples)
            )
        return self
    
        