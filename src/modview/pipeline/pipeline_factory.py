from modview.pipeline.base_pipeline import BasePipeline
from modview.pipeline.bam_pipeline import BamPipeline
from modview.pipeline.bed_pipeline import BedPipeline
from modview.readers.base_reader import BaseReader

class PipelineFactory:
    @staticmethod
    def create(files_by_condition) -> BasePipeline:
        filetype = BaseReader.detect_filetype(files_by_condition)
        
        if filetype == ".bam":
            return BamPipeline()
        if filetype == ".bed":
            return BedPipeline()
        raise ValueError(f"Unsupported type: {filetype}")