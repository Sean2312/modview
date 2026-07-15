from modview.pipeline.bed_pipeline_transcriptomic import BedPipelineTranscriptomic
from pathlib import Path

from modview.pipeline.bam_pipeline_genomic import BamPipelineGenomic
from modview.pipeline.bed_pipeline_genomic import BedPipelineGenomic
from modview.pipeline.bam_pipeline_transcriptomic import BamPipelineTranscriptomic

from modview.app.app import app
from modview.app.layout import create_layout
from modview.app.callbacks import register_callbacks

from modview.app.main_layout import create_main_layout, register_router_callbacks
from modview.app.landing_callbacks import register_landing_callbacks
from modview.app.file_browser_callbacks import register_file_browser_callbacks


"""
def build_pipeline():
    # --- one-shot config: adjust per run, per your "new instance per analysis" model ---
    genome_reference = "/Users/lennartbraun/Master/modview/tests/data/gencode.v49.annotation.gtf"
    genome_fasta = "/Users/lennartbraun/Master/modview/tests/data/GRCh38.primary_assembly.genome.fa"
    transcriptome_fasta = "/Users/lennartbraun/Master/modview/tests/data/gencode.v49.transcripts.fa"
    bam_genome = "/Users/lennartbraun/Master/modview/tests/data/bam/native_mRNA.aligned.sorted.bam"
    files_by_condition = {"Genome": [bam_genome]}
    bam_transcriptome = "/Users/lennartbraun/Master/modview/tests/data/bam/native_mRNA.transcriptome.aligned.sorted_MODKIT_region.bed"

    pipeline = BamPipelineGenomic()
    pipeline.load_files(files_by_condition)
    pipeline.filter(20, 10.0)
    pipeline.load_reference(genome_reference)
    pipeline.load_fasta(genome_fasta)
    pipeline.set_target(transcript_id="ENST00000264670.11")


    bam_transcriptome = "/Users/lennartbraun/Master/modview/tests/data/bam/native_mRNA.transcriptome.aligned.sorted.bam"
    files_by_condition_t = {"Transcriptome": [bam_transcriptome]}

    pipeline_t = BamPipelineTranscriptomic()
    pipeline_t.load_files(files_by_condition_t)
    pipeline_t.filter(20, 10.0)
    pipeline_t.load_reference(genome_reference)
    pipeline_t.load_fasta(transcriptome_fasta)
    pipeline_t.set_target(transcript_id="ENST00000264670.11")
    
    
    atlas_bed_dir = Path("/Users/lennartbraun/Desktop/Karla/Genome_BED")
    first_5 = []

    for path in atlas_bed_dir.iterdir():
        if path.is_file():
            first_5.append(path)
            if len(first_5) == 10:
                break
    
    files_by_condition_bed = {"Genomic": first_5}
    pipeline_bed = BedPipelineGenomic()
    pipeline_bed.load_files(files_by_condition_bed)
    pipeline_bed.filter(20, 10.0)
    pipeline_bed.load_reference(genome_reference)
    pipeline_bed.load_fasta(genome_fasta)
    pipeline_bed.set_target(transcript_id="ENST00000264670.11")

    GENOMIC_POSITION = ("chr14", 21498127, 21511430) # METTL3
    pipeline_gr = BamPipelineGenomic()
    pipeline_gr.load_files(files_by_condition)
    pipeline_gr.filter(20, 10.0)
    pipeline_gr.load_reference(genome_reference)
    pipeline_gr.load_fasta(genome_fasta)
    pipeline_gr.set_target(genomic_position=GENOMIC_POSITION)

    files_by_condition_t = {"Transcriptome": [bam_transcriptome]}
    pipeline = BedPipelineTranscriptomic()
    pipeline.load_files(files_by_condition_t)
    pipeline.filter(20, 10.0)
    pipeline.load_reference(genome_reference)
    pipeline.load_fasta(transcriptome_fasta)
    pipeline.set_target(transcript_id="ENST00000264670.11")

    return pipeline"""


def main():
    """pipeline = build_pipeline()
    fig = pipeline.visualize()  # runs _map(), _build(), _get_plot().draw()

    app.layout = create_layout(fig, pipeline.modview)
    register_callbacks(app, pipeline.modview, pipeline.mapped)

    app.run(debug=True)"""

    app.config.suppress_callback_exceptions = True
    app.layout = create_main_layout()

    register_router_callbacks(app)
    register_landing_callbacks(app)
    register_file_browser_callbacks(app) 

    app.run(debug=True)


if __name__ == "__main__":
    main()