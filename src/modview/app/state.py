from modview.REFACTORING.pipeline.genomic_pipeline import GenomicPipeline
from modview.REFACTORING.readers.bed_reader import BedReader
from modview.REFACTORING.core.models import ModView, FilterMode
import plotly.graph_objects as go

CONFIG = {
    "files": {
        "HEK": [
            "/Users/lennartbraun/Master/modview/tests/data/HEK_A_genome.bed",
            "/Users/lennartbraun/Master/modview/tests/data/HEK_B_genome.bed"
        ],
        "UHRR": [
            "/Users/lennartbraun/Master/modview/tests/data/UHRR_1_genome.bed",
            "/Users/lennartbraun/Master/modview/tests/data/UHRR_2_genome.bed",
            "/Users/lennartbraun/Master/modview/tests/data/UHRR_3_genome.bed"
        ]
    },
    "reference": "/Users/lennartbraun/Master/modview/tests/data/gencode.v49.annotation.gtf",
    "fasta": "/Users/lennartbraun/Master/modview/tests/data/GRCh38.primary_assembly.genome.fa",
    "min_coverage": 20,
    "min_mod_freq": 10.0,
    "target": {"gene_name": "BRCA1"},
    #"target": {"transcript_id": "ENST00000357654.9"},
    #"target": {"genomic_position": ("2", 67281276, 68510772)}
}

pipeline = (
    GenomicPipeline()
        .load_files(CONFIG["files"], reader=BedReader())
        .load_reference(CONFIG["reference"])
        .load_fasta(CONFIG["fasta"])
        .filter(
            min_coverage=CONFIG.get("min_coverage"),
            min_modification_frequency=CONFIG.get("min_mod_freq")
        )
        .set_target(**CONFIG["target"])
)

fig = pipeline.visualize()
modview = pipeline._modview
mapped = pipeline._mapped