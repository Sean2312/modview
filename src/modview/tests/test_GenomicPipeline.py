from modview.REFACTORING.pipeline.genomic_pipeline import GenomicPipeline


hek_a = "/Users/lennartbraun/Master/modview/tests/data/HEK_A_genome.bed"
hek_b = "/Users/lennartbraun/Master/modview/tests/data/HEK_B_genome.bed"
uhrr_1 = "/Users/lennartbraun/Master/modview/tests/data/UHRR_1_genome.bed"
uhrr_2 = "/Users/lennartbraun/Master/modview/tests/data/UHRR_2_genome.bed"
uhrr_3 = "/Users/lennartbraun/Master/modview/tests/data/UHRR_3_genome.bed"
genome_reference = "/Users/lennartbraun/Master/modview/tests/data/gencode.v49.annotation.gtf"
genome_fasta = "/Users/lennartbraun/Master/modview/tests/data/GRCh38.primary_assembly.genome.fa"

pipeline = GenomicPipeline()
pipeline.load_files({
    "HEK" : [hek_a, hek_b],
    "UHRR" : [uhrr_1, uhrr_2, uhrr_3]
})
print(pipeline.samples)
pipeline.load_reference(genome_reference)
pipeline.load_fasta(genome_fasta)
pipeline.filter(20, 10.0)
#pipeline.set_target(transcript_id="ENST00000357654.9")
pipeline.set_target(gene_name="BRCA1")
print(len(pipeline._sequence))

fig = pipeline.visualize()
fig.show()
