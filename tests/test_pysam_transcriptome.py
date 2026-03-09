from modview.pipeline import ModPipeline

path = "/Users/lennartbraun/Desktop/Gerber/Masterarbeit/Uninfected_vs_Infected/Uninfected_VS_Infected_diff_gene_mod.tsv"
path_transcriptome = "/Users/lennartbraun/Desktop/Gerber/Masterarbeit/Uninfected_vs_Infected/Infected_VS_Uninfected_diff_transcript_mod.tsv"

fasta = "/Users/lennartbraun/Master/modview/tests/data/GRCh38.primary_assembly.genome.fa"
fasta_transcriptome = "/Users/lennartbraun/Master/modview/tests/data/gencode.v49.transcripts.fa"

pipeline = ModPipeline()
pipeline.load_spreadsheet(path_transcriptome)
pipeline.filter_spreadsheet()
pipeline.load_reference("/Users/lennartbraun/Master/modview/tests/data/gencode.v49.annotation.gtf")
pipeline.load_fasta(fasta_transcriptome)
pipeline.add_target_transcriptome(transcript_id="ENST00000939215.1")

print(pipeline.reference.collect().head(10))

#modview = pipeline.create_modview()
#fig = modview_layout_transcriptome(modview)
#fig_final = add_traces_spreadsheet(fig, modview)