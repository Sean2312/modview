from modview.pipeline import ModPipeline


path = "/Users/lennartbraun/Desktop/Gerber/Masterarbeit/Uninfected_vs_Infected/Uninfected_VS_Infected_diff_gene_mod.tsv"
path_old = "/Users/lennartbraun/Desktop/Gerber/Masterarbeit/Uninfected_vs_Infected/Uninfected_VS_Infected_diff_gene_mod_old.tsv"

pipeline = ModPipeline()
pipeline.load_spreadsheet(path)

for name, spreadsheet in pipeline.samples.items():
    print(f"Length of {name} before filtering: {len(spreadsheet.dataframe.collect())}")
pipeline.filter_spreadsheet()
for name, spreadsheet in pipeline.samples.items():
    print(f"Length of {name} after filtering: {len(spreadsheet.dataframe.collect())}")
pipeline.load_reference("/Users/lennartbraun/Master/modview/tests/data/gencode.v49.annotation.gtf")
pipeline.load_fasta("/Users/lennartbraun/Master/modview/tests/data/GRCh38.primary_assembly.genome.fa")
genes = pipeline.which_genes_significant_in_spreadsheet()
print(f"Length of significant genes: {len(genes)}")
print(genes)

pipeline1 = ModPipeline()
pipeline1.load_spreadsheet(path_old)

for name, spreadsheet in pipeline1.samples.items():
    print(f"Length of {name} before filtering: {len(spreadsheet.dataframe.collect())}")
pipeline1.filter_spreadsheet()
for name, spreadsheet in pipeline1.samples.items():
    print(f"Length of {name} after filtering: {len(spreadsheet.dataframe.collect())}")
pipeline1.load_reference("/Users/lennartbraun/Master/modview/tests/data/gencode.v49.annotation.gtf")
pipeline1.load_fasta("/Users/lennartbraun/Master/modview/tests/data/GRCh38.primary_assembly.genome.fa")
genes1 = pipeline1.which_genes_significant_in_spreadsheet()
print(f"Length of significant genes: {len(genes1)}")
print(genes1)