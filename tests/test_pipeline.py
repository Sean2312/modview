from modview.pipeline import ModPipeline
from modview.data_structures import ModView
from modview.plotting.initialize_modview import initialize_modview
from modview.plotting.add_traces import add_traces

hek_a = "/Users/lennartbraun/Master/modview/tests/data/HEK_A_genome.bed"
hek_b = "/Users/lennartbraun/Master/modview/tests/data/HEK_B_genome.bed"

uhrr_1 = "/Users/lennartbraun/Master/modview/tests/data/UHRR_1_genome.bed"
uhrr_2 = "/Users/lennartbraun/Master/modview/tests/data/UHRR_2_genome.bed"
uhrr_3 = "/Users/lennartbraun/Master/modview/tests/data/UHRR_3_genome.bed"

pipeline = ModPipeline()
pipeline.load_bed_files({
    "HEK" : [hek_a, hek_b],
    "UHRR" : [uhrr_1, uhrr_2, uhrr_3]
})

#for name, bedfile in pipeline.samples.items():
#    print(name, bedfile.name, bedfile.condition, bedfile.dataframe.head(5))


pipeline.filter_bed_files()
pipeline.load_reference("/Users/lennartbraun/Master/modview/tests/data/gencode.v49.annotation.gtf")
#modview = pipeline.filter_reference(transcript_id="ENST00000380152.8")
#modview = pipeline.filter_reference_chrom_pos("14", 21498138, 21511340)
modview = pipeline.filter_reference_by_gene(gene_name="METTL3")
modview= pipeline.annotate()

#print(modview.bedfiles)
fig1= initialize_modview(modview)
fig1 = add_traces(fig1, modview)
fig1.show()



