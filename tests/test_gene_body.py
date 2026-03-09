from modview.config import GencodeConfig       
import polars as pl

path = "/Users/lennartbraun/Master/modview/tests/data/gencode.v49.annotation.gtf"
gene_name = "BRCA1"
pattern = f'gene_name "{gene_name}"'

reference = pl.scan_csv(
    path,
    separator="\t",
    has_header=False,
    comment_prefix="#",
    new_columns=GencodeConfig.GENCODE_COLS
).select(GencodeConfig.ESSENTIAL_COLS)

reference = reference.filter(
    pl.col("Additional_Key_Value_Pairs").str.contains(pattern)
).collect()

print(reference)