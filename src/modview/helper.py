import polars as pl
import re

def _select_essential_columns(bed_file: pl.DataFrame) -> pl.DataFrame:
    """
    Select only essential columns from a polars DataFrame.

    :param df:
        Raw polars DataFrame loaded from BED file.
    :returns:
        A DataFrame containing only essential columns:
        'Chromosome', 'Start', 'End', 'Modified_Base_Code', 'Score', 'Percent_Modified'.
    """

    essential_cols = ["Chromosome", "Start", "End", "Modified_Base_Code", "Score", "Percent_Modified"]
    available_essential = [col for col in essential_cols if col in bed_file.columns]

    return bed_file.select(available_essential)

def _extract_gene_data(reference: pl.DataFrame) -> tuple[str, str, int, int, list[tuple[int, int]]]:
    """
    Extracts data about the gene to populate the ModView object.
    Ectracted data: chromosome, gene_start, gene_end, exon_ranges.

    :returns:
        chromosome, gene_name, gene_start, gene_end and a list of exon_start and exon_end tuples.
    """

    gene_row = reference.filter(pl.col("Feature_Type") == "gene")
    if gene_row.is_empty():
        raise ValueError("No gene-level annotation found")

    gene_name = (
        gene_row["Additional_Key_Value_Pairs"]
        .str.extract(r'gene_name "([^"]+)"')
        .item()
    )

    gene_start = int(gene_row["Start"].min())
    # Convert to zero-based since annotation is done on zero-based dataframes
    gene_start_zero_based = gene_start - 1 
    gene_end = int(gene_row["End"].max())

    chromosome = gene_row["Chromosome"].item()

    exon_rows = reference.filter(pl.col("Feature_Type") == "exon")
    if exon_rows.is_empty():
        raise ValueError("No exons found")
        
    exon_ranges = [
        (int(row[0]), int(row[1]))
        for row in exon_rows.select(["Start", "End"]).unique().iter_rows()
    ]
        
    exon_ranges.sort()
    merged_exons = _merge_overlapping_intervals(exon_ranges)

    return chromosome, gene_name, gene_start_zero_based, gene_end, merged_exons

def _merge_overlapping_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """
    Merges overlapping exon intervals.

    :param intervals:
        Exon intervals of a specific gene.
    :returns: 
        List of merged exon intervals. 
    """

    if not intervals: 
        return []
    
    merged = [intervals[0]]

    for current_start, current_end in intervals[1:]:
        last_start, last_end = merged[-1]

        if current_start <= last_end:
            merged[-1] = (last_start, max(last_end, current_end))
        else: 
            merged.append((current_start, current_end))

    return merged
