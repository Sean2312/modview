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

def _initialize_modview(reference: pl.DataFrame, mode: str) -> tuple[str, str, int, int, list[tuple[int, int]]]:
    """
    Extracts data about the target gene or transcript to popualte the ModView object.

    
    :param reference:
        Reference 
    :type reference: pl.DataFrame
    :return: Beschreibung
    :rtype: tuple[str, str, int, int, list[tuple[int, int]]]
    """

    if mode.startswith("chr"):
        # Mode is of type "chrX:int:int"
        chromosome = mode.split(":")[0]
        start = int(mode.split(":")[1])
        end = int(mode.split(":")[2])
        name = f"{chr}:{start}-{end}"
    else: 

        row = reference.filter(pl.col("Feature_Type") == f"{mode}")
        if row.is_empty():
            raise ValueError(f"No transcript-level annotation found")
    
        if mode == "gene":
            name = (
                row["Additional_Key_Value_Pairs"]
                .str.extract(r'gene_name "([^"]+)"')
                .item()
            )
        else: 
            name = (
                row["Additional_Key_Value_Pairs"]
                .str.extract(r'transcript_id "([^"]+)"')
                .item()
            )
        
        chromosome = row["Chromosome"].item()
    
        start = int(row["Start"].min())
        end = int(row["End"].max())

    exon_rows = reference.filter(pl.col("Feature_Type") == "exon")
    if exon_rows.is_empty():
        raise ValueError("No exons found")
        
    exon_ranges = [
        (int(row[0]), int(row[1]))
        for row in exon_rows.select(["Start", "End"]).unique().iter_rows()
    ]
        
    exon_ranges.sort()
    merged_exons = _merge_overlapping_intervals(exon_ranges)

    return chromosome, name, start, end, merged_exons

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
