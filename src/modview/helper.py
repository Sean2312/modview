import polars as pl
import re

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
