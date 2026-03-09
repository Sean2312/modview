class GencodeReference:
    INITIAL_COLS: list[str] = [
            "Chromosome", "Annotation_Source", "Feature_Type",
            "Start", "End", "Score(not used)", "Strand",
            "Genomic_Phase", "Additional_Key_Value_Pairs"
        ]
    REDUCED_COLS: list[str] = [
            "Chromosome", "Feature_Type", "Start",
            "End", "Strand", "Additional_Key_Value_Pairs"
        ]