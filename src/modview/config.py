
class ModkitConfig:
        MODKIT_COLS: list[str] = [
            "Chromosome", "Start", "End", "Modified_Base_Code", "Score",
            "Strand", "Start_dup", "End_dup", "Color", "Coverage",
            "Percent_Modified", "Nmod", "Ncanonical", "Nother",
            "Ndelete", "Nfail", "Ndiff", "Nnocall"
        ]    
        ESSENTIAL_COLS: list[str] = [
            "Chromosome", "Start", "End",
            "Modified_Base_Code", "Score", "Percent_Modified"
        ]

class GencodeConfig:
    GENCODE_COLS: list[str] = [
            "Chromosome", "Annotation_Source", "Feature_Type",
            "Start", "End", "Score(not used)", "Strand",
            "Genomic_Phase", "Additional_Key_Value_Pairs"
        ]
    ESSENTIAL_COLS: list[str] = [
            "Chromosome", "Feature_Type", "Start",
            "End", "Strand", "Additional_Key_Value_Pairs"
        ]