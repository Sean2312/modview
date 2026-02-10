class ModkitConfig:
        MODKIT_COLS: list[str] = [
            "Chromosome", "Start", "End", "Modified_Base_Code", "Score",
            "Strand", "Start_dup", "End_dup", "Color", "Coverage",
            "Percent_Modified", "Nmod", "Ncanonical", "Nother",
            "Ndelete", "Nfail", "Ndiff", "Nnocall"
        ]    
        ESSENTIAL_COLS: list[str] = [
            "Chromosome", "Start", "End",
            "Modified_Base_Code", "Score", 
            "Strand", "Percent_Modified"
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

MODIFICATION_COLORS = {
    "a": ["m6A", "#003f5c"],
    "69426": ["Am", "#58508d"],
    "17596": ["Ino", "#8a508f"],
    "17802": ["pseU", "#bc5090"],
    "19227": ["Um", "#de5a79"],
    "19229": ["Gm", "#ff6361"],
    "19228": ["Cm", "#ff8531"],
    "m": ["m5C", "#ffa600"]
}

NUCLEOTIDE_COLORS = {
    "A" : "green",
    "T" : "red",
    "C" : "blue",
    "G" : "orange"
}

WINDOW_SIZE = 400