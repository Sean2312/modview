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

class SpreadsheetConfig:
      SPREADSHEET_COLS: list[str] = [
            "mod_freq_diff", "pvalue", "id",
            "mod_freq_Infected", "mod_freq_Uninfected", 
            "positions", "Chromosome", "Start", "End", 
            "Strand", "mod_type", "padj", "neg_log_p"      
      ]

      ESSENTIAL_COLS: list[str] = [
            "mod_freq_diff", "pvalue", "id",
            "mod_freq_Infected", "mod_freq_Uninfected", 
            "positions", "Chromosome", "Start", "End", 
            "Strand", "mod_type", "padj", "neg_log_p" 
      ]

class SpreadsheetTranscriptomeConfig:
      SPREADSHEET_TRANSCRIPTOME_COLS: list[str] = [
            "mod_freq_diff", "pvalue", "id",
            "mod_freq_Infected", "mod_freq_Uninfected", 
            "Chromosome", "Start", "End", 
            "Strand", "mod_type", "positions", "padj", "neg_log_p"      
      ]

      ESSENTIAL_COLS: list[str] = [
            "mod_freq_diff", "pvalue", "id",
            "mod_freq_Infected", "mod_freq_Uninfected", 
            "Chromosome", "Start", "End", 
            "Strand", "mod_type","positions", "padj", "neg_log_p" 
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

MODIFICATION_TYPES = {
    "m6A": "#003f5c",
    "Am": "#58508d",
    "Ino": "#8a508f",
    "pseU": "#bc5090",
    "Um": "#de5a79",
    "Gm": "#ff6361",
    "Cm": "#ff8531",
    "m5C": "#ffa600"
}

NUCLEOTIDE_COLORS = {
    "A" : "green",
    "T" : "red",
    "C" : "blue",
    "G" : "orange"
}

WINDOW_SIZE = 10000