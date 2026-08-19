from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = ROOT / "data" / "raw"
PROCESSED_DIR = ROOT / "data" / "processed"
FIGURES_DIR = ROOT / "outputs" / "figures"

SOURCE_URLS = {
    "expression": (
        "https://discover.nci.nih.gov/cellminer/download/processeddataset/"
        "nci60_RNA__5_Platform_Gene_Transcript_Average_z_scores.zip"
    ),
    "drug_activity": (
        "https://discover.nci.nih.gov/cellminer/download/processeddataset/"
        "DTP_NCI60_ZSCORE.zip"
    ),
    "cell_metadata": (
        "https://discover.nci.nih.gov/cellminer/samples/"
        "NCI60_CELL_LINE_METADATA.txt"
    ),
}

RAW_FILES = {
    "expression": RAW_DIR / "expression.zip",
    "drug_activity": RAW_DIR / "drug_activity.zip",
    "cell_metadata": RAW_DIR / "cell_metadata.txt",
}

GENE_PANEL = {
    "TYMS": "Primary 5-FU pathway target",
    "DPYD": "5-FU catabolism",
    "TYMP": "Fluoropyrimidine activation",
    "UMPS": "Fluoropyrimidine activation",
    "TK1": "Pyrimidine salvage",
    "DHFR": "Methotrexate target",
    "RRM1": "Deoxynucleotide synthesis",
    "DCK": "Nucleoside analog activation",
    "SLC29A1": "Nucleoside transport",
}

DRUG_PANEL = {
    19893: "Fluorouracil",
    27640: "Floxuridine",
    740: "Methotrexate",
    63878: "Cytarabine",
    752: "6-Thioguanine",
    755: "6-Mercaptopurine",
    613327: "Gemcitabine",
}

TISSUE_ORDER = [
    "Breast",
    "Central nervous system",
    "Colon",
    "Leukemia",
    "Melanoma",
    "Non-small cell lung",
    "Ovarian",
    "Prostate",
    "Renal",
]

TISSUE_COLORS = {
    "Breast": "#D1495B",
    "Central nervous system": "#6C5B7B",
    "Colon": "#2A9D8F",
    "Leukemia": "#E9C46A",
    "Melanoma": "#264653",
    "Non-small cell lung": "#457B9D",
    "Ovarian": "#E76F51",
    "Prostate": "#7A9E7E",
    "Renal": "#8D6A9F",
}
