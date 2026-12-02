"""Shared file names, constants and endpoint definitions."""

from pathlib import Path

DEFAULT_DATA_DIR = Path(r"C:\Users\Bingyuan\Desktop\Data")
DEFAULT_REPORT_DIR = Path("reports")
DEFAULT_OUTPUT_DIR = Path("outputs")

DATA_FILES = {
    "data1": "Supplementary_Data_1_1995-2024_Five-year_Top100_item_FishBase_ecological_TL.xlsx",
    "data2": "Supplementary_Data_2_2020-2024_Top100_item_Edible_Nutritional_Compositions.xlsx",
    "data3": "Supplementary_Data_3_Harvest_Mass_of_Top100_Farmed_Items.xlsx",
    "data4": "Supplementary_Data_4_Formulated_Feed_Scenario_FCR_Top100_Items.xlsx",
    "data5": "Supplementary_Data_5_Estimated_Top100_Farmed_Items_Nutritional_Requirements_Various_Stages.xlsx",
    "data6": "Supplementary_Data_6_Top100_Farmed_Items_Edible_Portions.xlsx",
}

TABLE_FILES = {
    "table1": "Supplementary_Table_1_Nutritional_Indicators_TL_Groups.xlsx",
    "table2": "Supplementary_Table_2_Top100_Nutrient_Inputs_and_TL_Statistics.xlsx",
    "table3": "Supplementary_Table_3_Top100_Farmed_Items_Nutrient_Retention_Efficiency_and_Statistics.xlsx",
    "table4": "Supplementary_Table_4_Eight_Core_Fixed_Targets_and_TL_Statistics.xlsx",
    "table5": "Supplementary_Table_5_Required_Production_and_Reference_Input_Accounts_Under_Expansion_Scenarios.xlsx",
}

HEADER_ROWS = {
    ("data1", "Five_year_summary"): 5,
    ("data1", "Five_year_records"): 4,
    ("data1", "Annual_summary"): 4,
    ("data1", "Annual_records"): 4,
    ("data2", "Item_summary"): 4,
    ("data2", "Nutrient_records"): 4,
    ("data2", "Definitions"): 4,
    ("data3", "Harvest_item_summary"): 5,
    ("data4", "FCR_item_summary"): 5,
    ("data5", "Stage_requirements"): 5,
    ("data5", "Item_index"): 5,
    ("data5", "Stage_assignment"): 5,
    ("data5", "Nutrient_dictionary"): 5,
    ("data6", "Item_summary"): 5,
    ("data6", "Item_provenance"): 5,
    ("table2", "Statistical_results"): 5,
    ("table2", "Item_calculations"): 5,
    ("table2", "Item_context"): 5,
    ("table3", "Statistical results"): 2,
    ("table3", "Accounting detail"): 2,
    ("table4", "TL statistics"): 2,
    ("table4", "Target results"): 2,
    ("table4", "Item context"): 2,
    ("table5", "Scenario overview"): 2,
    ("table5", "All-eight account"): 2,
    ("table5", "Group composition"): 2,
    ("table5", "Quality scenarios"): 2,
    ("table5", "Source provenance"): 2,
}

TL_BOUNDS = {
    "G1": (None, 2.5),
    "G2": (2.5, 3.0),
    "G3": (3.0, 3.5),
    "G4": (3.5, 4.0),
    "G5": (4.0, None),
}

CORE_ORDER = [
    "PROTEIN",
    "EAA10",
    "LIPID",
    "EPA_DHA",
    "ADE",
    "B_VITAMINS",
    "MACRO",
    "TRACE",
]

CORE_ENDPOINTS = {
    "PROTEIN": {
        "label": "Protein",
        "unit": "g per 100 g edible portion",
        "output_kind": "g",
        "input_codes": ["PA03"],
        "input_unit": "g per 100 g whole fish",
    },
    "EAA10": {
        "label": "EAA10",
        "unit": "g per 100 g edible portion",
        "output_kind": "mg_to_g",
        "input_codes": ["AA01", "AA02", "AA03", "AA04", "AA05", "AA06", "AA07", "AA08", "AA09", "AA10"],
        "input_unit": "g per 100 g whole fish",
    },
    "LIPID": {
        "label": "Total lipid",
        "unit": "g per 100 g edible portion",
        "output_kind": "g",
        "input_codes": ["PA04"],
        "input_unit": "g per 100 g whole fish",
    },
    "EPA_DHA": {
        "label": "EPA+DHA",
        "unit": "mg per 100 g edible portion",
        "output_kind": "g_to_mg_pair",
        "input_codes": ["FA07", "FA08"],
        "input_unit": "mg per 100 g whole fish",
    },
    "ADE": {
        "label": "Vitamins A+D+E",
        "unit": "mg per 100 g edible portion",
        "output_kind": "vitamin_mg",
        "input_codes": ["V101", "V111", "V12"],
        "input_unit": "mg per 100 g whole fish",
    },
    "B_VITAMINS": {
        "label": "B vitamins",
        "unit": "mg per 100 g edible portion",
        "output_kind": "b_vitamin_mg",
        "input_codes": ["V02", "V03", "V04", "V05", "V06", "V07", "V08"],
        "input_unit": "mg per 100 g whole fish",
    },
    "MACRO": {
        "label": "Macrominerals",
        "unit": "mg per 100 g edible portion",
        "output_kind": "mineral_mg",
        "input_codes": ["M01", "M02", "M03", "M05", "M06"],
        "input_unit": "mg per 100 g whole fish",
    },
    "TRACE": {
        "label": "Trace elements",
        "unit": "mg per 100 g edible portion",
        "output_kind": "trace_mg",
        "input_codes": ["M09", "M11", "M12"],
        "input_unit": "mg per 100 g whole fish",
    },
}

EXPECTED_GROUP_COUNTS = {"G1": 19, "G2": 16, "G3": 17, "G4": 25, "G5": 23}
EXPECTED_ALL8_COMMON_COUNTS = {"G1": 19, "G2": 14, "G3": 16, "G4": 25, "G5": 23}

FIXED_2024_COMPLEMENT_PRODUCTION_T = {
    "MUF": 5933.99257432757,
    "NGR": 896.1244256711188,
}
FIXED_2024_COMPLEMENT_NOTE = (
    "Annual Top-100 absence is not zero production. MUF and NGR belong to the locked "
    "2020-2024 cohort and enter the fixed-2024 baseline through the strict source ledger."
)

EXPECTED_ANCHORS = {
    "tl_1995_1999": 2.762840923872744,
    "tl_2020_2024": 2.881703774844901,
    "epa_dha_recovery_g1_mean": 0.599200892583371,
    "epa_dha_recovery_g5_mean": 0.22034914484430726,
    "all8_g1_required_vs_nominal": 2.56042856272341,
    "all8_g2_required_vs_nominal": 2.34293325378948,
    "all8_g4_required_vs_nominal": 1.21854543363957,
    "delta_whole_t": 13198805.622,
    "delta_edible_t": 6722890.3038512,
}

TOLERANCE = {
    "strict": 1e-8,
    "stored": 1e-5,
    "display": 5e-4,
}
