"""Derived conditional eDIAAS and adapted NRF9.2 quality indicators."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .io import numeric_series

NRF92_PARAMETERS = {
    "qualifying": {
        "PROTEIN": {"denominator": 50.0, "aliases": ["Protein (source-defined crude protein)"]},
        "CALCIUM": {"denominator": 1300.0, "aliases": ["Calcium"]},
        "IRON": {"denominator": 18.0, "aliases": ["Iron"]},
        "POTASSIUM": {"denominator": 4700.0, "aliases": ["Potassium"]},
        "MAGNESIUM": {"denominator": 420.0, "aliases": ["Magnesium"]},
        "SELENIUM": {"denominator": 55.0, "aliases": ["Selenium"]},
        "VIT_A_SRC": {"denominator": 900.0, "aliases": ["Vitamin A, source-defined RAE/retinol/official A"]},
        "VIT_D": {"denominator": 20.0, "aliases": ["Vitamin D, source-defined D3/total D"]},
        "N3_TOTAL": {"denominator": 1.6, "aliases": ["Omega-3 fatty acids, source-defined or modelled total"]},
    },
    "limiting": {
        "SFA": {"denominator": 20.0, "aliases": ["Saturated fatty acids"]},
        "SODIUM": {"denominator": 2300.0, "aliases": ["Sodium"]},
    },
}

EDIAAS_REFERENCE_PATTERN = {
    "histidine": {"reference": 15.0, "aliases": ["Histidine"]},
    "isoleucine": {"reference": 30.0, "aliases": ["Isoleucine"]},
    "leucine": {"reference": 59.0, "aliases": ["Leucine"]},
    "lysine": {"reference": 45.0, "aliases": ["Lysine"]},
    "sulfur_amino_acids": {"reference": 22.0, "aliases": ["Sulfur amino acids (Met+Cys)"]},
    "aromatic_amino_acids": {"reference": 30.0, "aliases": ["Aromatic amino acids (Phe+Tyr)"]},
    "threonine": {"reference": 23.0, "aliases": ["Threonine"]},
    "tryptophan": {"reference": 6.0, "aliases": ["Tryptophan"]},
    "valine": {"reference": 39.0, "aliases": ["Valine"]},
}


def adapted_nrf92(item_summary: pd.DataFrame) -> pd.DataFrame:
    """Calculate adapted NRF9.2 using Data 2 Definitions parameters."""

    frame = item_summary.copy()
    result = pd.DataFrame({"ASFIS code": frame["ASFIS code"].astype(str)})
    qualifying = pd.Series(0.0, index=result.index, dtype=float)
    limiting = pd.Series(0.0, index=result.index, dtype=float)
    component_scores = {}
    for code, parameter in NRF92_PARAMETERS["qualifying"].items():
        value = numeric_series(frame, parameter["aliases"])
        score = np.minimum(value / parameter["denominator"] * 100.0, 100.0)
        component_scores[f"NRF92_{code}"] = score
        qualifying += score
    for code, parameter in NRF92_PARAMETERS["limiting"].items():
        value = numeric_series(frame, parameter["aliases"])
        score = value / parameter["denominator"] * 100.0
        component_scores[f"NRF92_{code}"] = score
        limiting += score
    result["nrf92"] = qualifying - limiting
    for code, score in component_scores.items():
        result[code] = score.to_numpy()
    return result


def ediaas_unscaled(item_summary: pd.DataFrame) -> pd.DataFrame:
    """Calculate undigested amino-acid ratios and the limiting category."""

    frame = item_summary.copy()
    protein = numeric_series(frame, ["Protein (source-defined crude protein)"])
    result = pd.DataFrame({"ASFIS code": frame["ASFIS code"].astype(str)})
    ratios = []
    for category, parameter in EDIAAS_REFERENCE_PATTERN.items():
        amino = numeric_series(frame, parameter["aliases"])
        ratio = amino / protein / parameter["reference"]
        result[f"ediaas_ratio_{category}"] = ratio
        ratios.append(ratio.rename(category))
    ratio_frame = pd.concat(ratios, axis=1)
    result["ediaas_min_ratio"] = ratio_frame.min(axis=1) * 100.0
    result["ediaas_limiting_category"] = ratio_frame.idxmin(axis=1)
    result["protein_g_per_100g"] = protein
    return result


def load_digestibility_coefficients(path: Path) -> pd.DataFrame:
    """Load explicit item-specific conditional digestibility parameters."""

    frame = pd.read_csv(path, keep_default_na=False)
    required = {"ASFIS code", "digestibility_coefficient"}
    missing = required - set(frame.columns)
    if missing:
        raise ValueError(f"Digestibility coefficient file is missing {sorted(missing)}")
    frame["ASFIS code"] = frame["ASFIS code"].astype(str)
    frame["digestibility_coefficient"] = pd.to_numeric(frame["digestibility_coefficient"], errors="raise")
    if frame["ASFIS code"].duplicated().any():
        raise ValueError("Digestibility coefficient file contains duplicate ASFIS codes")
    return frame


def conditional_ediaas(item_summary: pd.DataFrame, coefficients: pd.DataFrame) -> pd.DataFrame:
    """Calculate conditional eDIAAS using explicit external digestibility parameters."""

    result = ediaas_unscaled(item_summary).merge(coefficients, on="ASFIS code", how="left", validate="one_to_one")
    if len(result) != 100 or result["digestibility_coefficient"].isna().any():
        raise ValueError("Conditional eDIAAS requires one coefficient for every locked cohort item")
    result["conditional_ediaas"] = result["ediaas_min_ratio"] * result["digestibility_coefficient"]
    return result


def quality_indicators(item_summary: pd.DataFrame, coefficient_path: Path | None = None) -> pd.DataFrame:
    """Return both quality indicators on the complete 100-item quality cohort."""

    nrf = adapted_nrf92(item_summary)
    if coefficient_path is None:
        result = nrf
        result["conditional_ediaas"] = np.nan
        result["digestibility_coefficient"] = np.nan
        result["ediaas_limiting_category"] = "pending_external_coefficient"
        return result
    ediaas = conditional_ediaas(item_summary, load_digestibility_coefficients(coefficient_path))
    return nrf.merge(ediaas, on="ASFIS code", how="left", validate="one_to_one")
