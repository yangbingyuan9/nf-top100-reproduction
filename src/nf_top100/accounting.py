"""Deterministic accounting derived independently from Supplementary Data 1-6."""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

from .config import CORE_ORDER, CORE_ENDPOINTS, FIXED_2024_COMPLEMENT_PRODUCTION_T, TL_BOUNDS
from .indicators import quality_indicators
from .io import find_column, numeric_series


def assign_tl_group(value: float) -> str:
    if value <= 2.5:
        return "G1"
    if value <= 3.0:
        return "G2"
    if value <= 3.5:
        return "G3"
    if value <= 4.0:
        return "G4"
    return "G5"


def latest_cohort(data1: dict[str, pd.DataFrame]) -> pd.DataFrame:
    records = data1["Five_year_records"].copy()
    records["period"] = records["Five-year period"].astype(str).str.replace("–", "-", regex=False)
    cohort = records.loc[records["period"].eq("2020-2024")].copy()
    if len(cohort) != 100:
        raise ValueError(f"Locked cohort must contain 100 records, found {len(cohort)}")
    cohort["ASFIS code"] = cohort["ASFIS code"].astype(str)
    cohort["tl"] = pd.to_numeric(cohort["Assigned ecological TL"], errors="raise")
    cohort["production_t"] = pd.to_numeric(cohort["Mean annual production (t live weight)"], errors="raise")
    cohort["tl_group"] = cohort["tl"].map(assign_tl_group)
    return cohort


def historical_summary(data1: dict[str, pd.DataFrame]) -> pd.DataFrame:
    records = data1["Five_year_records"].copy()
    records["production"] = pd.to_numeric(records["Mean annual production (t live weight)"], errors="raise")
    records["tl"] = pd.to_numeric(records["Assigned ecological TL"], errors="raise")
    records["share_code"] = records["TL assignment code"].astype(str).isin(["D1", "D2", "M1"])
    grouped = records.groupby("Five-year period", sort=False)
    out = grouped.agg(
        number_of_items=("ASFIS code", "nunique"),
        production_t=("production", "sum"),
        weighted_tl_num=("production", lambda s: float(np.nan)),
    ).reset_index()
    out["production_weighted_tl"] = grouped.apply(
        lambda frame: np.average(frame["tl"], weights=frame["production"]), include_groups=False
    ).to_numpy()
    out["d1_d2_m1_share"] = grouped.apply(
        lambda frame: frame.loc[frame["share_code"], "production"].sum() / frame["production"].sum(),
        include_groups=False,
    ).to_numpy()
    return out[["Five-year period", "number_of_items", "production_t", "production_weighted_tl", "d1_d2_m1_share"]]


def base_items(data: dict[str, dict[str, pd.DataFrame]]) -> pd.DataFrame:
    cohort = latest_cohort(data["data1"])
    harvest = data["data3"]["Harvest_item_summary"].copy()
    fcr = data["data4"]["FCR_item_summary"].copy()
    edible = data["data6"]["Item_summary"].copy()

    harvest["harvest_mass_g"] = numeric_series(harvest, ["Reference harvest mass (g/fish)"])
    fcr["fcr"] = numeric_series(fcr, ["Formulated-feed scenario FCR (kg feed/kg fish; 90% DM target)"])
    edible["ep"] = numeric_series(edible, ["Reference product fraction (0-1)", "Reference product fraction (0–1)"])
    edible["product_mass_g"] = numeric_series(edible, ["Reference product mass (g/fish)"])

    result = cohort[["Rank", "ASFIS code", "FAO item name", "FAO scientific / taxon label", "tl", "tl_group", "production_t"]].merge(
        harvest[["ASFIS code", "harvest_mass_g"]], on="ASFIS code", how="left", validate="one_to_one"
    )
    result = result.merge(fcr[["ASFIS code", "fcr"]], on="ASFIS code", how="left", validate="one_to_one")
    result = result.merge(edible[["ASFIS code", "ep", "product_mass_g"]], on="ASFIS code", how="left", validate="one_to_one")
    result["feed_g_per_100g_fish"] = 100.0 * result["fcr"]
    if len(result) != 100 or result["ASFIS code"].duplicated().any():
        raise ValueError("Base item table failed key integrity checks")
    return result


def edible_outputs(item_summary: pd.DataFrame) -> pd.DataFrame:
    frame = item_summary.copy()
    frame["ASFIS code"] = frame["ASFIS code"].astype(str)
    out = pd.DataFrame({"ASFIS code": frame["ASFIS code"]})
    out["PROTEIN"] = numeric_series(frame, ["Protein (source-defined crude protein)"])
    out["EAA10"] = numeric_series(frame, ["EAA10 (10 listed amino acids including arginine)", "EAA10"]) / 1000.0
    out["LIPID"] = numeric_series(frame, ["Total lipid (source-defined crude lipid)"])
    epa = numeric_series(frame, ["EPA (20:5 n-3)"])
    dha = numeric_series(frame, ["DHA (22:6 n-3)"])
    out["EPA_DHA"] = (epa + dha) * 1000.0

    vit_a_ug = numeric_series(frame, ["Vitamin A, source-defined RAE/retinol/official A"])
    vit_d_ug = numeric_series(frame, ["Vitamin D, source-defined D3/total D"])
    vit_e_mg = numeric_series(frame, ["Vitamin E (α-tocopherol or source-defined equivalent)", "Vitamin E (alpha-tocopherol or source-defined equivalent)"])
    out["ADE"] = vit_a_ug / 1000.0 + vit_d_ug / 1000.0 + vit_e_mg

    b1 = numeric_series(frame, ["Thiamin (vitamin B1)", "Thiamin (B1)"])
    b2 = numeric_series(frame, ["Riboflavin (vitamin B2)", "Riboflavin (B2)"])
    b3 = numeric_series(frame, ["Niacin (vitamin B3; not niacin equivalents)", "Niacin (B3; not niacin equivalents)"])
    b5 = numeric_series(frame, ["Pantothenic acid (vitamin B5)", "Pantothenic acid (B5)"])
    b6 = numeric_series(frame, ["Vitamin B6"])
    folate_ug = numeric_series(frame, ["Folate (vitamin B9)", "Folate (B9)"])
    b12_ug = numeric_series(frame, ["Vitamin B12"])
    out["B_VITAMINS"] = b1 + b2 + b3 + b5 + b6 + folate_ug / 1000.0 + b12_ug / 1000.0

    magnesium = numeric_series(frame, ["Magnesium"])
    calcium = numeric_series(frame, ["Calcium"])
    potassium = numeric_series(frame, ["Potassium"])
    sodium = numeric_series(frame, ["Sodium"])
    phosphorus = numeric_series(frame, ["Phosphorus"])
    out["MACRO"] = magnesium + calcium + potassium + sodium + phosphorus

    iron = numeric_series(frame, ["Iron"])
    zinc = numeric_series(frame, ["Zinc"])
    selenium_ug = numeric_series(frame, ["Selenium"])
    out["TRACE"] = iron + zinc + selenium_ug / 1000.0
    return out


def stage_weighted_specifications(data5: dict[str, pd.DataFrame]) -> pd.DataFrame:
    requirements = data5["Stage_requirements"].copy()
    assignment = data5["Stage_assignment"].copy()
    dictionary = data5["Nutrient_dictionary"].copy()

    requirements["Complete specification value"] = pd.to_numeric(requirements["Complete specification value"], errors="coerce")
    assignment["Harvest reference (g)"] = pd.to_numeric(assignment["Harvest reference (g)"], errors="raise")
    assignment["Calibrated lower (g)"] = pd.to_numeric(assignment["Calibrated lower (g)"], errors="coerce")
    assignment["Calibrated upper (g; blank=open)"] = pd.to_numeric(assignment["Calibrated upper (g; blank=open)"], errors="coerce")
    assignment["Include in market scenario (0/1)"] = pd.to_numeric(assignment["Include in market scenario (0/1)"], errors="raise")

    upper = assignment["Calibrated upper (g; blank=open)"].fillna(assignment["Harvest reference (g)"])
    lower = assignment["Calibrated lower (g)"].fillna(0.0)
    active_upper = np.minimum(assignment["Harvest reference (g)"], upper)
    active_lower = np.maximum(0.0, lower)
    active_gain = np.maximum(0.0, active_upper - active_lower)
    active_gain = np.where(assignment["Include in market scenario (0/1)"].eq(1), active_gain, 0.0)
    assignment["computed_active_gain"] = active_gain
    assignment["computed_weight"] = assignment["computed_active_gain"] / assignment["Harvest reference (g)"]

    merged = requirements.merge(
        assignment[["Calibration ID", "Rank", "computed_weight"]],
        left_on="Stage ID",
        right_on="Calibration ID",
        how="left",
        validate="many_to_one",
    )
    if merged["computed_weight"].isna().any():
        raise ValueError("Stage requirements contain stages missing from Stage_assignment")
    merged["weighted_value"] = merged["computed_weight"] * merged["Complete specification value"]
    weighted = merged.groupby(["ASFIS code", "Nutrient code"], as_index=False).agg(
        weighted_concentration=("weighted_value", "sum"),
        stage_weight_total=("computed_weight", "sum"),
    )
    dictionary = dictionary[["Code", "Unit"]].rename(columns={"Code": "Nutrient code"})
    return weighted.merge(dictionary, on="Nutrient code", how="left", validate="many_to_one")


def reference_inputs(base: pd.DataFrame, data5: dict[str, pd.DataFrame]) -> tuple[pd.DataFrame, pd.DataFrame]:
    weighted = stage_weighted_specifications(data5)
    merged = weighted.merge(base[["ASFIS code", "feed_g_per_100g_fish"]], on="ASFIS code", how="left", validate="many_to_one")
    unit = merged["Unit"].astype(str).str.lower()
    concentration = pd.to_numeric(merged["weighted_concentration"], errors="raise")
    feed = merged["feed_g_per_100g_fish"]
    factors = unit.map({"%": 0.01, "mg/kg": 0.001, "ug/kg": 0.001, "iu/kg": 0.001})
    if factors.isna().any():
        raise ValueError(f"Unsupported nutrient units {sorted(merged.loc[factors.isna(), 'Unit'].unique())}")
    merged["input_value"] = feed * concentration * factors
    wide = merged.pivot(index="ASFIS code", columns="Nutrient code", values="input_value")
    wide.index = wide.index.astype(str)

    aggregate = pd.DataFrame(index=wide.index)
    aggregate["PROTEIN"] = wide["PA03"]
    aggregate["EAA10"] = wide[["AA01", "AA02", "AA03", "AA04", "AA05", "AA06", "AA07", "AA08", "AA09", "AA10"]].sum(axis=1)
    aggregate["LIPID"] = wide["PA04"]
    aggregate["EPA_DHA"] = (wide["FA07"] + wide["FA08"]) * 1000.0
    aggregate["ADE"] = wide["V101"] + wide["V111"] / 1000.0 + wide["V12"]
    aggregate["B_VITAMINS"] = wide[["V02", "V03", "V04", "V05", "V06", "V07", "V08"]].sum(axis=1)
    aggregate["MACRO"] = wide[["M01", "M02", "M03", "M05", "M06"]].sum(axis=1) * 1000.0
    aggregate["TRACE"] = wide[["M09", "M11", "M12"]].sum(axis=1)
    aggregate["PA11_CARB"] = wide["PA11"]
    return aggregate.reset_index(names="ASFIS code"), wide.reset_index(names="ASFIS code")


def parse_reference_exclusions(item_provenance: pd.DataFrame) -> pd.DataFrame:
    column = find_column(item_provenance, ["Reference-excluded nutrients"])
    values = item_provenance[column].astype(str).str.strip()
    result = pd.DataFrame({"ASFIS code": item_provenance["ASFIS code"].astype(str)})
    for endpoint in CORE_ORDER:
        result[endpoint] = True

    endpoint_patterns = {
        "PROTEIN": [r"protein", r"pa03"],
        "EAA10": [r"eaa10", r"essential amino", r"indispensable amino"],
        "LIPID": [r"total lipid", r"crude lipid", r"pa04"],
        "EPA_DHA": [r"epa", r"dha", r"omega-3", r"n-3"],
        "ADE": [r"vitamin a", r"vitamin d", r"vitamin e", r"vit_a", r"vit_d", r"vit_e", r"vitamin_a", r"vitamin_d", r"vitamin_e", r"ade"],
        "B_VITAMINS": [r"b vitamin", r"thiamin", r"riboflavin", r"niacin", r"pantothenic", r"pyridoxine", r"folate", r"b12"],
        "MACRO": [r"macromineral", r"calcium", r"phosphorus", r"sodium", r"potassium", r"magnesium"],
        "TRACE": [r"trace", r"iron", r"zinc", r"selenium"],
    }
    for index, value in values.items():
        text = value.lower()
        if text in {"", "n.a.", "na", "none", "—", "-", "not reported"}:
            continue
        for endpoint, patterns in endpoint_patterns.items():
            if any(re.search(pattern, text) for pattern in patterns):
                result.loc[index, endpoint] = False
    return result


def deterministic_accounts(
    data: dict[str, dict[str, pd.DataFrame]],
    ediaas_coefficient_path: Path | None = None,
) -> dict[str, pd.DataFrame]:
    base = base_items(data)
    outputs = edible_outputs(data["data2"]["Item_summary"])
    aggregate_inputs, wide_inputs = reference_inputs(base, data["data5"])
    exclusions = parse_reference_exclusions(data["data6"]["Item_provenance"])
    quality = quality_indicators(data["data2"]["Item_summary"], ediaas_coefficient_path)

    accounts = base.merge(outputs, on="ASFIS code", how="left", suffixes=("", "_output"), validate="one_to_one")
    accounts = accounts.merge(quality, on="ASFIS code", how="left", validate="one_to_one")
    accounts = accounts.merge(aggregate_inputs, on="ASFIS code", how="left", suffixes=("", "_input"), validate="one_to_one")
    accounts = accounts.merge(exclusions, on="ASFIS code", how="left", suffixes=("", "_eligible"), validate="one_to_one")

    for endpoint in CORE_ORDER:
        output = pd.to_numeric(accounts[endpoint], errors="coerce")
        input_value = pd.to_numeric(accounts[f"{endpoint}_input"], errors="coerce")
        ep = pd.to_numeric(accounts["ep"], errors="coerce")
        accounts[f"{endpoint}_output_whole"] = output * ep
        accounts[f"{endpoint}_recovery"] = output * ep / input_value
        eligible = accounts[f"{endpoint}_eligible"].fillna(True).astype(bool)
        finite = output.gt(0) & input_value.gt(0) & ep.gt(0) & np.isfinite(output) & np.isfinite(input_value) & np.isfinite(ep)
        accounts[f"{endpoint}_valid"] = eligible & finite

    targets = outputs[CORE_ORDER].mean(numeric_only=True).rename("target").reset_index().rename(columns={"index": "endpoint"})
    targets["n"] = len(outputs)

    target_map = targets.set_index("endpoint")["target"]
    for endpoint in CORE_ORDER:
        target = target_map.loc[endpoint]
        accounts[f"{endpoint}_required_input"] = target * accounts[f"{endpoint}_input"] / (accounts[endpoint] * accounts["ep"])

    historical = historical_summary(data["data1"])
    return {
        "items": accounts,
        "raw_inputs": wide_inputs,
        "aggregate_inputs": aggregate_inputs,
        "targets": targets,
        "quality_indicators": quality,
        "historical_summary": historical,
    }


def endpoint_group_summary(items: pd.DataFrame) -> pd.DataFrame:
    records: list[dict] = []
    for endpoint in CORE_ORDER:
        valid = items.loc[items[f"{endpoint}_valid"]].copy()
        for group, frame in valid.groupby("tl_group", sort=True):
            recovery = frame[f"{endpoint}_recovery"]
            outputs = frame[f"{endpoint}_output_whole"]
            inputs = frame[f"{endpoint}_input"]
            weights = frame["production_t"]
            records.append(
                {
                    "endpoint": endpoint,
                    "group": group,
                    "n": len(frame),
                    "output_mean": frame[endpoint].mean(),
                    "input_mean": inputs.mean(),
                    "recovery_equal_mean": recovery.mean(),
                    "recovery_pooled": outputs.sum() / inputs.sum(),
                    "recovery_production_weighted": np.average(outputs / inputs, weights=weights),
                }
            )
    return pd.DataFrame(records)


def fixed_target_summary(items: pd.DataFrame, targets: pd.DataFrame) -> pd.DataFrame:
    records: list[dict] = []
    target_map = targets.set_index("endpoint")["target"]
    for endpoint in CORE_ORDER:
        valid = items.loc[items[f"{endpoint}_valid"]].copy()
        required = valid[f"{endpoint}_required_input"]
        for group, frame in valid.groupby("tl_group", sort=True):
            records.append(
                {
                    "endpoint": endpoint,
                    "target": target_map.loc[endpoint],
                    "group": group,
                    "valid_n": len(frame),
                    "required_input_mean": frame[f"{endpoint}_required_input"].mean(),
                    "required_input_median": frame[f"{endpoint}_required_input"].median(),
                }
            )
    return pd.DataFrame(records)


def expansion_baseline(data: dict[str, dict[str, pd.DataFrame]], items: pd.DataFrame) -> dict[str, float]:
    annual = data["data1"]["Annual_records"].copy()
    annual["Year"] = pd.to_numeric(annual["Year"], errors="raise")
    annual = annual.loc[annual["Year"].eq(2024)].copy()
    annual["ASFIS code"] = annual["ASFIS code"].astype(str)
    cohort_codes = set(items["ASFIS code"])
    annual = annual.loc[annual["ASFIS code"].isin(cohort_codes)].copy()
    annual["production_t"] = pd.to_numeric(annual["Aquaculture production (t live weight)"], errors="raise")
    merged = annual[["ASFIS code", "production_t"]].merge(items[["ASFIS code", "ep"]], on="ASFIS code", how="left", validate="one_to_one")
    if len(merged) != 98:
        raise ValueError(f"Expected 98 cohort items in annual 2024 records, found {len(merged)}")
    intersection_whole = merged["production_t"].sum()
    intersection_edible = (merged["production_t"] * merged["ep"]).sum()
    complement = pd.DataFrame(
        {"ASFIS code": list(FIXED_2024_COMPLEMENT_PRODUCTION_T), "production_t": list(FIXED_2024_COMPLEMENT_PRODUCTION_T.values())}
    ).merge(items[["ASFIS code", "ep"]], on="ASFIS code", how="left", validate="one_to_one")
    if len(complement) != 2 or complement["ep"].isna().any():
        raise ValueError("The fixed-2024 complement must contain MUF and NGR with edible-product fractions")
    complement_whole = complement["production_t"].sum()
    complement_edible = (complement["production_t"] * complement["ep"]).sum()
    whole_baseline = intersection_whole + complement_whole
    edible_baseline = intersection_edible + complement_edible
    return {
        "whole_baseline_t": whole_baseline,
        "edible_baseline_t": edible_baseline,
        "delta_whole_t": 0.2 * whole_baseline,
        "delta_edible_t": 0.2 * edible_baseline,
        "n_items": len(merged) + len(complement),
        "annual_intersection_whole_t": intersection_whole,
        "annual_intersection_edible_t": intersection_edible,
        "fixed_complement_whole_t": complement_whole,
        "fixed_complement_edible_t": complement_edible,
        "fixed_complement_items": sorted(FIXED_2024_COMPLEMENT_PRODUCTION_T),
    }


def expansion_accounts(items: pd.DataFrame, targets: pd.DataFrame, baseline: dict[str, float], target_sets: dict[str, list[str]] | None = None) -> pd.DataFrame:
    if target_sets is None:
        target_sets = {"all_eight": CORE_ORDER, "protein_epa_trace": ["PROTEIN", "EPA_DHA", "TRACE"]}
    target_map = targets.set_index("endpoint")["target"]
    records: list[dict] = []
    for set_name, endpoints in target_sets.items():
        eligible_mask = pd.Series(True, index=items.index)
        for endpoint in endpoints:
            eligible_mask &= items[f"{endpoint}_valid"]
        eligible = items.loc[eligible_mask].copy()
        for group, frame in eligible.groupby("tl_group", sort=True):
            ep_harmonic = len(frame) / (1.0 / frame["ep"]).sum()
            multipliers = {}
            for endpoint in endpoints:
                group_mean = frame.loc[frame[f"{endpoint}_valid"], endpoint].mean()
                multipliers[endpoint] = target_map.loc[endpoint] / group_mean
            binding = max(multipliers, key=multipliers.get)
            m = multipliers[binding]
            required_edible = baseline["delta_edible_t"] * m
            required_whole = required_edible / ep_harmonic
            records.append(
                {
                    "target_set": set_name,
                    "group": group,
                    "n_common_eligible": len(frame),
                    "ep_equal_item_harmonic": ep_harmonic,
                    "binding_endpoint": binding,
                    "output_multiplier_m": m,
                    "required_edible_increment_t": required_edible,
                    "required_whole_increment_t": required_whole,
                    "required_vs_nominal": required_whole / baseline["delta_whole_t"],
                }
            )
            for endpoint in endpoints:
                records[-1][f"{endpoint}_m_edible"] = multipliers[endpoint]
    return pd.DataFrame(records)


def quality_account_placeholder() -> pd.DataFrame:
    return pd.DataFrame({"status": ["pending"], "detail": ["Quality-constrained LP is implemented in the optimization module and validated separately."]})
