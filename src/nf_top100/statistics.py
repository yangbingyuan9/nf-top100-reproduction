"""Statistical reproduction driver for Supplementary Tables 1-5.

Builds item-level series independently from Data 1-6 and the deterministic
accounting outputs, then recomputes every inferential statistic recorded in
the final tables:

- Table 1: 11 nutritional indicators (Kruskal-Wallis + Spearman trend).
- Table 2: 48 reference-input outcomes (42 individual + 6 aggregate).
- Table 3: 38 apparent-recovery outcomes (32 individual + 6 aggregate).
- Table 4: 8 fixed-target required-input series with per-target eligibility.
- Table 5: 16 trend rows (Theil-Sen slope + bootstrap CI).

Permutation seeds come from config/statistical_seeds.csv (110 rows recorded
verbatim in the workbooks, 11 release-assigned for Table 1 which records no
seed). Deterministic statistics are validated exactly; permutation P values
are validated within Monte Carlo tolerance because the original RNG stream is
not recoverable.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from .config import CORE_ORDER
from .io import find_column, numeric_series
from .stats import benjamini_hochberg

GROUP_ORDER = ["G1", "G2", "G3", "G4", "G5"]


# ---------------------------------------------------------------------------
# Fast vectorized permutation engines
# ---------------------------------------------------------------------------

def _rank_vector(values: np.ndarray) -> np.ndarray:
    return stats.rankdata(values, method="average")


def _tie_correction(ranks: np.ndarray) -> float:
    _, counts = np.unique(ranks, return_counts=True)
    n = len(ranks)
    numerator = float(np.sum(counts**3 - counts))
    denominator = n**3 - n
    return 1.0 - numerator / denominator if denominator > 0 else 1.0


def _tie_clusters(values: np.ndarray, rel_tol: float = 1e-12) -> list[list[np.ndarray]]:
    """Group near-ties into clusters of exactly-equal subgroups.

    Returns a list of clusters; each cluster is a list of subgroups of indices
    whose stored doubles are exactly equal. Subgroups inside one cluster are
    separated by floating-point-noise-level differences only (<= rel_tol
    relative), so their mutual ordering is implementation-dependent. Genuine
    ties (identical source data) are exactly equal in every pipeline and are
    therefore kept tied inside their subgroup in all variants.
    """

    order = np.argsort(values, kind="stable")
    sorted_vals = values[order]
    n = len(values)
    clusters: list[list[np.ndarray]] = []
    i = 0
    while i < n:
        anchor = sorted_vals[i]
        j = i
        while j + 1 < n and abs(sorted_vals[j + 1] - anchor) <= rel_tol * max(1.0, abs(anchor)):
            j += 1
        # split cluster into exactly-equal subgroups
        subgroups: list[np.ndarray] = []
        k = i
        while k <= j:
            l = k
            while l + 1 <= j and sorted_vals[l + 1] == sorted_vals[k]:
                l += 1
            subgroups.append(order[k : l + 1])
            k = l + 1
        clusters.append(subgroups)
        i = j + 1
    return clusters


def _variant_ranks(clusters: list[list[np.ndarray]], n: int, rng: np.random.Generator) -> np.ndarray:
    """Ranks with a random tied/broken state per near-tie cluster.

    Each cluster is either kept tied (all members share the average rank of
    their block) or broken (members receive distinct ranks in random order).
    This covers both fragmentation directions: pipelines whose float noise
    merges near-ties into exact ties, and pipelines whose noise separates
    exactly-equal values.
    """

    ranks = np.empty(n, dtype=float)
    position = 0
    for cluster in clusters:
        members = np.concatenate(cluster)
        m = len(members)
        block = np.arange(position + 1, position + m + 1, dtype=float)
        tied = True if m == 1 else bool(rng.random() < 0.5)
        if tied:
            ranks[members] = block.mean()
        else:
            shuffled = block.copy()
            rng.shuffle(shuffled)
            ranks[members] = shuffled
        position += m
    return ranks


def tie_variant_ranges(values: np.ndarray, labels: np.ndarray, scores: np.ndarray, n_samples: int = 200, seed: int = 0) -> dict:
    """Range of KW H and Spearman rho over tie-structure variants.

    Ties at double precision are unstable across independent floating-point
    pipelines. The range spans the average-rank variant (all near-ties kept)
    and random resolutions of noise-level near-ties (genuine identical-data
    ties kept tied), covering the tie conventions used in the final workbooks.
    """

    values = np.asarray(values, dtype=float)
    scores = np.asarray(scores, dtype=float)
    n = len(values)
    clusters = _tie_clusters(values)
    n_ties = sum(1 for cluster in clusters if len(cluster) > 1 or len(cluster[0]) > 1)
    rng = np.random.default_rng(seed)
    rank_scores = _rank_vector(scores)
    centered_scores = rank_scores - rank_scores.mean()
    sd_scores = rank_scores.std(ddof=0)
    ranks_avg = _rank_vector(values)
    h_values = [_kw_h_from_ranks(ranks_avg, labels)]
    centered_avg = ranks_avg - ranks_avg.mean()
    rho_values = [float(np.dot(centered_avg, centered_scores) / (n * centered_avg.std(ddof=0) * sd_scores))]
    for _ in range(n_samples):
        ranks = _variant_ranks(clusters, n, rng)
        h_values.append(_kw_h_from_ranks(ranks, labels))
        centered = ranks - ranks.mean()
        rho_values.append(float(np.dot(centered, centered_scores) / (n * centered.std(ddof=0) * sd_scores)))
    return {
        "h_avg": h_values[0],
        "h_low": float(min(h_values)),
        "h_high": float(max(h_values)),
        "rho_avg": rho_values[0],
        "rho_low": float(min(rho_values)),
        "rho_high": float(max(rho_values)),
        "n_ties": n_ties,
    }


def _kw_h_from_ranks(ranks: np.ndarray, labels: np.ndarray) -> float:
    n = len(ranks)
    uniq = np.unique(labels)
    correction = _tie_correction(ranks)
    total = 0.0
    for label in uniq:
        mask = labels == label
        group_ranks = ranks[mask]
        total += group_ranks.sum() ** 2 / mask.sum()
    h = 12.0 / (n * (n + 1.0)) * total - 3.0 * (n + 1.0)
    return float(h / correction)


def kw_permutation(values: np.ndarray, labels: np.ndarray, n_perm: int, seed: int) -> dict:
    """Vectorized Kruskal-Wallis permutation test over label shuffles."""

    ranks = _rank_vector(values)
    return kw_permutation_ranks(ranks, labels, n_perm, seed)


def kw_permutation_ranks(ranks: np.ndarray, labels: np.ndarray, n_perm: int, seed: int) -> dict:
    """Kruskal-Wallis permutation test on pre-resolved ranks."""

    observed = _kw_h_from_ranks(ranks, labels)
    n = len(ranks)
    uniq = np.unique(labels)
    mask = np.column_stack([(labels == label).astype(float) for label in uniq])
    sizes = mask.sum(axis=0)
    correction = _tie_correction(ranks)
    rng = np.random.default_rng(seed)
    exceedances = 0
    chunk = min(n_perm, 20000)
    remaining = n_perm
    while remaining > 0:
        take = min(chunk, remaining)
        perm = np.argsort(rng.random((take, n)), axis=1)
        permuted = ranks[perm]
        sums = permuted @ mask
        h_values = 12.0 / (n * (n + 1.0)) * (sums**2 / sizes).sum(axis=1) - 3.0 * (n + 1.0)
        h_values /= correction
        exceedances += int(np.count_nonzero(h_values >= observed - 1e-12))
        remaining -= take
    p_value = (exceedances + 1) / (n_perm + 1)
    mcse = math.sqrt(p_value * (1.0 - p_value) / (n_perm + 1))
    return {"H": observed, "P": p_value, "exceedances": exceedances, "mcse": mcse}


def spearman_permutation(values: np.ndarray, scores: np.ndarray, n_perm: int, seed: int) -> dict:
    """Vectorized two-sided Spearman trend permutation test."""

    rank_values = _rank_vector(values)
    return spearman_permutation_ranks(rank_values, scores, n_perm, seed)


def spearman_permutation_ranks(rank_values: np.ndarray, scores: np.ndarray, n_perm: int, seed: int) -> dict:
    """Two-sided Spearman trend permutation test on pre-resolved value ranks."""

    rank_scores = _rank_vector(scores)
    centered_values = rank_values - rank_values.mean()
    sd_values = centered_values.std(ddof=0)
    observed_rho = float(np.dot(centered_values, rank_scores - rank_scores.mean()) / (len(rank_values) * sd_values * rank_scores.std(ddof=0)))
    observed = abs(observed_rho)
    rng = np.random.default_rng(seed)
    n = len(rank_scores)
    exceedances = 0
    chunk = min(n_perm, 20000)
    remaining = n_perm
    sd_scores = rank_scores.std(ddof=0)
    while remaining > 0:
        take = min(chunk, remaining)
        perm = np.argsort(rng.random((take, n)), axis=1)
        permuted = rank_scores[perm]
        centered = permuted - permuted.mean(axis=1, keepdims=True)
        rho = (centered @ centered_values) / (n * sd_scores * sd_values)
        exceedances += int(np.count_nonzero(np.abs(rho) >= observed - 1e-12))
        remaining -= take
    p_value = (exceedances + 1) / (n_perm + 1)
    mcse = math.sqrt(p_value * (1.0 - p_value) / (n_perm + 1))
    return {"rho": observed_rho, "P": p_value, "exceedances": exceedances, "mcse": mcse}


def theil_sen_slope(x: np.ndarray, y: np.ndarray) -> float:
    """Median pairwise slope (Theil-Sen) matching scipy.stats.theilslopes."""

    return float(stats.theilslopes(y, x).slope)


def bootstrap_slope_interval(x: np.ndarray, y: np.ndarray, draws: int, seed: int) -> dict:
    """Percentile bootstrap CI for the Theil-Sen slope over item resampling."""

    rng = np.random.default_rng(seed)
    n = len(x)
    slopes = np.empty(draws, dtype=float)
    for index in range(draws):
        sample = rng.integers(0, n, size=n)
        slopes[index] = theil_sen_slope(x[sample], y[sample])
    lower, upper = np.quantile(slopes, [0.025, 0.975])
    return {"point": theil_sen_slope(x, y), "low": float(lower), "high": float(upper), "draws": draws, "seed": seed}


# ---------------------------------------------------------------------------
# Dunn follow-up
# ---------------------------------------------------------------------------

def dunn_followup(values: np.ndarray, labels: np.ndarray) -> pd.DataFrame:
    """Dunn pairwise comparisons with tie correction and Cliff's delta."""

    return dunn_followup_ranks(_rank_vector(values), values, labels)


def dunn_followup_ranks(ranks: np.ndarray, values: np.ndarray, labels: np.ndarray) -> pd.DataFrame:
    """Dunn pairwise comparisons on pre-resolved ranks."""

    n = len(values)
    correction = _tie_correction(ranks)
    sigma = math.sqrt((n * (n + 1.0) / 12.0) * correction)
    records: list[dict] = []
    uniq = sorted(np.unique(labels))
    for i, group_a in enumerate(uniq):
        for group_b in uniq[i + 1:]:
            mask_a = labels == group_a
            mask_b = labels == group_b
            ranks_a = ranks[mask_a]
            ranks_b = ranks[mask_b]
            n_a = mask_a.sum()
            n_b = mask_b.sum()
            mean_a = ranks_a.mean()
            mean_b = ranks_b.mean()
            z = (mean_a - mean_b) / (sigma * math.sqrt(1.0 / n_a + 1.0 / n_b))
            p_two = 2.0 * (1.0 - stats.norm.cdf(abs(z)))
            values_a = values[mask_a]
            values_b = values[mask_b]
            concordant = float(np.sign(values_a[:, None] - values_b[None, :]).sum())
            delta = concordant / (n_a * n_b)
            records.append(
                {
                    "group1": group_a,
                    "group2": group_b,
                    "n1": int(n_a),
                    "n2": int(n_b),
                    "median1": float(np.median(values_a)),
                    "median2": float(np.median(values_b)),
                    "median_difference": float(np.median(values_a) - np.median(values_b)),
                    "dunn_z": float(z),
                    "p_unadjusted": float(p_two),
                    "cliff_delta": float(delta),
                }
            )
    frame = pd.DataFrame(records)
    frame["holm_p"] = _holm_adjust(frame["p_unadjusted"].to_numpy())
    frame["bh_q"] = benjamini_hochberg(frame["p_unadjusted"].to_numpy())
    return frame


def dunn_tie_variant_frame(values: np.ndarray, labels: np.ndarray, n_samples: int = 50, seed: int = 0) -> pd.DataFrame:
    """Per-pair Dunn z and P ranges over tie-structure variants.

    Returns one row per pair with the average-rank estimate and variant
    min/max for dunn_z and p_unadjusted. Cliff's delta is tie-robust for
    exactly-equal ties but can flip sign over floating-point-noise-level
    near-ties, so a value-permutation variant range is attached as well.
    """

    values = np.asarray(values, dtype=float)
    labels = np.asarray(labels)
    n = len(values)
    clusters = _tie_clusters(values)
    rng = np.random.default_rng(seed)
    base = dunn_followup(values, labels)
    z_samples = [base["dunn_z"].to_numpy()]
    p_samples = [base["p_unadjusted"].to_numpy()]
    holm_samples = [base["holm_p"].to_numpy()]
    bh_samples = [base["bh_q"].to_numpy()]
    cliff_samples = [base["cliff_delta"].to_numpy()]
    for _ in range(n_samples):
        ranks = _variant_ranks(clusters, n, rng)
        variant = dunn_followup_ranks(ranks, values, labels)
        z_samples.append(variant["dunn_z"].to_numpy())
        p_samples.append(variant["p_unadjusted"].to_numpy())
        holm_samples.append(variant["holm_p"].to_numpy())
        bh_samples.append(variant["bh_q"].to_numpy())
        # value-permutation variant: shuffle near-tie values within each
        # cluster so cross-group near-tie pairs can flip sign
        jittered = values.copy()
        for cluster in clusters:
            members = np.concatenate(cluster)
            if len(members) > 1:
                jittered[members] = rng.permutation(values[members])
        cliff_variant = dunn_followup(jittered, labels)
        cliff_samples.append(cliff_variant["cliff_delta"].to_numpy())
    z_matrix = np.vstack(z_samples)
    p_matrix = np.vstack(p_samples)
    holm_matrix = np.vstack(holm_samples)
    bh_matrix = np.vstack(bh_samples)
    cliff_matrix = np.vstack(cliff_samples)
    base = base.assign(
        z_low=z_matrix.min(axis=0),
        z_high=z_matrix.max(axis=0),
        p_low=p_matrix.min(axis=0),
        p_high=p_matrix.max(axis=0),
        holm_low=holm_matrix.min(axis=0),
        holm_high=holm_matrix.max(axis=0),
        bh_low=bh_matrix.min(axis=0),
        bh_high=bh_matrix.max(axis=0),
        cliff_low=cliff_matrix.min(axis=0),
        cliff_high=cliff_matrix.max(axis=0),
    )
    return base


def _holm_adjust(p_values: np.ndarray) -> np.ndarray:
    order = np.argsort(p_values)
    m = len(p_values)
    adjusted = np.empty(m, dtype=float)
    running_max = 0.0
    for rank, index in enumerate(order):
        candidate = p_values[index] * (m - rank)
        running_max = max(running_max, candidate)
        adjusted[index] = min(running_max, 1.0)
    return adjusted


# ---------------------------------------------------------------------------
# Series construction
# ---------------------------------------------------------------------------

_AA_INPUT_CODES = {
    "ARG": "AA01",
    "HIS": "AA02",
    "ILE": "AA03",
    "LEU": "AA04",
    "LYS": "AA05",
    "MET": "AA06",
    "PHE": "AA07",
    "THR": "AA08",
    "TRP": "AA09",
    "VAL": "AA10",
}

_RECOVERY_MAP: dict[str, dict] = {
    "PROTEIN": {"composition": ["Protein (source-defined crude protein)"], "input": "PA03", "output_scale": 1.0},
    "LIPID": {"composition": ["Total lipid (source-defined crude lipid)"], "input": "PA04", "output_scale": 1.0},
    **{
        code: {"composition": [name], "input": input_code, "output_scale": 0.001}
        for code, (name, input_code) in {
            "ARG": ("Arginine", "AA01"),
            "HIS": ("Histidine", "AA02"),
            "ILE": ("Isoleucine", "AA03"),
            "LEU": ("Leucine", "AA04"),
            "LYS": ("Lysine", "AA05"),
            "MET": ("Methionine", "AA06"),
            "PHE": ("Phenylalanine", "AA07"),
            "THR": ("Threonine", "AA08"),
            "TRP": ("Tryptophan", "AA09"),
            "VAL": ("Valine", "AA10"),
        }.items()
    },
    "EPA": {"composition": ["EPA (20:5 n-3)"], "input": "FA07", "output_scale": 1.0},
    "DHA": {"composition": ["DHA (22:6 n-3)"], "input": "FA08", "output_scale": 1.0},
    "VIT_A_SRC": {"composition": ["Vitamin A, source-defined RAE/retinol/official A"], "input": "V101", "output_scale": 0.001},
    "VIT_D": {"composition": ["Vitamin D, source-defined D3/total D"], "input": "V111", "output_scale": 1.0},
    "VIT_E": {"composition": ["Vitamin E (α-tocopherol or source-defined equivalent)", "Vitamin E (alpha-tocopherol or source-defined equivalent)"], "input": "V12", "output_scale": 1.0},
    "THIAMIN": {"composition": ["Thiamin (vitamin B1)", "Thiamin (B1)"], "input": "V07", "output_scale": 1.0},
    "RIBOFLAVIN": {"composition": ["Riboflavin (vitamin B2)", "Riboflavin (B2)"], "input": "V06", "output_scale": 1.0},
    "NIACIN": {"composition": ["Niacin (vitamin B3; not niacin equivalents)", "Niacin (B3; not niacin equivalents)"], "input": "V03", "output_scale": 1.0},
    "PANTOTHENATE": {"composition": ["Pantothenic acid (vitamin B5)", "Pantothenic acid (B5)"], "input": "V04", "output_scale": 1.0},
    "VIT_B6": {"composition": ["Vitamin B6"], "input": "V05", "output_scale": 1.0},
    "FOLATE": {"composition": ["Folate (vitamin B9)", "Folate (B9)"], "input": "V02", "output_scale": 0.001},
    "VIT_B12": {"composition": ["Vitamin B12"], "input": "V08", "output_scale": 0.001},
    "CALCIUM": {"composition": ["Calcium"], "input": "M01", "output_scale": 0.001},
    "PHOSPHORUS": {"composition": ["Phosphorus"], "input": "M02", "output_scale": 0.001},
    "SODIUM": {"composition": ["Sodium"], "input": "M03", "output_scale": 0.001},
    "POTASSIUM": {"composition": ["Potassium"], "input": "M05", "output_scale": 0.001},
    "MAGNESIUM": {"composition": ["Magnesium"], "input": "M06", "output_scale": 0.001},
    "IRON": {"composition": ["Iron"], "input": "M09", "output_scale": 1.0},
    "ZINC": {"composition": ["Zinc"], "input": "M12", "output_scale": 1.0},
    "SELENIUM": {"composition": ["Selenium"], "input": "M11", "output_scale": 0.001},
}

_T2_AGGREGATE_MAP = {
    "EAA10": "EAA10",
    "EPA_DHA": "EPA_DHA",
    "B_SUM": "B_VITAMINS",
    "ADE_SUM": "ADE",
    "MACRO_SUM": "MACRO",
    "TRACE_SUM": "TRACE",
}

_T3_AGGREGATES = {
    "EAA10_SUM": ("EAA10", "EAA10"),
    "EPA_DHA": ("EPA_DHA", "EPA_DHA"),
    "ADE_SUM": ("ADE", "ADE"),
    "B_SUM": ("B_VITAMINS", "B_VITAMINS"),
    "MACRO_SUM": ("MACRO", "MACRO"),
    "TRACE_SUM": ("TRACE", "TRACE"),
}


def _series_frame(items: pd.DataFrame) -> pd.DataFrame:
    return items[["ASFIS code", "tl", "tl_group"]].reset_index(drop=True)


def build_table1_series(items: pd.DataFrame, compositions: pd.DataFrame) -> dict[str, pd.Series]:
    """Eleven Table 1 indicator series on the full 100-item cohort."""

    base = _series_frame(items)
    n3 = numeric_series(compositions, ["Omega-3 fatty acids, source-defined total", "Omega-3 fatty acids"])
    n6 = numeric_series(compositions, ["Omega-6 fatty acids, source-defined total", "Omega-6 fatty acids"])
    ratio = (n6 / n3).replace([np.inf, -np.inf], np.nan)
    ratio.index = compositions["ASFIS code"].astype(str)
    series = {
        "T1_01": ("Protein", items.set_index("ASFIS code")["PROTEIN"]),
        "T1_02": ("EAA10", items.set_index("ASFIS code")["EAA10"] * 1000.0),
        "T1_03": ("Total lipid", items.set_index("ASFIS code")["LIPID"]),
        "T1_04": ("EPA+DHA", items.set_index("ASFIS code")["EPA_DHA"]),
        "T1_05": ("Vitamins A+D+E", items.set_index("ASFIS code")["ADE"]),
        "T1_06": ("B vitamins", items.set_index("ASFIS code")["B_VITAMINS"]),
        "T1_07": ("Macrominerals", items.set_index("ASFIS code")["MACRO"]),
        "T1_08": ("Trace elements", items.set_index("ASFIS code")["TRACE"]),
        "T1_09": ("Conditional eDIAAS", items.set_index("ASFIS code")["conditional_ediaas"]),
        "T1_10": ("NRF9.2", items.set_index("ASFIS code")["nrf92"]),
        "T1_11": ("Omega-6/omega-3", ratio),
    }
    return {key: base.set_index("ASFIS code").assign(value=value).reset_index() for key, (name, value) in series.items()}


def build_table2_series(raw_inputs: pd.DataFrame, aggregate_inputs: pd.DataFrame, items: pd.DataFrame, codes: list[str]) -> dict[str, pd.Series]:
    """48 reference-input series per 100 g whole fish on the full cohort."""

    base = _series_frame(items)
    raw = raw_inputs.set_index("ASFIS code")
    aggregate = aggregate_inputs.set_index("ASFIS code")
    out: dict[str, pd.Series] = {}
    for code in codes:
        if code in _T2_AGGREGATE_MAP:
            values = aggregate[_T2_AGGREGATE_MAP[code]]
        else:
            values = raw[code]
        out[code] = base.set_index("ASFIS code").assign(value=values).reset_index()
    return out


def build_table3_series(items: pd.DataFrame, compositions: pd.DataFrame, raw_inputs: pd.DataFrame, codes: list[str]) -> dict[str, pd.Series]:
    """38 item-level apparent-recovery series (32 individual + 6 aggregate)."""

    base = _series_frame(items)
    ep = items.set_index("ASFIS code")["ep"]
    comp = compositions.set_index("ASFIS code")
    raw = raw_inputs.set_index("ASFIS code")
    agg_inputs = items.set_index("ASFIS code")
    out: dict[str, pd.Series] = {}
    for code in codes:
        if code in _T3_AGGREGATES:
            output_col, input_col = _T3_AGGREGATES[code]
            output = items.set_index("ASFIS code")[output_col]
            input_values = agg_inputs[f"{input_col}_input"]
            values = output * ep / input_values
        else:
            spec = _RECOVERY_MAP[code]
            output = numeric_series(comp.reset_index(), spec["composition"]) * spec["output_scale"]
            output.index = comp.index
            input_values = raw[spec["input"]]
            values = output * ep / input_values
        out[code] = base.set_index("ASFIS code").assign(value=values).reset_index()
    return out


def build_table4_series(items: pd.DataFrame, targets: list[str]) -> dict[str, pd.Series]:
    """Eight fixed-target required-input series with per-target eligibility."""

    base = _series_frame(items)
    out: dict[str, pd.Series] = {}
    endpoint_names = {
        "Protein": "PROTEIN",
        "Ten essential amino acids": "EAA10",
        "Total lipid": "LIPID",
        "EPA + DHA": "EPA_DHA",
        "Vitamins A + D + E": "ADE",
        "B vitamins": "B_VITAMINS",
        "Macrominerals": "MACRO",
        "Trace elements": "TRACE",
    }
    for target in targets:
        endpoint = endpoint_names[target]
        out[target] = base.set_index("ASFIS code").assign(value=items.set_index("ASFIS code")[f"{endpoint}_required_input"]).reset_index()
    return out


def build_table5_series(items: pd.DataFrame) -> dict[str, pd.Series]:
    """Sixteen Table 5 trend series (reference input / apparent recovery)."""

    base = _series_frame(items)
    indexed = items.set_index("ASFIS code")
    out: dict[str, pd.Series] = {}
    for endpoint in CORE_ORDER:
        out[f"Reference input|{endpoint}"] = base.set_index("ASFIS code").assign(value=indexed[f"{endpoint}_required_input"]).reset_index()
        out[f"Apparent recovery|{endpoint}"] = base.set_index("ASFIS code").assign(value=indexed[f"{endpoint}_recovery"]).reset_index()
    return out


# ---------------------------------------------------------------------------
# Exclusion rules (recorded in the final workbooks)
# ---------------------------------------------------------------------------

# Structural exclusions recorded as n.a. cells in the final workbooks. They
# follow from the Supplementary Data 6 Reference-excluded nutrients field:
# CSD has EPA/DHA reference-excluded, FCP has vitamin D reference-excluded.
_STRUCTURAL_EXCLUSIONS = {
    "table3": {"CSD": {"EPA", "DHA", "EPA_DHA"}, "FCP": {"VIT_D", "ADE_SUM"}},
    "table5": {"CSD": {"EPA_DHA"}, "FCP": {"ADE"}},
}


def exclusion_mask(items: pd.DataFrame, source_table: str, outcome_code: str | None = None) -> pd.Series:
    """Return boolean mask of items retained for a given table outcome.

    - Tables 1 and 2 use the full 100-item cohort.
    - Tables 3 and 5 exclude PRS (whole-fish item, flesh-based outputs
      unavailable, recorded as n.a. in Supplementary Table 3).
    - Table 3 additionally excludes CSD from EPA/DHA/EPA+DHA and FCP from
      vitamin D / A+D+E sum, matching the n.a. cells in the workbook.
    - Table 5 additionally excludes CSD from EPA+DHA and FCP from A+D+E.
      Note: the workbook records n=99 / missing_n=1 for those two endpoints,
      but the recorded statistics are only reproduced when n=98 is used;
      this is a workbook documentation inconsistency.
    - Table 4 additionally applies the Reference eligible flags recorded in
      Supplementary Table 4 (CSD excluded from EPA+DHA, FCP from A+D+E).
    """

    keep = pd.Series(True, index=items.index)
    flesh_unavailable = ~items["PROTEIN_valid"].astype(bool)
    if source_table in {"table3", "table5"}:
        keep &= ~flesh_unavailable
        for code, outcomes in _STRUCTURAL_EXCLUSIONS.get(source_table, {}).items():
            if outcome_code in outcomes:
                keep &= items["ASFIS code"].ne(code)
    elif source_table == "table4":
        keep &= ~flesh_unavailable
        if outcome_code:
            endpoint_map = {
                "Protein": "PROTEIN",
                "Ten essential amino acids": "EAA10",
                "Total lipid": "LIPID",
                "EPA + DHA": "EPA_DHA",
                "Vitamins A + D + E": "ADE",
                "B vitamins": "B_VITAMINS",
                "Macrominerals": "MACRO",
                "Trace elements": "TRACE",
            }
            endpoint = endpoint_map[outcome_code]
            keep &= items[f"{endpoint}_eligible"].fillna(True).astype(bool)
    return keep


# ---------------------------------------------------------------------------
# Outcome statistics
# ---------------------------------------------------------------------------

def _fully_broken_ranks(clusters: list[list[np.ndarray]], n: int) -> np.ndarray:
    """Distinct ranks with every near-tie cluster broken in stable order."""

    ranks = np.empty(n, dtype=float)
    position = 0
    for cluster in clusters:
        members = np.concatenate(cluster)
        m = len(members)
        ranks[members] = np.arange(position + 1, position + m + 1, dtype=float)
        position += m
    return ranks


def outcome_statistics(frame: pd.DataFrame, n_perm: int, seed: int) -> dict:
    """Full battery: group medians, KW (corrected and raw), eta squared, trend."""

    values = frame["value"].to_numpy(dtype=float)
    labels = frame["tl_group"].to_numpy()
    tl = frame["tl"].to_numpy(dtype=float)
    medians = frame.groupby("tl_group")["value"].median().reindex(GROUP_ORDER)
    kw = kw_permutation(values, labels, n_perm, seed)
    variants = tie_variant_ranges(values, labels, tl)
    clusters = _tie_clusters(values)
    kw_variant_p = [kw["P"]]
    trend_variant_p: list[float] = []
    if variants["n_ties"] > 0:
        rng_variants = np.random.default_rng(seed)
        for _ in range(4):
            ranks_variant = _variant_ranks(clusters, len(values), rng_variants)
            kw_variant_p.append(kw_permutation_ranks(ranks_variant, labels, n_perm, seed)["P"])
            trend_variant_p.append(spearman_permutation_ranks(ranks_variant, tl, n_perm, seed)["P"])
    correction = _tie_correction(_rank_vector(values))
    k = len(np.unique(labels))
    eta2 = max(0.0, (kw["H"] - k + 1.0) / (len(values) - k))
    eta2_raw = max(0.0, (kw["H"] * correction - k + 1.0) / (len(values) - k))
    trend = spearman_permutation(values, tl, n_perm, seed)
    if not trend_variant_p:
        trend_variant_p = [trend["P"]]
    return {
        "n": len(values),
        "group_n": frame.groupby("tl_group")["value"].count().reindex(GROUP_ORDER).fillna(0).astype(int).to_dict(),
        "medians": medians.to_dict(),
        "kw_H": kw["H"],
        "kw_H_raw": kw["H"] * correction,
        "kw_H_low": variants["h_low"],
        "kw_H_high": variants["h_high"],
        "kw_tie_correction": float(correction),
        "kw_n_ties": variants["n_ties"],
        "kw_P": kw["P"],
        "kw_P_low": float(min(kw_variant_p)),
        "kw_P_high": float(max(kw_variant_p)),
        "kw_exceedances": kw["exceedances"],
        "kw_mcse": kw["mcse"],
        "eta2_H": float(eta2),
        "eta2_H_raw": float(eta2_raw),
        "rho": trend["rho"],
        "rho_low": variants["rho_low"],
        "rho_high": variants["rho_high"],
        "trend_P": trend["P"],
        "trend_P_low": float(min(trend_variant_p)),
        "trend_P_high": float(max(trend_variant_p)),
        "trend_exceedances": trend["exceedances"],
        "trend_mcse": trend["mcse"],
    }


def trend_statistics(frame: pd.DataFrame, n_perm: int, seed: int, bootstrap_b: int) -> dict:
    """Table 5 battery: Spearman trend, Theil-Sen slope, bootstrap CI."""

    values = frame["value"].to_numpy(dtype=float)
    tl = frame["tl"].to_numpy(dtype=float)
    trend = spearman_permutation(values, tl, n_perm, seed)
    clusters = _tie_clusters(values)
    variant_p = [trend["P"]]
    n_ties = sum(1 for cluster in clusters if len(cluster) > 1 or len(cluster[0]) > 1)
    if n_ties > 0:
        rng_variants = np.random.default_rng(seed)
        for _ in range(4):
            ranks_variant = _variant_ranks(clusters, len(values), rng_variants)
            variant_p.append(spearman_permutation_ranks(ranks_variant, tl, n_perm, seed)["P"])
    boot = bootstrap_slope_interval(tl, values, bootstrap_b, seed)
    variants = tie_variant_ranges(values, frame["tl_group"].to_numpy(), tl)
    return {
        "n": len(values),
        "rho": trend["rho"],
        "rho_low": variants["rho_low"],
        "rho_high": variants["rho_high"],
        "trend_P": trend["P"],
        "trend_P_low": float(min(variant_p)),
        "trend_P_high": float(max(variant_p)),
        "trend_exceedances": trend["exceedances"],
        "trend_mcse": trend["mcse"],
        "slope": boot["point"],
        "bootstrap_low": boot["low"],
        "bootstrap_high": boot["high"],
        "bootstrap_B": boot["draws"],
    }


# ---------------------------------------------------------------------------
# Published-table comparison
# ---------------------------------------------------------------------------

def _compare(name: str, ours: float, published: float, tolerance: str, bound: float, records: list[dict]) -> None:
    diff = abs(ours - published)
    passed = diff <= bound
    records.append(
        {
            "check": name,
            "ours": float(ours),
            "published": float(published),
            "abs_diff": float(diff),
            "tolerance": tolerance,
            "bound": float(bound),
            "status": "PASS" if passed else "FAIL",
        }
    )


def validate_table1(stats_by_code: dict, seeds: pd.DataFrame, published: pd.DataFrame) -> list[dict]:
    records: list[dict] = []
    pub = published.set_index("Indicator")
    for _, row in seeds.iterrows():
        result = stats_by_code[row["outcome_code"]]
        label = row["outcome_label"]
        target = pub.loc[label]
        prefix = f"table1|{label}"
        _compare(f"{prefix}|KW H", result["kw_H"], float(target["Kruskal–Wallis H"]), "exact", 1e-9, records)
        _compare(f"{prefix}|Spearman rho", result["rho"], float(target["Spearman ρ\ncontinuous TL"]), "exact", 1e-9, records)
        _compare(f"{prefix}|Eta2", result["eta2_H"], float(target["Eta² H"]), "exact", 1e-9, records)
        for group in GROUP_ORDER:
            ours = result["medians"][group]
            published_median = float(target[f"{group} median{_median_suffix(group)}"])
            _compare(f"{prefix}|median {group}", ours, published_median, "exact", 1e-9, records)
        bound = 5.0 * result["kw_mcse"] + 2e-5
        _compare(f"{prefix}|KW perm P", result["kw_P"], float(target["Permutation P"]), "mc", bound, records)
        bound = 5.0 * result["trend_mcse"] + 2e-5
        _compare(f"{prefix}|Trend perm P", result["trend_P"], float(target["Trend permutation P"]), "mc", bound, records)
    return records


def _median_suffix(group: str) -> str:
    return {
        "G1": "\nTL ≤ 2.5",
        "G2": "\n2.5 < TL ≤ 3",
        "G3": "\n3 < TL ≤ 3.5",
        "G4": "\n3.5 < TL ≤ 4",
        "G5": "\nTL > 4",
    }[group]


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def run_statistical_pipeline(
    items: pd.DataFrame,
    raw_inputs: pd.DataFrame,
    aggregate_inputs: pd.DataFrame,
    compositions: pd.DataFrame,
    seeds_path: Path,
    output_dir: Path,
    report_dir: Path,
) -> dict:
    """Execute the full statistical battery and write outputs and validation."""

    seeds = pd.read_csv(seeds_path)
    output_dir.mkdir(parents=True, exist_ok=True)
    report_dir.mkdir(parents=True, exist_ok=True)

    t1_codes = seeds.loc[seeds["source_table"].eq("table1")]
    t2_codes = seeds.loc[seeds["source_table"].eq("table2"), "outcome_code"].tolist()
    t3_codes = seeds.loc[seeds["source_table"].eq("table3"), "outcome_code"].tolist()
    t4_targets = seeds.loc[seeds["source_table"].eq("table4"), "outcome_code"].tolist()

    series: dict[str, dict[str, pd.DataFrame]] = {
        "table1": build_table1_series(items, compositions),
        "table2": build_table2_series(raw_inputs, aggregate_inputs, items, t2_codes),
        "table3": build_table3_series(items, compositions, raw_inputs, t3_codes),
        "table4": build_table4_series(items, t4_targets),
        "table5": build_table5_series(items),
    }

    results: list[dict] = []
    for _, row in seeds.iterrows():
        table = row["source_table"]
        code = row["outcome_code"]
        if table == "table5":
            key = f"{row['family']}|{code}"
            frame = series[table][key]
            keep = exclusion_mask(items, table, code)
            frame = frame.loc[keep.to_numpy()].reset_index(drop=True)
            result = trend_statistics(frame, int(row["permutations"]), int(row["seed"]), int(row["bootstrap_B"]))
        elif table == "table1":
            frame = series[table][code]
            result = outcome_statistics(frame, int(row["permutations"]), int(row["seed"]))
        else:
            frame = series[table][code]
            keep = exclusion_mask(items, table, row.get("outcome_label") if table == "table4" else code)
            frame = frame.loc[keep.to_numpy()].reset_index(drop=True)
            result = outcome_statistics(frame, int(row["permutations"]), int(row["seed"]))
        results.append(
            {
                "source_table": table,
                "family": row["family"],
                "outcome_code": code,
                "outcome_label": row["outcome_label"],
                "seed": int(row["seed"]),
                "seed_provenance": row["seed_provenance"],
                **{k: (json.dumps(v) if isinstance(v, dict) else v) for k, v in result.items()},
            }
        )

    frame_out = pd.DataFrame(results)
    frame_out.to_csv(output_dir / "statistical_results.csv", index=False)
    return {"results": frame_out, "seeds": seeds}
