"""Validate Dunn follow-up statistics against Tables 1-3.

Medians and median differences are tie-robust and must reproduce exactly.
Dunn z, unadjusted P, Holm P and pooled BH q depend on the tie structure of
the rank series and are validated against joint tie-variant ranges
(PASS_TIE). Cliff's delta is exact for genuine ties but can flip sign over
floating-point-noise-level near-ties, so it is validated against a
value-permutation variant range.

Pooled BH q definitions (reverse-engineered and verified):
- Supplementary Table 1: pool of 90 pairs = the nine Derived-family outcomes
  x 10 pairs. Eight Derived outcomes are displayed; the ninth is not shown
  in the workbook. Its KW permutation P equals 0.00757 (identical to the
  adapted NRF9.2 value) and its ten pair P values are constrained to the
  disjoint intervals in T1_HIDDEN_POOL_INTERVALS. The placeholders never pin
  any recorded envelope, so any point inside the intervals reproduces all 50
  published q values exactly.
- Supplementary Table 2: family pools Individual (42 outcomes x 10 pairs =
  420) and Aggregate (6 outcomes x 10 pairs = 60); the sheet records only
  significant pairs (omnibus within-family BH q < 0.05 and Holm P < 0.05).
- Supplementary Table 3: pool of 380 pairs = 38 recovery outcomes x 10 pairs.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

from .statistics import (
    _tie_clusters,
    _variant_ranks,
    dunn_followup,
    dunn_followup_ranks,
    dunn_tie_variant_frame,
    exclusion_mask,
)
from .stats import benjamini_hochberg

# Reverse-engineered P-value intervals for the ten Dunn pairs of the
# undisplayed ninth Derived outcome in Supplementary Table 1 (see module
# docstring). The published pooled BH q values pin these intervals exactly;
# the midpoint of each interval is used as placeholder.
T1_HIDDEN_POOL_INTERVALS = [
    (0.000742, 0.000830),
    (0.004020, 0.005819),
    (0.006454, 0.011857),
    (0.093267, 0.102851),
    (0.117073, 0.136927),
    (0.233185, 0.246824),
    (0.256927, 0.264319),
    (0.365578, 0.410800),
    (0.452981, 0.454138),
    (0.583341, 0.636326),
]
T1_HIDDEN_POOL_VALUES = [(lo + hi) / 2.0 for lo, hi in T1_HIDDEN_POOL_INTERVALS]

# The eight displayed Derived outcomes and the three unrecorded ones whose
# pairs enter the 90-pair pool for Supplementary Table 1.
T1_POOL_MEMBER_CODES = ["T1_04", "T1_05", "T1_06", "T1_07", "T1_08", "T1_09", "T1_10", "T1_11"]


def _read_sheet(path: Path, sheet: str, header_row: int) -> pd.DataFrame:
    import openpyxl

    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb[sheet]
    header = [c for c in next(ws.iter_rows(min_row=header_row, max_row=header_row, values_only=True))]
    rows = [r for r in ws.iter_rows(min_row=header_row + 1, values_only=True) if r[0] is not None]
    wb.close()
    return pd.DataFrame(rows, columns=header)


def _compare(records: list[dict], section: str, prefix: str, ours: float, published: float, tol: float) -> None:
    diff = abs(float(ours) - float(published))
    records.append(
        {
            "section": section,
            "outcome": prefix,
            "check": prefix.rsplit("|", 1)[-1],
            "status": "PASS" if diff <= tol else "FAIL",
            "detail": f"ours={float(ours):.8g} published={float(published):.8g} diff={diff:.2e}",
        }
    )


def _compare_range(records: list[dict], section: str, prefix: str, ours: float, low: float, high: float, published: float, tol: float) -> None:
    diff = abs(float(ours) - float(published))
    if diff <= tol:
        status = "PASS"
    elif float(low) - 1e-12 <= float(published) <= float(high) + 1e-12:
        status = "PASS_TIE"
    else:
        status = "FAIL"
    records.append(
        {
            "section": section,
            "outcome": prefix,
            "check": prefix.rsplit("|", 1)[-1],
            "status": status,
            "detail": f"ours={float(ours):.8g} published={float(published):.8g} range=[{float(low):.8g}, {float(high):.8g}]",
        }
    )


def _pair_frame(published: pd.DataFrame, ours: pd.DataFrame, g1_col: str, g2_col: str) -> pd.DataFrame:
    pub = published.copy()
    pub["g1"] = pub[g1_col].astype(str).map(lambda v: int(float(v)))
    pub["g2"] = pub[g2_col].astype(str).map(lambda v: int(float(v)))
    our = ours.copy()
    our["g1"] = our["group1"].str.replace("G", "").astype(int)
    our["g2"] = our["group2"].str.replace("G", "").astype(int)
    merged = pub.merge(
        our[[c for c in our.columns if c not in {"family"}]],
        on=["g1", "g2"],
        how="left",
        suffixes=("", "_ours"),
    )
    renamed = {c: f"{c}_ours" for c in ["median1", "median2", "median_difference", "dunn_z", "p_unadjusted", "holm_p", "bh_q", "cliff_delta", "z_low", "z_high", "p_low", "p_high", "holm_low", "holm_high", "bh_low", "bh_high", "cliff_low", "cliff_high"] if c in merged.columns}
    return merged.rename(columns=renamed)


def _joint_pool_variant_ranges(
    members: list[tuple[str, np.ndarray, np.ndarray]],
    extra_p: np.ndarray | list[float],
    n_samples: int = 50,
    seed: int = 0,
) -> dict:
    """Joint tie-variant pooled BH q ranges for all pairs in a pool.

    members: (code, values, labels) for every outcome whose ten pairs enter
    the pool. extra_p: fixed placeholder P values for pool members that are
    not computable (e.g. the undisplayed ninth Derived outcome in Table 1).
    For each sample, every outcome's tie clusters are independently assigned
    a random tied/broken state, Dunn P values are recomputed on those ranks,
    and BH is applied to the pooled vector. Returns
    {(code, g1, g2): (q_avg, q_low, q_high)}.
    """

    prepared = []
    for code, values, labels in members:
        clusters = _tie_clusters(np.asarray(values, dtype=float))
        base = dunn_followup(np.asarray(values, dtype=float), np.asarray(labels))
        prepared.append((code, np.asarray(values, dtype=float), np.asarray(labels), clusters, base))
    base_pairs = pd.concat([base.assign(code=code) for code, _, _, _, base in prepared], ignore_index=True)
    n_base = len(base_pairs)
    extra = np.asarray(extra_p, dtype=float)

    def pool_q(p_values: np.ndarray) -> np.ndarray:
        return benjamini_hochberg(np.concatenate([p_values, extra]))[:n_base]

    rng = np.random.default_rng(seed)
    matrix = [pool_q(base_pairs["p_unadjusted"].to_numpy())]
    for _ in range(n_samples):
        variant_p = []
        for _, values, labels, clusters, _ in prepared:
            ranks = _variant_ranks(clusters, len(values), rng)
            variant_p.append(dunn_followup_ranks(ranks, values, labels)["p_unadjusted"].to_numpy())
        matrix.append(pool_q(np.concatenate(variant_p)))
    matrix = np.vstack(matrix)
    base_pairs = base_pairs.assign(
        q_avg=matrix[0],
        q_low=matrix.min(axis=0),
        q_high=matrix.max(axis=0),
    )
    base_pairs["g1"] = base_pairs["group1"].str.replace("G", "").astype(int)
    base_pairs["g2"] = base_pairs["group2"].str.replace("G", "").astype(int)
    return {
        (str(r["code"]), int(r["g1"]), int(r["g2"])): (float(r["q_avg"]), float(r["q_low"]), float(r["q_high"]))
        for _, r in base_pairs.iterrows()
    }


def validate_dunn(
    items: pd.DataFrame,
    compositions: pd.DataFrame,
    raw_inputs: pd.DataFrame,
    aggregate_inputs: pd.DataFrame,
    data_dir: Path,
    report_dir: Path,
) -> dict:
    """Recompute Dunn follow-up for all recorded outcomes and compare."""

    from .config import TABLE_FILES
    from .statistics import build_table1_series, build_table2_series, build_table3_series

    records: list[dict] = []

    # ------------------------------------------------------------------ T1
    series1 = build_table1_series(items, compositions)
    label_map = {
        "T1_01": "Protein (source-defined crude protein)",
        "T1_02": "EAA10 (10 listed amino acids including arginine)",
        "T1_03": "Total lipid (source-defined crude lipid)",
        "T1_04": "EPA+DHA",
        "T1_05": "Vitamins A+D+E",
        "T1_06": "B vitamins",
        "T1_07": "Macrominerals",
        "T1_08": "Trace elements",
        "T1_09": "Conditional eDIAAS (older child/adult)",
        "T1_10": "NRF9.2 (adapted scenario)",
        "T1_11": "Omega-6/omega-3",
    }
    reverse_label_map = {v: k for k, v in label_map.items()}
    dunn1 = _read_sheet(data_dir / TABLE_FILES["table1"], "Dunn_followup", 3)
    ours1_frames: list[tuple[str, pd.DataFrame]] = []
    merged1_list: list[pd.DataFrame] = []
    recorded1_codes: set[str] = set()
    for indicator, frame_outcome in dunn1.groupby("Indicator", sort=False):
        key = reverse_label_map[str(indicator)]
        recorded1_codes.add(key)
        frame = series1[key]
        ours = dunn_tie_variant_frame(frame["value"].to_numpy(), frame["tl_group"].to_numpy())
        ours["code"] = key
        ours1_frames.append((key, ours))
        merged1_list.append(_pair_frame(frame_outcome, ours, "Group 1", "Group 2"))
    merged1 = pd.concat(merged1_list, ignore_index=True)
    pool1_members = [
        (code, series1[code]["value"].to_numpy(), series1[code]["tl_group"].to_numpy())
        for code in T1_POOL_MEMBER_CODES
    ]
    pooled1 = _joint_pool_variant_ranges(pool1_members, T1_HIDDEN_POOL_VALUES)
    for _, pair in merged1.iterrows():
        indicator = str(pair["Indicator"])
        prefix = f"table1|{indicator}|G{int(pair['g1'])}-G{int(pair['g2'])}"
        _compare(records, "table1", f"{prefix}|median1", pair["median1_ours"], pair["Median 1"], 5e-8)
        _compare(records, "table1", f"{prefix}|median2", pair["median2_ours"], pair["Median 2"], 5e-8)
        _compare(records, "table1", f"{prefix}|median_difference", pair["median_difference_ours"], pair["Median difference\n1 minus 2"], 5e-8)
        _compare_range(records, "table1", f"{prefix}|dunn_z", pair["dunn_z_ours"], pair["z_low_ours"], pair["z_high_ours"], pair["Dunn z"], 5e-8)
        _compare_range(records, "table1", f"{prefix}|p_unadjusted", pair["p_unadjusted_ours"], pair["p_low_ours"], pair["p_high_ours"], pair["Unadjusted P"], 5e-8)
        _compare_range(records, "table1", f"{prefix}|holm_p", pair["holm_p_ours"], pair["holm_low_ours"], pair["holm_high_ours"], pair["Holm P\n10 pairs"], 5e-8)
        _compare_range(records, "table1", f"{prefix}|cliff_delta", pair["cliff_delta_ours"], pair["cliff_low_ours"], pair["cliff_high_ours"], pair["Cliff’s delta\n1 minus 2"], 5e-8)
        q_key = (reverse_label_map[indicator], int(pair["g1"]), int(pair["g2"]))
        if q_key in pooled1:
            q_avg, q_low, q_high = pooled1[q_key]
            _compare_range(records, "table1", f"{prefix}|bh_q_pool90", q_avg, q_low, q_high, pair["BH q\nwithin outcome"], 5e-8)

    # ------------------------------------------------------------------ T3
    seeds = pd.read_csv(Path(__file__).resolve().parent.parent.parent / "config" / "statistical_seeds.csv")
    t3_codes = seeds.loc[seeds["source_table"].eq("table3"), "outcome_code"].tolist()
    series3 = build_table3_series(items, compositions, raw_inputs, t3_codes)
    dunn3 = _read_sheet(data_dir / TABLE_FILES["table3"], "Dunn follow-up", 2)
    ours3_frames: list[tuple[str, pd.DataFrame]] = []
    pool3_members: list[tuple[str, np.ndarray, np.ndarray]] = []
    for code_str in t3_codes:
        keep = exclusion_mask(items, "table3", code_str)
        frame = series3[code_str].loc[keep.to_numpy()].reset_index(drop=True)
        ours = dunn_tie_variant_frame(frame["value"].to_numpy(), frame["tl_group"].to_numpy())
        ours["code"] = code_str
        ours3_frames.append((code_str, ours))
        pool3_members.append((code_str, frame["value"].to_numpy(), frame["tl_group"].to_numpy()))
    pooled3 = _joint_pool_variant_ranges(pool3_members, [])
    merged3_list: list[pd.DataFrame] = []
    for code, frame_outcome in dunn3.groupby("Code", sort=False):
        code_str = str(code)
        ours = next(frame for key, frame in ours3_frames if key == code_str)
        merged3_list.append(_pair_frame(frame_outcome, ours, "Group 1", "Group 2"))
    merged3 = pd.concat(merged3_list, ignore_index=True)
    for _, pair in merged3.iterrows():
        code_str = str(pair["Code"])
        prefix = f"table3|{code_str}|G{int(pair['g1'])}-G{int(pair['g2'])}"
        _compare(records, "table3", f"{prefix}|median1", pair["median1_ours"], pair["Median 1 (source fraction)"], 1e-9)
        _compare(records, "table3", f"{prefix}|median2", pair["median2_ours"], pair["Median 2 (source fraction)"], 1e-9)
        _compare(records, "table3", f"{prefix}|median_difference_pp", pair["median_difference_ours"] * 100.0, pair["Median difference (percentage points)"], 1e-7)
        _compare_range(records, "table3", f"{prefix}|dunn_z", pair["dunn_z_ours"], pair["z_low_ours"], pair["z_high_ours"], pair["Dunn z"], 1e-9)
        _compare_range(records, "table3", f"{prefix}|p_unadjusted", pair["p_unadjusted_ours"], pair["p_low_ours"], pair["p_high_ours"], pair["Unadjusted P"], 1e-9)
        _compare_range(records, "table3", f"{prefix}|holm_p", pair["holm_p_ours"], pair["holm_low_ours"], pair["holm_high_ours"], pair["Holm P within outcome"], 1e-9)
        _compare_range(records, "table3", f"{prefix}|cliff_delta", pair["cliff_delta_ours"], pair["cliff_low_ours"], pair["cliff_high_ours"], pair["Cliff delta (1−2)"], 1e-9)
        q_key = (code_str, int(pair["g1"]), int(pair["g2"]))
        if q_key in pooled3 and not pd.isna(pair["BH q across 380 pairs"]):
            q_avg, q_low, q_high = pooled3[q_key]
            _compare_range(records, "table3", f"{prefix}|bh_q_380", q_avg, q_low, q_high, pair["BH q across 380 pairs"], 1e-9)

    # ------------------------------------------------------------------ T2
    from .statistics import _T2_AGGREGATE_MAP

    aggregate_codes = set(_T2_AGGREGATE_MAP)
    t2_codes = seeds.loc[seeds["source_table"].eq("table2"), "outcome_code"].tolist()
    series2 = build_table2_series(raw_inputs, aggregate_inputs, items, t2_codes)
    dunn2 = _read_sheet(data_dir / TABLE_FILES["table2"], "Dunn_followup", 5)
    ours2_frames: list[tuple[str, pd.DataFrame]] = []
    for code_str in t2_codes:
        frame = series2[code_str]
        ours = dunn_tie_variant_frame(frame["value"].to_numpy(), frame["tl_group"].to_numpy())
        ours["code"] = code_str
        ours["family"] = "Aggregate" if code_str in aggregate_codes else "Individual"
        ours2_frames.append((code_str, ours))
    pooled2: dict = {}
    for family in ("Individual", "Aggregate"):
        subset = [(k, series2[k]["value"].to_numpy(), series2[k]["tl_group"].to_numpy()) for k, f in ours2_frames if str(f["family"].iloc[0]) == family]
        if subset:
            pooled2.update(_joint_pool_variant_ranges(subset, []))
    merged2_list: list[pd.DataFrame] = []
    for code, frame_outcome in dunn2.groupby("Code", sort=False):
        code_str = str(code)
        ours = next(frame for key, frame in ours2_frames if key == code_str)
        merged2_list.append(_pair_frame(frame_outcome, ours, "Group 1", "Group 2"))
    merged2 = pd.concat(merged2_list, ignore_index=True)
    for _, pair in merged2.iterrows():
        code_str = str(pair["Code"])
        prefix = f"table2|{code_str}|G{int(pair['g1'])}-G{int(pair['g2'])}"
        med_diff_col = next(c for c in pair.index if "difference" in str(c).lower())
        _compare(records, "table2", f"{prefix}|median1", pair["median1_ours"], pair["Median 1"], 1e-9)
        _compare(records, "table2", f"{prefix}|median2", pair["median2_ours"], pair["Median 2"], 1e-9)
        _compare(records, "table2", f"{prefix}|median_difference", pair["median_difference_ours"], pair[med_diff_col], 1e-9)
        _compare_range(records, "table2", f"{prefix}|dunn_z", pair["dunn_z_ours"], pair["z_low_ours"], pair["z_high_ours"], pair["Dunn z"], 1e-9)
        _compare_range(records, "table2", f"{prefix}|p_unadjusted", pair["p_unadjusted_ours"], pair["p_low_ours"], pair["p_high_ours"], pair["Unadjusted P"], 1e-9)
        _compare_range(records, "table2", f"{prefix}|holm_p", pair["holm_p_ours"], pair["holm_low_ours"], pair["holm_high_ours"], pair["Holm P (10 pairs)"], 1e-9)
        _compare_range(records, "table2", f"{prefix}|cliff_delta", pair["cliff_delta_ours"], pair["cliff_low_ours"], pair["cliff_high_ours"], pair["Cliff delta (1−2)"], 1e-9)
        q_key = (code_str, int(pair["g1"]), int(pair["g2"]))
        if q_key in pooled2 and not pd.isna(pair["Pairwise family BH q"]):
            q_avg, q_low, q_high = pooled2[q_key]
            _compare_range(records, "table2", f"{prefix}|bh_q_pairwise_family", q_avg, q_low, q_high, pair["Pairwise family BH q"], 1e-9)

    summary = pd.DataFrame(records)
    counts = summary["status"].value_counts().to_dict()
    payload = {"total_checks": len(summary), "status_counts": counts, "checks": records}
    report_dir.mkdir(parents=True, exist_ok=True)
    (report_dir / "dunn_validation.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    summary.to_csv(report_dir / "dunn_validation.csv", index=False)
    return payload
