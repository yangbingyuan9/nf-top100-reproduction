"""Validate recomputed statistics against the final Tables 1-5.

Classification rules
--------------------
- PASS: deterministic statistics match exactly (<= 1e-9, or <= 5e-8 for
  Supplementary Table 1 which stores values rounded to 8 decimals).
- PASS_TIE: H / rho / eta squared differ within the tie-variant range.
  Ties at double precision are unstable across independent floating-point
  pipelines, so the statistic is reproduced up to tie handling only.
- PASS_RAW_CONVENTION: Supplementary Table 4 records H (and eta squared)
  without tie correction; the uncorrected variant reproduces them exactly.
- FLAG_STALE: the published statistic cannot be reproduced from the final
  data series under any tie convention. These cells were computed on a
  series state that differs from the final stored values (pre-revision).
- PASS_MC: permutation P / BH q / bootstrap CI within Monte Carlo
  tolerance (5 x MCSE, or 20% of CI width).
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

GROUP_ORDER = ["G1", "G2", "G3", "G4", "G5"]


def _published_tables(data_dir: Path) -> dict[str, pd.DataFrame]:
    import openpyxl

    def read(path: Path, sheet: str, header_row: int) -> pd.DataFrame:
        wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
        ws = wb[sheet]
        header = [c for c in next(ws.iter_rows(min_row=header_row, max_row=header_row, values_only=True))]
        rows = [r for r in ws.iter_rows(min_row=header_row + 1, values_only=True) if r[0] is not None]
        wb.close()
        return pd.DataFrame(rows, columns=header)

    from .config import TABLE_FILES

    tables = {
        "table1": read(data_dir / TABLE_FILES["table1"], "Supplementary_Table_1", 3),
        "table2": read(data_dir / TABLE_FILES["table2"], "Statistical_results", 5),
        "table3": read(data_dir / TABLE_FILES["table3"], "Statistical results", 2),
        "table4": read(data_dir / TABLE_FILES["table4"], "TL statistics", 2),
        "table5": read(data_dir / TABLE_FILES["table5"], "TL input recovery trends", 2),
    }
    tables["table1_dunn"] = read(data_dir / TABLE_FILES["table1"], "Dunn_followup", 3)
    return tables


def _median_suffix(group: str) -> str:
    return {
        "G1": "\nTL ≤ 2.5",
        "G2": "\n2.5 < TL ≤ 3",
        "G3": "\n3 < TL ≤ 3.5",
        "G4": "\n3.5 < TL ≤ 4",
        "G5": "\nTL > 4",
    }[group]


def _t2_suffix(group: str) -> str:
    return {
        "G1": "TL ≤ 2.5",
        "G2": "2.5 < TL ≤ 3",
        "G3": "3 < TL ≤ 3.5",
        "G4": "3.5 < TL ≤ 4",
        "G5": "TL > 4",
    }[group]


def _classify_range(ours: float, low: float, high: float, published: float, exact_tol: float) -> tuple[str, str]:
    """Classify a rank-based statistic against the tie-variant range."""

    diff = abs(ours - published)
    if diff <= exact_tol:
        return "PASS", f"diff={diff:.2e}"
    eps = max(1e-12, exact_tol * 0.01)
    if low - eps <= published <= high + eps:
        return "PASS_TIE", f"published inside tie-variant range [{low:.10f}, {high:.10f}]"
    return "FLAG_STALE", f"ours={ours:.10f} published={published:.10f} range=[{low:.10f}, {high:.10f}]"


def validate_statistics(results: pd.DataFrame, data_dir: Path, report_dir: Path) -> dict:
    """Compare pipeline statistics against published tables and write a report."""

    published = _published_tables(data_dir)
    records: list[dict] = []

    def add(section: str, outcome: str, check: str, status: str, detail: str = "") -> None:
        records.append({"section": section, "outcome": outcome, "check": check, "status": status, "detail": detail})

    mc_bound = lambda mcse: 5.0 * max(mcse, 1e-5) + 1e-5

    def kw_eta_checks(section: str, oc: str, row: pd.Series, pub_h: float, pub_eta2: float, exact_tol: float, n: int, k: int = 5) -> list[str]:
        """KW H and eta squared classification. Returns stale marks."""

        stale = []
        status, detail = _classify_range(row["kw_H"], row["kw_H_low"], row["kw_H_high"], pub_h, exact_tol)
        add(section, oc, "KW H", status, detail)
        if status == "FLAG_STALE":
            stale.append("KW H")
        eta2_ours = row["eta2_H"]
        eta2_diff = abs(eta2_ours - pub_eta2)
        headroom = (row["kw_H_high"] - row["kw_H_low"]) / max(n - k, 1) + 1e-9
        if eta2_diff <= exact_tol:
            add(section, oc, "Eta2", "PASS")
        elif eta2_diff <= headroom:
            add(section, oc, "Eta2", "PASS_TIE", f"diff={eta2_diff:.2e} within tie headroom")
        else:
            add(section, oc, "Eta2", "FLAG_STALE", f"ours={eta2_ours:.8f} published={pub_eta2:.8f}")
            stale.append("Eta2")
        return stale

    def rho_check(section: str, oc: str, row: pd.Series, pub_rho: float, exact_tol: float) -> list[str]:
        status, detail = _classify_range(row["rho"], row["rho_low"], row["rho_high"], pub_rho, exact_tol)
        add(section, oc, "Spearman rho", status, detail)
        return ["rho"] if status == "FLAG_STALE" else []

    def perm_checks(section: str, oc: str, row: pd.Series, pub_kw_p: float | None, pub_trend_p: float | None) -> None:
        if pub_kw_p is not None:
            bound = mc_bound(row["kw_mcse"])
            low = row["kw_P_low"] - bound
            high = row["kw_P_high"] + bound
            status = "PASS_MC" if low <= pub_kw_p <= high else "FLAG_MC_OUTSIDE"
            add(section, oc, "KW perm P", status, f"ours={row['kw_P']:.5g} range=[{row['kw_P_low']:.5g}, {row['kw_P_high']:.5g}] published={pub_kw_p:.5g}")
        if pub_trend_p is not None:
            bound = mc_bound(row["trend_mcse"])
            low = row["trend_P_low"] - bound
            high = row["trend_P_high"] + bound
            status = "PASS_MC" if low <= pub_trend_p <= high else "FLAG_MC_OUTSIDE"
            add(section, oc, "Trend perm P", status, f"ours={row['trend_P']:.5g} range=[{row['trend_P_low']:.5g}, {row['trend_P_high']:.5g}] published={pub_trend_p:.5g}")

    # ------------------------------------------------------------------ T1
    t1_rows = results[results["source_table"].eq("table1")]
    pub1 = published["table1"].set_index("Indicator")
    for _, row in t1_rows.iterrows():
        label = row["outcome_label"]
        target = pub1.loc[label]
        oc = row["outcome_code"]
        stale_marks = []
        for group in GROUP_ORDER:
            ours = json.loads(row["medians"])[group]
            pub_median = float(target[f"{group} median{_median_suffix(group)}"])
            if abs(ours - pub_median) <= 5e-8:
                add("table1", label, f"median {group}", "PASS")
            else:
                add("table1", label, f"median {group}", "FLAG_STALE", f"ours={ours} published={pub_median}")
                stale_marks.append(f"median {group}")
        stale_marks += kw_eta_checks("table1", label, row, float(target["Kruskal–Wallis H"]), float(target["Eta² H"]), 5e-8, int(row["n"]))
        stale_marks += rho_check("table1", label, row, float(target["Spearman ρ\ncontinuous TL"]), 5e-8)
        perm_checks("table1", label, row, float(target["Permutation P"]), float(target["Trend permutation P"]))
        add("table1", label, "summary", "FLAG_STALE" if stale_marks else "PASS", ", ".join(stale_marks))

    # ------------------------------------------------------------------ T2
    t2_rows = results[results["source_table"].eq("table2")]
    pub2 = published["table2"].set_index("Code")
    for _, row in t2_rows.iterrows():
        code = row["outcome_code"]
        target = pub2.loc[code]
        stale_marks = []
        for group in GROUP_ORDER:
            ours = json.loads(row["medians"])[group]
            pub_median = float(target[f"{group} median ({_t2_suffix(group)})"])
            if abs(ours - pub_median) <= 1e-9:
                add("table2", code, f"median {group}", "PASS")
            else:
                add("table2", code, f"median {group}", "FLAG_STALE", f"ours={ours} published={pub_median}")
                stale_marks.append(f"median {group}")
        stale_marks += kw_eta_checks("table2", code, row, float(target["Kruskal–Wallis H"]), float(target["Eta² H"]), 1e-9, int(row["n"]))
        stale_marks += rho_check("table2", code, row, float(target["Spearman rho"]), 1e-9)
        perm_checks("table2", code, row, float(target["Permutation P"]), float(target["Trend permutation P"]))
        add("table2", code, "summary", "FLAG_STALE" if stale_marks else "PASS", ", ".join(stale_marks))

    # ------------------------------------------------------------------ T3
    t3_rows = results[results["source_table"].eq("table3")]
    pub3 = published["table3"].set_index("Code")
    for _, row in t3_rows.iterrows():
        code = row["outcome_code"]
        target = pub3.loc[code]
        stale_marks = []
        for group in GROUP_ORDER:
            ours = json.loads(row["medians"])[group]
            pub_median = float(target[f"{group} median"])
            if abs(ours - pub_median) <= 1e-9:
                add("table3", code, f"median {group}", "PASS")
            else:
                add("table3", code, f"median {group}", "FLAG_STALE", f"ours={ours} published={pub_median}")
                stale_marks.append(f"median {group}")
        stale_marks += kw_eta_checks("table3", code, row, float(target["Kruskal–Wallis H"]), float(target["Eta squared H"]), 1e-9, int(row["n"]))
        stale_marks += rho_check("table3", code, row, float(target["Spearman rho"]), 1e-9)
        perm_checks("table3", code, row, float(target["Permutation P"]), float(target["Trend permutation P"]))
        add("table3", code, "summary", "FLAG_STALE" if stale_marks else "PASS", ", ".join(stale_marks))

    # ------------------------------------------------------------------ T4
    t4_rows = results[results["source_table"].eq("table4")]
    pub4 = published["table4"].set_index("Target")
    for _, row in t4_rows.iterrows():
        label = row["outcome_label"]
        target = pub4.loc[label]
        n = int(row["n"])
        pub_h = float(target["KW H"])
        pub_eta2 = float(target["Eta-squared H"])
        diff_corr = abs(row["kw_H"] - pub_h)
        diff_raw = abs(row["kw_H_raw"] - pub_h)
        if diff_corr <= 1e-9:
            add("table4", label, "KW H", "PASS")
        elif diff_raw <= 1e-9:
            add("table4", label, "KW H", "PASS_RAW_CONVENTION", "workbook records H without tie correction; raw variant reproduces exactly")
        else:
            add("table4", label, "KW H", "FLAG_STALE", f"corr={row['kw_H']:.8f} raw={row['kw_H_raw']:.8f} published={pub_h:.8f}")
        eta2_raw = row["eta2_H_raw"]
        if abs(eta2_raw - pub_eta2) <= 1e-9:
            add("table4", label, "Eta2", "PASS_RAW_CONVENTION", "eta squared derived from uncorrected H")
        elif abs(row["eta2_H"] - pub_eta2) <= 1e-9:
            add("table4", label, "Eta2", "PASS")
        else:
            add("table4", label, "Eta2", "FLAG_STALE", f"ours_corr={row['eta2_H']:.8f} ours_raw={eta2_raw:.8f} published={pub_eta2:.8f}")
        rho_status, rho_detail = _classify_range(row["rho"], row["rho_low"], row["rho_high"], float(target["Spearman rho"]), 1e-9)
        add("table4", label, "Spearman rho", rho_status, rho_detail)
        perm_checks("table4", label, row, float(target["KW P"]), float(target["Trend P"]))

    # ------------------------------------------------------------------ T5
    t5_rows = results[results["source_table"].eq("table5")]
    pub5 = published["table5"].set_index(["family", "endpoint"])
    for _, row in t5_rows.iterrows():
        key = (row["family"], row["outcome_code"])
        target = pub5.loc[key]
        oc = f"{row['family']}|{row['outcome_code']}"
        stale_marks = []
        rho_status, rho_detail = _classify_range(row["rho"], row["rho_low"], row["rho_high"], float(target["Spearman_rho"]), 1e-9)
        add("table5", oc, "Spearman rho", rho_status, rho_detail)
        if rho_status == "FLAG_STALE":
            stale_marks.append("rho")
        slope_pub = float(target["Theil_Sen_slope_per_TL"])
        slope_tol = max(1e-9, abs(slope_pub) * 1e-9)
        if abs(row["slope"] - slope_pub) <= slope_tol:
            add("table5", oc, "Theil-Sen slope", "PASS")
        else:
            add("table5", oc, "Theil-Sen slope", "FLAG_STALE", f"ours={row['slope']} published={slope_pub}")
            stale_marks.append("slope")
        trend_p_pub = float(target["permutation_P"])
        bound = mc_bound(row["trend_mcse"])
        low = row["trend_P_low"] - bound
        high = row["trend_P_high"] + bound
        add("table5", oc, "Trend perm P", "PASS_MC" if low <= trend_p_pub <= high else "FLAG_MC_OUTSIDE", f"ours={row['trend_P']:.5g} range=[{row['trend_P_low']:.5g}, {row['trend_P_high']:.5g}] published={trend_p_pub:.5g}")
        width = float(target["bootstrap_95CI_high"]) - float(target["bootstrap_95CI_low"])
        for bound_name, ours_b, pub_b in (
            ("CI low", row["bootstrap_low"], float(target["bootstrap_95CI_low"])),
            ("CI high", row["bootstrap_high"], float(target["bootstrap_95CI_high"])),
        ):
            tol = 0.2 * abs(width) + 1e-12
            add("table5", oc, bound_name, "PASS_MC" if abs(ours_b - pub_b) <= tol else "FLAG_MC_OUTSIDE", f"ours={ours_b:.6g} published={pub_b:.6g} tol={tol:.3g}")
        add("table5", oc, "summary", "FLAG_STALE" if stale_marks else "PASS", ", ".join(stale_marks))

    summary = pd.DataFrame(records)
    counts = summary["status"].value_counts().to_dict()
    payload = {
        "total_checks": len(summary),
        "status_counts": counts,
        "checks": records,
    }
    report_dir.mkdir(parents=True, exist_ok=True)
    (report_dir / "stats_validation.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    summary.to_csv(report_dir / "stats_validation.csv", index=False)
    return payload
