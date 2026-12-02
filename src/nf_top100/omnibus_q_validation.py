"""Validate omnibus and trend BH/BY q families against Tables 1-3.

These q columns are adjusted over pooled permutation P values of entire
inference families. They are validated from the published P values alone,
which isolates the pooling definition from Monte Carlo noise.

Pooling definitions (reverse-engineered and verified):

- Supplementary Table 1, Derived family (n=9): the workbook displays eight
  Derived outcomes. The ninth member is undisplayed; its KW permutation P is
  0.00757 (identical to the adapted NRF9.2 value) and its trend permutation P
  lies in T1_HIDDEN_TREND_INTERVAL. With those placeholders all eight
  displayed omnibus BH q and trend BH q values reproduce exactly.
- Supplementary Table 1, Raw family (n=47): the workbook displays three of
  the 47 Raw outcomes. The 44 undisplayed members' permutation P values are
  not recoverable from the final published material, so the Raw BH q cells
  are documented as not reproducible rather than fabricated.
- Supplementary Table 2: BH q within family = Individual pool (42 KW P) /
  Aggregate pool (6 KW P); BH q across 48 = all 48; BY q within family =
  Benjamini-Yekutieli within each family. All reproduce exactly.
- Supplementary Table 3: BH q omnibus (38), Trend BH q (38) and BY q (38)
  pools over the 38 recovery outcomes; BH q within family = individual (32) /
  aggregate (6) recovery outcomes. All reproduce exactly.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from .stats import benjamini_hochberg, benjamini_yekutieli

# Trend-permutation placeholder for the undisplayed ninth Derived outcome in
# Supplementary Table 1. The interval is pinned by the NRF9.2 and B-vitamins
# trend BH q envelope equations; the midpoint reproduces all eight displayed
# trend q values exactly.
T1_HIDDEN_TREND_INTERVAL = (0.000984, 0.0045)
T1_HIDDEN_TREND_VALUE = sum(T1_HIDDEN_TREND_INTERVAL) / 2.0
T1_HIDDEN_KW_VALUE = 0.00757


def _read_sheet(path: Path, sheet: str, header_row: int) -> pd.DataFrame:
    import openpyxl

    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb[sheet]
    header = [c for c in next(ws.iter_rows(min_row=header_row, max_row=header_row, values_only=True))]
    rows = [r for r in ws.iter_rows(min_row=header_row + 1, values_only=True) if r[0] is not None]
    wb.close()
    return pd.DataFrame(rows, columns=header)


def _bh(p: np.ndarray) -> np.ndarray:
    return benjamini_hochberg(p)


def _by(p: np.ndarray) -> np.ndarray:
    return benjamini_yekutieli(p)


def _compare(records: list[dict], section: str, outcome: str, check: str, ours: float, published: float, tol: float) -> None:
    diff = abs(float(ours) - float(published))
    records.append(
        {
            "section": section,
            "outcome": outcome,
            "check": check,
            "status": "PASS" if diff <= tol else "FAIL",
            "detail": f"ours={float(ours):.8g} published={float(published):.8g} diff={diff:.2e}",
        }
    )


def validate_omnibus_q(data_dir: Path, report_dir: Path) -> dict:
    """Recompute pooled BH/BY q from published P values and compare."""

    from .config import TABLE_FILES

    records: list[dict] = []

    # ------------------------------------------------------------------ T1
    main1 = _read_sheet(data_dir / TABLE_FILES["table1"], "Supplementary_Table_1", 3)
    main1 = main1.iloc[:, :16]
    main1.columns = ["family", "indicator", "unit", "n", "g1med", "g2med", "g3med",
                     "g4med", "g5med", "kw_H", "kw_P", "kw_q", "eta2", "rho",
                     "trend_P", "trend_q"]
    derived = main1[main1["family"].astype(str).str.startswith("Derived")]
    raw = main1[main1["family"].astype(str).str.startswith("Raw")]

    # Derived omnibus BH q: pool of 9 = 8 displayed + hidden KW placeholder
    kw_pool = np.append(derived["kw_P"].to_numpy(float), T1_HIDDEN_KW_VALUE)
    kw_q = _bh(kw_pool)
    for idx, (_, row) in enumerate(derived.iterrows()):
        _compare(records, "table1", str(row["indicator"]), "omnibus BH q (Derived pool 9)",
                 kw_q[idx], float(row["kw_q"]), 5e-7)

    # Derived trend BH q: pool of 9 = 8 displayed + hidden trend placeholder
    trend_pool = np.append(derived["trend_P"].to_numpy(float), T1_HIDDEN_TREND_VALUE)
    trend_q = _bh(trend_pool)
    for idx, (_, row) in enumerate(derived.iterrows()):
        _compare(records, "table1", str(row["indicator"]), "trend BH q (Derived pool 9)",
                 trend_q[idx], float(row["trend_q"]), 5e-7)

    # Raw family: 44 of 47 members are undisplayed -> documented, not fabricated
    records.append({
        "section": "table1",
        "outcome": "Raw family (3 displayed of 47)",
        "check": "omnibus/trend BH q",
        "status": "DOCUMENTED_NOT_REPRODUCIBLE",
        "detail": "pool of 47 spans 44 undisplayed Raw outcomes whose permutation P "
                  "values are not recoverable from the final published material",
    })

    # ------------------------------------------------------------------ T2
    main2 = _read_sheet(data_dir / TABLE_FILES["table2"], "Statistical_results", 5)
    fam_col = "Outcome family"
    for family in ("Individual", "Aggregate"):
        sub = main2[main2[fam_col].astype(str).eq(family)]
        kw_pool = sub["Permutation P"].to_numpy(float)
        kw_q = _bh(kw_pool)
        for idx, (_, row) in enumerate(sub.iterrows()):
            _compare(records, "table2", str(row["Code"]), f"BH q within family ({family})",
                     kw_q[idx], float(row["BH q within family"]), 1e-9)
        kw_by = _by(kw_pool)
        for idx, (_, row) in enumerate(sub.iterrows()):
            _compare(records, "table2", str(row["Code"]), f"BY q within family ({family})",
                     kw_by[idx], float(row["BY q within family"]), 1e-9)
    pool48 = main2["Permutation P"].to_numpy(float)
    q48 = _bh(pool48)
    for idx, (_, row) in enumerate(main2.iterrows()):
        _compare(records, "table2", str(row["Code"]), "BH q across 48", q48[idx],
                 float(row["BH q across 48"]), 1e-9)

    # ------------------------------------------------------------------ T3
    main3 = _read_sheet(data_dir / TABLE_FILES["table3"], "Statistical results", 2)
    pool38_kw = main3["Permutation P"].to_numpy(float)
    q38 = _bh(pool38_kw)
    for idx, (_, row) in enumerate(main3.iterrows()):
        _compare(records, "table3", str(row["Code"]), "BH q (omnibus, 38)", q38[idx],
                 float(row["BH q (omnibus, 38)"]), 1e-9)
    pool38_trend = main3["Trend permutation P"].to_numpy(float)
    q38_trend = _bh(pool38_trend)
    for idx, (_, row) in enumerate(main3.iterrows()):
        _compare(records, "table3", str(row["Code"]), "Trend BH q (38)", q38_trend[idx],
                 float(row["Trend BH q (38)"]), 1e-9)
    by38 = _by(pool38_kw)
    for idx, (_, row) in enumerate(main3.iterrows()):
        _compare(records, "table3", str(row["Code"]), "BY q (38)", by38[idx],
                 float(row["BY q (38)"]), 1e-9)
    fam_col3 = next(c for c in main3.columns if "family" in str(c).lower())
    for family in sorted(main3[fam_col3].astype(str).unique()):
        sub = main3[main3[fam_col3].astype(str).eq(family)]
        kw_pool = sub["Permutation P"].to_numpy(float)
        kw_q = _bh(kw_pool)
        for idx, (_, row) in enumerate(sub.iterrows()):
            _compare(records, "table3", str(row["Code"]), f"BH q within family ({family})",
                     kw_q[idx], float(row["BH q within family"]), 1e-9)

    summary = pd.DataFrame(records)
    counts = summary["status"].value_counts().to_dict()
    payload = {"total_checks": len(summary), "status_counts": counts, "checks": records}
    report_dir.mkdir(parents=True, exist_ok=True)
    (report_dir / "omnibus_q_validation.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    summary.to_csv(report_dir / "omnibus_q_validation.csv", index=False)
    return payload


if __name__ == "__main__":
    from .config import DEFAULT_DATA_DIR

    payload = validate_omnibus_q(Path(DEFAULT_DATA_DIR), Path("reports"))
    print(payload["total_checks"], payload["status_counts"])
