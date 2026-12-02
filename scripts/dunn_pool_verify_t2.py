"""Verify Table-2 pairwise family BH q pooling (Individual m=420, Aggregate m=60)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from nf_top100.config import DEFAULT_DATA_DIR, TABLE_FILES


def bh_adjust(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    order = np.argsort(p)
    ranked = p[order]
    m = len(ranked)
    q = ranked * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0, 1)
    out = np.empty_like(q)
    out[order] = q
    return out


def main() -> None:
    from nf_top100.accounting import deterministic_accounts
    from nf_top100.io import load_data
    from nf_top100.statistics import build_table2_series, dunn_followup

    t2 = Path(DEFAULT_DATA_DIR) / TABLE_FILES["table2"]
    dunn = pd.read_excel(t2, sheet_name="Dunn_followup", header=4)

    data = load_data(Path(DEFAULT_DATA_DIR))
    accounts = deterministic_accounts(data, Path(__file__).resolve().parents[1] / "config" / "ediaas_digestibility_coefficients.csv")

    # all 48 series: 42 individual + 6 aggregate
    stats_sheet = pd.read_excel(t2, sheet_name="Statistical_results", header=4)
    print("stats sheet cols:", stats_sheet.columns.tolist()[:8])
    codes = None
    for cand in ("Code", "code", "Nutrient input", "Input"):
        if cand in stats_sheet.columns:
            codes = stats_sheet[cand].astype(str).tolist()
            break
    print("codes:", len(codes) if codes else None)

    series = build_table2_series(accounts["raw_inputs"], accounts["aggregate_inputs"], accounts["items"], codes)
    families = {}
    for code, frame in series.items():
        groups = frame["tl_group"].astype(str).str.replace("G", "").astype(int).to_numpy()
        d = dunn_followup(frame["value"].to_numpy(), groups)
        families[code] = d

    # which codes belong to Aggregate family? from _T2_AGGREGATE_MAP
    from nf_top100.statistics import _T2_AGGREGATE_MAP
    aggregate_codes = set(_T2_AGGREGATE_MAP)
    print("aggregate codes:", sorted(aggregate_codes))

    pools = {}
    for code, d in families.items():
        fam = "Aggregate" if code in aggregate_codes else "Individual"
        pools.setdefault(fam, []).extend(d["p_unadjusted"].to_numpy().tolist())
    for fam, vals in pools.items():
        print(fam, "pool size:", len(vals))

    q_pools = {fam: bh_adjust(np.array(vals)) for fam, vals in pools.items()}

    # compare recorded rows
    n_exact = n_close = 0
    residuals = []
    for _, row in dunn.iterrows():
        fam = row["Family"]
        code = row["Code"]
        g1, g2 = int(row["Group 1"]), int(row["Group 2"])
        d = families[code]
        match = d[(d["group1"] == g1) & (d["group2"] == g2)]
        p_ours = match["p_unadjusted"].iloc[0]
        pool_vals = np.array(pools[fam])
        # position of this pair's own value within pool
        pos = np.where(pool_vals == p_ours)[0][0]
        q_ours = q_pools[fam][pos]
        q_pub = float(row["Pairwise family BH q"])
        diff = q_ours - q_pub
        if abs(diff) <= 1e-9:
            n_exact += 1
        elif abs(diff) <= 5e-3:
            n_close += 1
            residuals.append((fam, code, g1, g2, p_ours, q_pub, q_ours, diff))
        else:
            residuals.append((fam, code, g1, g2, p_ours, q_pub, q_ours, diff))
    print(f"exact={n_exact}/72 close={n_close}/72 residual={len(residuals)}")
    for fam, code, g1, g2, p, qp, qo, dd in residuals:
        print(f"  {fam} {code:8s} G{g1}-G{g2} p={p:.6f} q_pub={qp:.6f} q_pool={qo:.6f} diff={dd:+.2e}")


if __name__ == "__main__":
    main()
