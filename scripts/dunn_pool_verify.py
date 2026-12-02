"""Verify the m=90 Dunn BH pool for Table 1 and isolate residual rows.

Pool = 50 recorded pairs + 30 computed unrecorded Derived pairs
(Vitamins A+D+E, B vitamins, Conditional eDIAAS) + 10 hidden-member
placeholder values inside the reverse-engineered intervals.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from nf_top100.config import DEFAULT_DATA_DIR, TABLE_FILES

M = 90

INTERVALS = [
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
    from nf_top100.statistics import build_table1_series, dunn_followup

    t1 = Path(DEFAULT_DATA_DIR) / TABLE_FILES["table1"]
    dunn = pd.read_excel(t1, sheet_name="Dunn_followup", header=2)
    dunn.columns = ["indicator", "g1", "g2", "n1", "n2", "med1", "med2", "meddiff",
                    "z", "p", "holm", "bh", "sig", "cliff"]

    data = load_data(Path(DEFAULT_DATA_DIR))
    accounts = deterministic_accounts(data, Path(__file__).resolve().parents[1] / "config" / "ediaas_digestibility_coefficients.csv")
    series = build_table1_series(accounts["items"], data["data2"]["Item_summary"])
    unrecorded_p = []
    for code in ("T1_05", "T1_06", "T1_09"):
        frame = series[code]
        groups = frame["tl_group"].astype(str).str.replace("G", "").astype(int).to_numpy()
        d = dunn_followup(frame["value"].to_numpy(), groups)
        unrecorded_p.extend(d["p_unadjusted"].to_numpy().tolist())

    hidden = [(lo + hi) / 2 for lo, hi in INTERVALS]
    pool = np.concatenate([dunn["p"].to_numpy(dtype=float), np.array(unrecorded_p), np.array(hidden)])
    q = bh_adjust(pool)
    q_recorded = q[: len(dunn)]
    pub = dunn["bh"].to_numpy(dtype=float)
    diff = q_recorded - pub
    print(f"pool={len(pool)}; exact={int((np.abs(diff) <= 1e-9).sum())}/50  "
          f"close(5e-3)={int((np.abs(diff) <= 5e-3).sum())}/50  maxdiff={np.abs(diff).max():.3e}")
    for (idx, row), qq, dd in zip(dunn.iterrows(), q_recorded, diff):
        flag = "" if abs(dd) <= 1e-9 else (" <-- residual" if abs(dd) > 5e-3 else " ~")
        print(f"  {row['indicator']:28s} G{int(row['g1'])}-G{int(row['g2'])}  p={row['p']:.6f}  q_pub={row['bh']:.6f}  q_pool={qq:.6f}  diff={dd:+.2e}{flag}")

    # tie-variant check on the two residual members
    print("\ntie-variant ranges for residual members:")
    from nf_top100.statistics import dunn_tie_variant_frame
    for code, pair, required in (("T1_05", (2, 4), 0.950436), ("T1_11", (1, 2), 0.636249)):
        frame = series[code]
        groups = frame["tl_group"].astype(str).str.replace("G", "").astype(int).to_numpy()
        vf = dunn_tie_variant_frame(frame["value"].to_numpy(), groups, n_samples=100, seed=1)
        row = vf[(vf["group1"] == pair[0]) & (vf["group2"] == pair[1])].iloc[0]
        inside = row["p_low"] <= required <= row["p_high"]
        print(f"  {code} G{pair[0]}-G{pair[1]}: avg-rank p={row['p_unadjusted']:.6f} "
              f"variant [{row['p_low']:.6f}, {row['p_high']:.6f}]  required={required:.6f}  inside={inside}")


if __name__ == "__main__":
    main()
