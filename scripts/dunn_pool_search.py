"""Reverse-engineer the hidden 9th Derived member of the Table-1 Dunn BH pool (m=90).

For each recorded pair, q = min over j >= rank of 90*p_(j)/j.  Where
q = 90*p/rank holds exactly, the pair's own rank is self-determined.
The gaps between self-determined ranks locate the hidden member's pairs.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from nf_top100.config import DEFAULT_DATA_DIR, TABLE_FILES

M = 90


def main():
    t1 = Path(DEFAULT_DATA_DIR) / TABLE_FILES["table1"]
    dunn = pd.read_excel(t1, sheet_name="Dunn_followup", header=2)
    dunn.columns = ["indicator", "g1", "g2", "n1", "n2", "med1", "med2", "meddiff",
                    "z", "p", "holm", "bh", "sig", "cliff"]

    # computed unrecorded Derived pairs (Vitamins A+D+E, B vitamins, eDIAAS)
    from nf_top100.accounting import deterministic_accounts
    from nf_top100.io import load_data
    from nf_top100.statistics import build_table1_series, dunn_followup
    data = load_data(Path(DEFAULT_DATA_DIR))
    accounts = deterministic_accounts(data, Path(__file__).resolve().parents[1] / "config" / "ediaas_digestibility_coefficients.csv")
    series = build_table1_series(accounts["items"], data["data2"]["Item_summary"])
    unrecorded = {}   # (code,g1,g2) -> p
    for code in ("T1_05", "T1_06", "T1_09"):
        frame = series[code]
        groups = frame["tl_group"].astype(str).str.replace("G", "").astype(int).to_numpy()
        d = dunn_followup(frame["value"].to_numpy(), groups)
        for _, r in d.iterrows():
            unrecorded[(code, int(r["group1"]), int(r["group2"]))] = r["p_unadjusted"]

    # build sorted pool of 50 recorded + 30 unrecorded; assign provisional ranks
    pool = []
    for _, r in dunn.iterrows():
        pool.append((r["p"], f"REC {r['indicator'][:14]} G{int(r['g1'])}-G{int(r['g2'])}", r["bh"]))
    for (code, g1, g2), p in unrecorded.items():
        pool.append((p, f"UNR {code} G{g1}-G{g2}", None))
    pool.sort(key=lambda x: x[0])

    print("provisional rank map (80 known members); q_pub only for recorded:")
    for i, (p, label, q) in enumerate(pool, start=1):
        q90 = M * p / i
        marker = ""
        if q is not None:
            marker = f"  q_pub={q:.6f}  env_from_self={q90:.6f}"
        print(f"  rank {i:2d}  p={p:.6f}  {label}{marker}")
    print()
    n_hidden_slots = M - len(pool)
    print(f"hidden slots remaining: {n_hidden_slots}")


if __name__ == "__main__":
    main()
