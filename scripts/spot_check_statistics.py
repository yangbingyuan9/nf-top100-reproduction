"""Quick deterministic spot check of the statistics module against published anchors."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import pandas as pd

from nf_top100.io import load_data
from nf_top100.statistics import (
    build_table1_series,
    build_table2_series,
    build_table3_series,
    build_table4_series,
    build_table5_series,
    exclusion_mask,
    outcome_statistics,
    trend_statistics,
)

DATA_DIR = Path(r"C:\Users\Bingyuan\Desktop\Data")
OUT = Path(__file__).resolve().parent.parent / "outputs"

items = pd.read_csv(OUT / "item_accounts.csv")
raw = pd.read_csv(OUT / "raw_reference_inputs.csv")
agg = pd.read_csv(OUT / "aggregate_reference_inputs.csv")
data = load_data(DATA_DIR)
comp = data["data2"]["Item_summary"]

checks = []


def check(name, ours, published, tol=1e-9):
    diff = abs(ours - published)
    status = "PASS" if diff <= tol else "FAIL"
    checks.append((name, ours, published, diff, status))


# Table 2 PA03 protein input
t2 = build_table2_series(raw, agg, items, ["PA03"])
res = outcome_statistics(t2["PA03"], 999, 1)
check("T2 PA03 KW H", res["kw_H"], 27.04086033173487)
check("T2 PA03 rho", res["rho"], 0.5253405776605083)
check("T2 PA03 G1 median", res["medians"]["G1"], 48.04165019004576)
check("T2 PA03 eta2", res["eta2_H"], 0.24253537191299862)

# Table 3 PROTEIN recovery (exclude PRS)
t3 = build_table3_series(items, comp, raw, ["PROTEIN", "VIT_D", "SELENIUM", "ARG", "EAA10_SUM"])
keep = exclusion_mask(items, "table3")
res3 = outcome_statistics(t3["PROTEIN"].loc[keep.to_numpy()].reset_index(drop=True), 999, 1)
check("T3 PROTEIN KW H", res3["kw_H"], 7.832297822983713)
check("T3 PROTEIN rho", res3["rho"], -0.25163052197260505)
check("T3 PROTEIN G1 median", res3["medians"]["G1"], 0.1883188364873415)
check("T3 PROTEIN G2 median", res3["medians"]["G2"], 0.16789361702127656)

# Table 4 Protein required input (exclude PRS etc.)
t4 = build_table4_series(items, ["Protein", "EPA + DHA"])
keep4 = exclusion_mask(items, "table4", "Protein")
res4 = outcome_statistics(t4["Protein"].loc[keep4.to_numpy()].reset_index(drop=True), 999, 1)
check("T4 Protein KW H", res4["kw_H"], 7.832249385767739)
check("T4 Protein rho", res4["rho"], 0.25163052197260505)
check("T4 Protein n", res4["n"], 99)

keep4b = exclusion_mask(items, "table4", "EPA + DHA")
res4b = outcome_statistics(t4["EPA + DHA"].loc[keep4b.to_numpy()].reset_index(drop=True), 999, 1)
check("T4 EPA+DHA n", res4b["n"], 98)

# Table 5 PROTEIN reference input trend
t5 = build_table5_series(items)
keep5 = exclusion_mask(items, "table5")
frame = t5["Reference input|PROTEIN"].loc[keep5.to_numpy()].reset_index(drop=True)
res5 = trend_statistics(frame, 999, 1, 100)
check("T5 REF PROTEIN rho", res5["rho"], 0.251630521972605)
check("T5 REF PROTEIN slope", res5["slope"], 14.1594739540021)
frame2 = t5["Apparent recovery|PROTEIN"].loc[keep5.to_numpy()].reset_index(drop=True)
res5b = trend_statistics(frame2, 999, 1, 100)
check("T5 REC PROTEIN rho", res5b["rho"], -0.251630521972605)
check("T5 REC PROTEIN slope", res5b["slope"], -0.0197148797834408)

# Table 1 Protein indicator (full cohort)
t1 = build_table1_series(items, comp)
res1 = outcome_statistics(t1["T1_01"], 999, 1)
check("T1 Protein KW H", res1["kw_H"], 6.69756811)
check("T1 Protein rho", res1["rho"], 0.22472324)
check("T1 Protein G1 median", res1["medians"]["G1"], 18.142857)
check("T1 Protein eta2", res1["eta2_H"], 0.02839545)
res1b = outcome_statistics(t1["T1_02"], 999, 1)
check("T1 EAA10 G1 median", res1b["medians"]["G1"], 8697.0)
check("T1 EAA10 KW H", res1b["kw_H"], 6.25573866)

for name, ours, published, diff, status in checks:
    print(f"{status} {name}: ours={ours} published={published} diff={diff:.2e}")
fails = [c for c in checks if c[4] == "FAIL"]
print(f"\n{len(checks) - len(fails)}/{len(checks)} passed")
