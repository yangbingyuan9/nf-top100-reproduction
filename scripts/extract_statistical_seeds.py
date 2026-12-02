"""Extract statistical seeds from final Supplementary Tables 1-5 workbooks.

Writes config/statistical_seeds.csv consumed by the statistics pipeline.

Provenance rule
---------------
Tables 2, 3, 4 and 5 record explicit Seed columns in their statistical
sheets; those seeds are copied verbatim (seed_provenance=workbook_recorded).
Supplementary Table 1 records Permutations=99999 but no Seed column, so one
release-assigned seed per outcome is generated deterministically as
TABLE1_RELEASE_SEED_BASE + row_index and flagged release_assigned.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import openpyxl

from nf_top100.config import TABLE_FILES

TABLE1_RELEASE_SEED_BASE = 2026100100

OUT_COLUMNS = [
    "source_table",
    "source_sheet",
    "family",
    "outcome_code",
    "outcome_label",
    "unit",
    "n",
    "permutations",
    "bootstrap_B",
    "seed",
    "seed_provenance",
    "note",
]


def _rows(ws, header_row):
    header = [c for c in next(ws.iter_rows(min_row=header_row, max_row=header_row, values_only=True))]
    for r in ws.iter_rows(min_row=header_row + 1, values_only=True):
        if r[0] is None:
            continue
        yield dict(zip(header, r))


def extract(data_dir: Path) -> list[dict]:
    records: list[dict] = []

    # Table 1: no recorded seed -> release-assigned.
    wb = openpyxl.load_workbook(data_dir / TABLE_FILES["table1"], read_only=True, data_only=True)
    ws = wb["Supplementary_Table_1"]
    idx = 0
    for rec in _rows(ws, 3):
        idx += 1
        records.append(
            {
                "source_table": "table1",
                "source_sheet": "Supplementary_Table_1",
                "family": rec["BH family"],
                "outcome_code": f"T1_{idx:02d}",
                "outcome_label": rec["Indicator"],
                "unit": rec["Unit"],
                "n": rec["n"],
                "permutations": int(rec["Permutations"]),
                "bootstrap_B": "",
                "seed": TABLE1_RELEASE_SEED_BASE + idx,
                "seed_provenance": "release_assigned",
                "note": "Workbook records Permutations=99999 but no Seed; seed assigned for release.",
            }
        )
    wb.close()

    # Table 2: single recorded seed for all 48 outcomes.
    wb = openpyxl.load_workbook(data_dir / TABLE_FILES["table2"], read_only=True, data_only=True)
    ws = wb["Statistical_results"]
    for rec in _rows(ws, 5):
        records.append(
            {
                "source_table": "table2",
                "source_sheet": "Statistical_results",
                "family": rec["Outcome family"],
                "outcome_code": rec["Code"],
                "outcome_label": rec["Nutrient input"],
                "unit": rec["Unit"],
                "n": rec["n"],
                "permutations": int(rec["Permutations"]),
                "bootstrap_B": "",
                "seed": int(rec["Seed"]),
                "seed_provenance": "workbook_recorded",
                "note": "",
            }
        )
    wb.close()

    # Table 3: three recorded seed blocks.
    wb = openpyxl.load_workbook(data_dir / TABLE_FILES["table3"], read_only=True, data_only=True)
    ws = wb["Statistical results"]
    for rec in _rows(ws, 2):
        records.append(
            {
                "source_table": "table3",
                "source_sheet": "Statistical results",
                "family": rec["Family"],
                "outcome_code": rec["Code"],
                "outcome_label": rec["Nutrient recovery"],
                "unit": "fraction",
                "n": rec["Available n"],
                "permutations": int(rec["Permutations"]),
                "bootstrap_B": "",
                "seed": int(rec["Seed"]),
                "seed_provenance": "workbook_recorded",
                "note": "",
            }
        )
    wb.close()

    # Table 4: per-target recorded seeds.
    wb = openpyxl.load_workbook(data_dir / TABLE_FILES["table4"], read_only=True, data_only=True)
    ws = wb["TL statistics"]
    for rec in _rows(ws, 2):
        records.append(
            {
                "source_table": "table4",
                "source_sheet": "TL statistics",
                "family": rec["Scenario"],
                "outcome_code": rec["Target"],
                "outcome_label": rec["Target"],
                "unit": "",
                "n": rec["Valid n"],
                "permutations": int(rec["Permutations"]),
                "bootstrap_B": "",
                "seed": int(rec["Seed"]),
                "seed_provenance": "workbook_recorded",
                "note": "",
            }
        )
    wb.close()

    # Table 5: trend + bootstrap rows with recorded seeds.
    wb = openpyxl.load_workbook(data_dir / TABLE_FILES["table5"], read_only=True, data_only=True)
    ws = wb["TL input recovery trends"]
    for rec in _rows(ws, 2):
        records.append(
            {
                "source_table": "table5",
                "source_sheet": "TL input recovery trends",
                "family": rec["family"],
                "outcome_code": rec["endpoint"],
                "outcome_label": f"{rec['family']} - {rec['endpoint']}",
                "unit": rec["unit"],
                "n": rec["n"],
                "permutations": int(rec["permutations"]),
                "bootstrap_B": int(rec["bootstrap_B"]),
                "seed": int(rec["seed"]),
                "seed_provenance": "workbook_recorded",
                "note": rec.get("source", "") or "",
            }
        )
    wb.close()

    return records


def main() -> None:
    data_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(r"C:\Users\Bingyuan\Desktop\Data")
    out_path = Path(__file__).resolve().parent.parent / "config" / "statistical_seeds.csv"
    records = extract(data_dir)
    with out_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=OUT_COLUMNS)
        writer.writeheader()
        writer.writerows(records)
    prov = {}
    for r in records:
        prov[r["seed_provenance"]] = prov.get(r["seed_provenance"], 0) + 1
    print(f"wrote {out_path} rows={len(records)} provenance={prov}")


if __name__ == "__main__":
    main()
