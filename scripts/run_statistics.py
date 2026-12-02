"""Run the full statistical reproduction battery and validate against Tables 1-5."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from nf_top100.accounting import deterministic_accounts
from nf_top100.dunn_validation import validate_dunn
from nf_top100.io import load_data
from nf_top100.omnibus_q_validation import validate_omnibus_q
from nf_top100.statistics import run_statistical_pipeline
from nf_top100.stats_validation import validate_statistics


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path, default=Path(r"C:\Users\Bingyuan\Desktop\Data"))
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent.parent / "outputs")
    parser.add_argument("--report-dir", type=Path, default=Path(__file__).resolve().parent.parent / "reports")
    parser.add_argument("--seeds", type=Path, default=Path(__file__).resolve().parent.parent / "config" / "statistical_seeds.csv")
    parser.add_argument("--ediaas-coefficients", type=Path, default=Path(__file__).resolve().parent.parent / "config" / "ediaas_digestibility_coefficients.csv")
    parser.add_argument("--skip-validation", action="store_true")
    args = parser.parse_args()

    print("loading data ...", flush=True)
    data = load_data(args.data_dir)
    print("computing deterministic accounts ...", flush=True)
    accounts = deterministic_accounts(data, args.ediaas_coefficients)
    items = accounts["items"]
    compositions = data["data2"]["Item_summary"]
    print("running statistical battery ...", flush=True)
    bundle = run_statistical_pipeline(
        items,
        accounts["raw_inputs"],
        accounts["aggregate_inputs"],
        compositions,
        args.seeds,
        args.output_dir,
        args.report_dir,
    )
    print("statistics complete", flush=True)
    if not args.skip_validation:
        print("validating against published tables ...", flush=True)
        payload = validate_statistics(bundle["results"], args.data_dir, args.report_dir)
        print(json_summary(payload), flush=True)
        print("validating Dunn follow-up ...", flush=True)
        dunn_payload = validate_dunn(items, compositions, accounts["raw_inputs"], accounts["aggregate_inputs"], args.data_dir, args.report_dir)
        print(json_summary(dunn_payload), flush=True)
        print("validating pooled omnibus BH/BY q families ...", flush=True)
        omnibus_payload = validate_omnibus_q(args.data_dir, args.report_dir)
        print(json_summary(omnibus_payload), flush=True)


def json_summary(payload: dict) -> str:
    counts = payload["status_counts"]
    lines = [f"total checks: {payload['total_checks']}"]
    for status, count in sorted(counts.items()):
        lines.append(f"  {status}: {count}")
    return "\n".join(lines)


if __name__ == "__main__":
    main()
