"""Command-line entry point."""

from __future__ import annotations

import argparse
from pathlib import Path

from .config import DEFAULT_DATA_DIR, DEFAULT_OUTPUT_DIR, DEFAULT_REPORT_DIR
from .pipeline import run_deterministic_pipeline
from .validation import validate_against_tables

DEFAULT_COEFFICIENT_PATH = Path(__file__).resolve().parents[2] / "config" / "ediaas_digestibility_coefficients.csv"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Regenerate deterministic NF top-100 accounts from final Supplementary Data 1-6.")
    parser.add_argument("--data-dir", type=Path, default=DEFAULT_DATA_DIR)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--report-dir", type=Path, default=DEFAULT_REPORT_DIR)
    parser.add_argument("--skip-structure-validation", action="store_true")
    parser.add_argument("--skip-table-validation", action="store_true")
    parser.add_argument("--ediaas-coefficients", type=Path, default=DEFAULT_COEFFICIENT_PATH)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    result = run_deterministic_pipeline(
        data_dir=args.data_dir,
        output_dir=args.output_dir,
        report_dir=args.report_dir,
        validate_structure=not args.skip_structure_validation,
        ediaas_coefficient_path=args.ediaas_coefficients,
    )
    validation = result["validation"]
    if validation.failed:
        print(f"Input validation failed with {len(validation.failed)} checks")
        return 1
    if not args.skip_table_validation:
        report = validate_against_tables(args.data_dir, result, args.report_dir)
        if report.failed:
            print(f"Table validation failed with {len(report.failed)} checks")
            return 1
        if report.limitations:
            print(f"Table validation passed with {len(report.limitations)} documented known-limitation cells")
    print("Deterministic reproduction completed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
