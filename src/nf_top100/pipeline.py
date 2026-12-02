"""Pipeline orchestration for deterministic reproduction."""

from __future__ import annotations

import json
import platform
from pathlib import Path

import numpy as np
import pandas as pd

from .accounting import (
    deterministic_accounts,
    endpoint_group_summary,
    expansion_accounts,
    expansion_baseline,
    fixed_target_summary,
)
from .config import DEFAULT_OUTPUT_DIR, DEFAULT_REPORT_DIR
from .io import InputValidation, load_data, validate_inputs
from .optimize import quality_scenarios


def environment_manifest() -> dict:
    """Record the runtime environment used for a local regeneration run."""

    import numpy
    import pandas
    import scipy
    import statsmodels

    return {
        "python": platform.python_version(),
        "numpy": numpy.__version__,
        "pandas": pandas.__version__,
        "scipy": scipy.__version__,
        "statsmodels": statsmodels.__version__,
        "platform": platform.platform(),
        "solver": "HiGHS through scipy.optimize.linprog",
    }


def write_outputs(outputs: dict[str, pd.DataFrame], output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    for name, frame in outputs.items():
        frame.to_csv(output_dir / f"{name}.csv", index=False)


def run_deterministic_pipeline(
    data_dir: Path,
    output_dir: Path = DEFAULT_OUTPUT_DIR,
    report_dir: Path = DEFAULT_REPORT_DIR,
    validate_structure: bool = True,
    ediaas_coefficient_path: Path | None = None,
) -> dict[str, object]:
    """Run Data 1-6 deterministic accounting and write derived outputs."""

    validation = validate_inputs(data_dir) if validate_structure else InputValidation()
    data = load_data(data_dir)
    accounts = deterministic_accounts(data, ediaas_coefficient_path)
    items = accounts["items"]
    targets = accounts["targets"]
    baseline = expansion_baseline(data, items)

    outputs = {
        "item_accounts": items,
        "raw_reference_inputs": accounts["raw_inputs"],
        "aggregate_reference_inputs": accounts["aggregate_inputs"],
        "endpoint_group_summary": endpoint_group_summary(items),
        "fixed_targets": targets,
        "fixed_target_group_summary": fixed_target_summary(items, targets),
        "historical_summary": accounts["historical_summary"],
        "expansion_accounts": expansion_accounts(items, targets, baseline),
        "quality_indicators": accounts["quality_indicators"],
        "quality_scenarios": quality_scenarios(items, baseline["delta_edible_t"]),
    }
    write_outputs(outputs, output_dir)

    validation.write_json(report_dir / "input_validation.json")
    baseline_path = report_dir / "expansion_baseline.json"
    baseline_path.parent.mkdir(parents=True, exist_ok=True)
    baseline_path.write_text(json.dumps(baseline, indent=2), encoding="utf-8")
    env_path = report_dir / "environment_manifest.json"
    env_path.write_text(json.dumps(environment_manifest(), indent=2), encoding="utf-8")

    return {
        "outputs": outputs,
        "validation": validation,
        "baseline": baseline,
        "output_dir": output_dir,
        "report_dir": report_dir,
    }
