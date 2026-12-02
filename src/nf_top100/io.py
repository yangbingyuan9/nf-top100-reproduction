"""Input loading, structural validation and provenance hashing."""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable

import pandas as pd
from openpyxl import load_workbook

from .config import DATA_FILES, HEADER_ROWS, TABLE_FILES


@dataclass
class ValidationResult:
    """Structured validation result for one check."""

    name: str
    status: str
    detail: str
    severity: str = "error"


@dataclass
class InputValidation:
    """Collection of validation checks and file hashes."""

    checks: list[ValidationResult] = field(default_factory=list)
    hashes: dict[str, str] = field(default_factory=dict)

    def add(self, name: str, ok: bool, detail: str, severity: str = "error") -> None:
        self.checks.append(
            ValidationResult(name=name, status="PASS" if ok else "FAIL", detail=detail, severity=severity)
        )

    @property
    def failed(self) -> list[ValidationResult]:
        return [check for check in self.checks if check.status == "FAIL"]

    def to_dict(self) -> dict:
        return {
            "checks": [check.__dict__ for check in self.checks],
            "hashes": self.hashes,
            "failed_count": len(self.failed),
        }

    def write_json(self, path: Path) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(self.to_dict(), indent=2, ensure_ascii=False), encoding="utf-8")


def sha256_file(path: Path) -> str:
    """Return the SHA-256 hash of a file without loading it into memory."""

    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def normalize_name(value: object) -> str:
    """Normalize a column name for robust matching."""

    text = str(value).strip().lower()
    text = text.replace("–", "-").replace("—", "-")
    return re.sub(r"[^a-z0-9]+", "", text)


def find_column(frame: pd.DataFrame, candidates: Iterable[str]) -> str:
    """Find a column using exact normalized matching, then prefix matching."""

    normalized = {normalize_name(column): column for column in frame.columns}
    candidate_keys = [normalize_name(candidate) for candidate in candidates]
    for key in candidate_keys:
        if key in normalized:
            return normalized[key]
    for key in candidate_keys:
        matches = [column for column_key, column in normalized.items() if column_key.startswith(key)]
        if len(matches) == 1:
            return matches[0]
    matches = [column for column_key, column in normalized.items() if any(key in column_key for key in candidate_keys)]
    if len(matches) == 1:
        return matches[0]
    raise KeyError(f"Could not resolve column. Candidates={list(candidates)!r}. Available={list(frame.columns)!r}")


def numeric_series(frame: pd.DataFrame, candidates: Iterable[str]) -> pd.Series:
    """Return a numeric series from a robustly resolved workbook column."""

    column = find_column(frame, candidates)
    return pd.to_numeric(frame[column], errors="coerce")


def read_sheet(data_dir: Path, dataset: str, sheet: str, nrows: int | None = None) -> pd.DataFrame:
    """Read one final workbook sheet using its locked Excel header row."""

    filename = DATA_FILES.get(dataset) or TABLE_FILES.get(dataset)
    if filename is None:
        raise KeyError(f"Unknown dataset {dataset}")
    header_row = HEADER_ROWS[(dataset, sheet)]
    path = data_dir / filename
    frame = pd.read_excel(
        path,
        sheet_name=sheet,
        header=header_row - 1,
        nrows=nrows,
        engine="openpyxl",
        keep_default_na=False,
    )
    frame = frame.dropna(how="all")
    frame.columns = [str(column).strip() for column in frame.columns]
    return frame


def read_workbook(data_dir: Path, dataset: str, sheets: Iterable[str]) -> dict[str, pd.DataFrame]:
    """Read a selected set of sheets from a final workbook."""

    return {sheet: read_sheet(data_dir, dataset, sheet) for sheet in sheets}


def load_data(data_dir: Path) -> dict[str, dict[str, pd.DataFrame]]:
    """Load the six final Supplementary Data workbooks used as computational inputs."""

    return {
        "data1": read_workbook(data_dir, "data1", ["Five_year_summary", "Five_year_records", "Annual_summary", "Annual_records"]),
        "data2": read_workbook(data_dir, "data2", ["Item_summary", "Nutrient_records", "Definitions"]),
        "data3": read_workbook(data_dir, "data3", ["Harvest_item_summary"]),
        "data4": read_workbook(data_dir, "data4", ["FCR_item_summary"]),
        "data5": read_workbook(data_dir, "data5", ["Stage_requirements", "Item_index", "Stage_assignment", "Nutrient_dictionary"]),
        "data6": read_workbook(data_dir, "data6", ["Item_summary", "Item_provenance"]),
    }


def formula_count(path: Path) -> int:
    """Count literal formula cells in a workbook."""

    workbook = load_workbook(path, read_only=True, data_only=False)
    count = 0
    try:
        for sheet in workbook.worksheets:
            for row in sheet.iter_rows():
                for cell in row:
                    if isinstance(cell.value, str) and cell.value.startswith("="):
                        count += 1
    finally:
        workbook.close()
    return count


def validate_inputs(data_dir: Path) -> InputValidation:
    """Validate final input files, hashes, sheets, dimensions, keys and static values."""

    result = InputValidation()
    expected_sheets = {
        "data1": ["Five_year_summary", "Five_year_records", "Annual_summary", "Annual_records", "Notes"],
        "data2": ["Item_summary", "Nutrient_records", "Definitions", "References", "Estimation_lineage", "Model_diagnostics", "Notes"],
        "data3": ["Harvest_item_summary", "Harvest_provenance", "Definitions", "References", "Notes"],
        "data4": ["FCR_item_summary", "FCR_models", "FCR_evidence", "Definitions", "References", "Notes"],
        "data5": ["Stage_requirements", "Item_index", "Stage_assignment", "Nutrient_dictionary", "Boundary_models", "Cobia_source", "Cell_audit", "Definitions", "References", "Notes"],
        "data6": ["Item_summary", "Yield_evidence", "Item_provenance", "Eligibility_summary", "Definitions", "References", "Notes"],
    }
    expected_dimensions = {
        ("data1", "Five_year_records"): (600, 10),
        ("data1", "Annual_records"): (3000, 12),
        ("data2", "Item_summary"): (100, 51),
        ("data2", "Nutrient_records"): (4700, 17),
        ("data3", "Harvest_item_summary"): (100, 14),
        ("data4", "FCR_item_summary"): (100, 11),
        ("data5", "Stage_requirements"): (24234, 26),
        ("data5", "Item_index"): (100, 38),
        ("data5", "Stage_assignment"): (577, 20),
        ("data5", "Nutrient_dictionary"): (42, 8),
        ("data6", "Item_summary"): (100, 15),
        ("data6", "Item_provenance"): (100, 20),
    }

    for dataset, filename in DATA_FILES.items():
        path = data_dir / filename
        exists = path.exists()
        result.add(f"{dataset} exists", exists, str(path))
        if not exists:
            continue
        file_hash = sha256_file(path)
        result.hashes[dataset] = file_hash
        workbook = load_workbook(path, read_only=True, data_only=False)
        try:
            sheet_names = workbook.sheetnames
        finally:
            workbook.close()
        missing = sorted(set(expected_sheets[dataset]) - set(sheet_names))
        result.add(f"{dataset} required sheets", not missing, f"missing={missing}")
        formulas = formula_count(path)
        result.add(f"{dataset} static values", formulas == 0, f"formula_count={formulas}", severity="warning")

    # Provenance hashes for the final validation workbooks (Tables 1-5). Their
    # presence is not enforced here; hashes are recorded when the files exist.
    from .config import TABLE_FILES

    for table, filename in TABLE_FILES.items():
        path = data_dir / filename
        if path.exists():
            result.hashes[table] = sha256_file(path)

    for (dataset, sheet), expected in expected_dimensions.items():
        frame = read_sheet(data_dir, dataset, sheet)
        actual = (len(frame), len(frame.columns))
        result.add(f"{dataset}.{sheet} dimensions", actual == expected, f"actual={actual}, expected={expected}")

    data1_records = read_sheet(data_dir, "data1", "Five_year_records")
    period = data1_records["Five-year period"].astype(str).str.replace("–", "-", regex=False)
    latest = data1_records.loc[period.eq("2020-2024")]
    codes = set(latest["ASFIS code"].astype(str))
    result.add("data1 locked cohort n", len(codes) == 100, f"n={len(codes)}")
    for dataset, sheet in [
        ("data2", "Item_summary"),
        ("data3", "Harvest_item_summary"),
        ("data4", "FCR_item_summary"),
        ("data5", "Item_index"),
        ("data6", "Item_summary"),
    ]:
        frame = read_sheet(data_dir, dataset, sheet)
        column = "ASFIS code" if "ASFIS code" in frame.columns else "ASFIS"
        current_codes = set(frame[column].astype(str))
        result.add(f"{dataset} ASFIS key alignment", current_codes == codes, f"n={len(current_codes)}")

    stage_requirements = read_sheet(data_dir, "data5", "Stage_requirements")
    stage_assignment = read_sheet(data_dir, "data5", "Stage_assignment")
    result.add(
        "data5 stage keys",
        stage_requirements["Stage ID"].nunique() == 577 and set(stage_requirements["Stage ID"]) == set(stage_assignment["Calibration ID"]),
        f"requirements={stage_requirements['Stage ID'].nunique()}, assignment={len(stage_assignment)}",
    )
    result.add(
        "data5 nutrient records",
        len(stage_requirements) == 24234 and stage_requirements["Nutrient code"].nunique() == 42,
        f"rows={len(stage_requirements)}, nutrients={stage_requirements['Nutrient code'].nunique()}",
    )
    return result


def write_hash_manifest(data_dir: Path, path: Path) -> dict[str, str]:
    """Write hashes for the six computational input workbooks."""

    manifest = {dataset: sha256_file(data_dir / filename) for dataset, filename in DATA_FILES.items() if (data_dir / filename).exists()}
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return manifest
