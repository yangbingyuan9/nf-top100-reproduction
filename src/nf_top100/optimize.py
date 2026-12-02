"""Quality-constrained formulated-feed mixtures solved with HiGHS."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.optimize import linprog

from .indicators import EDIAAS_REFERENCE_PATTERN


@dataclass
class MixtureResult:
    status: str
    feed_density: float
    mixture_ep: float
    achieved_ediaas: float
    achieved_nrf92: float
    active_items: int
    shares: pd.Series
    message: str


def _linear_ediaas_constraints(frame: pd.DataFrame, target: float) -> tuple[np.ndarray, np.ndarray]:
    protein = frame["protein_g_per_100g"].to_numpy(dtype=float)
    coefficient = frame["digestibility_coefficient"].to_numpy(dtype=float)
    rows = []
    for category, parameter in EDIAAS_REFERENCE_PATTERN.items():
        ratio = frame[f"ediaas_ratio_{category}"].to_numpy(dtype=float)
        digestible_scaled = ratio * protein * coefficient
        rows.append(digestible_scaled - target / 100.0 * protein)
    return -np.asarray(rows), np.zeros(len(rows))


def solve_quality_mixture(frame: pd.DataFrame, scenario: str, targets: dict[str, float]) -> MixtureResult:
    """Solve one quality-constrained mixture with nonnegative shares summing to one."""

    required = [
        "ASFIS code",
        "feed_density",
        "ep",
        "protein_g_per_100g",
        "digestibility_coefficient",
        "nrf92",
    ]
    missing = [column for column in required if column not in frame.columns]
    if missing:
        raise ValueError(f"Missing quality-mixture columns {missing}")
    frame = frame.dropna(subset=required).copy()
    if frame.empty:
        return MixtureResult("infeasible", np.nan, np.nan, np.nan, np.nan, 0, pd.Series(dtype=float), "No eligible items")

    objective = frame["feed_density"].to_numpy(dtype=float)
    equality = np.ones((1, len(frame)))
    ub_rows = []
    ub_values = []
    if scenario in {"ediaas", "joint"}:
        rows, values = _linear_ediaas_constraints(frame, targets["conditional_ediaas"])
        ub_rows.append(rows)
        ub_values.append(values)
    if scenario in {"nrf92", "joint"}:
        ub_rows.append(-frame["nrf92"].to_numpy(dtype=float).reshape(1, -1))
        ub_values.append(np.array([-targets["nrf92"]]))
    result = linprog(
        c=objective,
        A_ub=np.vstack(ub_rows) if ub_rows else None,
        b_ub=np.concatenate(ub_values) if ub_values else None,
        A_eq=equality,
        b_eq=np.array([1.0]),
        bounds=[(0.0, None)] * len(frame),
        method="highs",
    )
    if not result.success:
        return MixtureResult("infeasible", np.nan, np.nan, np.nan, np.nan, 0, pd.Series(dtype=float), result.message)

    shares_array = result.x
    protein = frame["protein_g_per_100g"].to_numpy(dtype=float)
    coefficient = frame["digestibility_coefficient"].to_numpy(dtype=float)
    mixture_protein = shares_array @ protein
    category_scores = []
    for category in EDIAAS_REFERENCE_PATTERN:
        ratio = frame[f"ediaas_ratio_{category}"].to_numpy(dtype=float)
        category_scores.append(100.0 * (shares_array @ (ratio * protein * coefficient)) / mixture_protein)
    achieved_ediaas = float(np.min(category_scores))
    achieved_nrf92 = float(shares_array @ frame["nrf92"].to_numpy(dtype=float))
    mixture_ep = float(shares_array @ frame["ep"].to_numpy(dtype=float))
    shares = pd.Series(shares_array, index=frame["ASFIS code"].astype(str), name="share")
    return MixtureResult(
        status="optimal",
        feed_density=float(result.fun),
        mixture_ep=mixture_ep,
        achieved_ediaas=achieved_ediaas,
        achieved_nrf92=achieved_nrf92,
        active_items=int(np.sum(shares_array > 1e-10)),
        shares=shares,
        message=result.message,
    )


def quality_scenarios(items: pd.DataFrame, delta_edible_t: float, group_column: str = "tl_group") -> pd.DataFrame:
    """Run eDIAAS, NRF9.2 and joint quality-constrained scenarios by group."""

    frame = items.copy()
    frame["feed_density"] = 100.0 * frame["fcr"] / frame["ep"]
    targets = {
        "conditional_ediaas": float(frame["conditional_ediaas"].mean()),
        "nrf92": float(frame["nrf92"].mean()),
    }
    records: list[dict] = []
    for scenario in ["ediaas", "nrf92", "joint"]:
        for group, group_frame in frame.groupby(group_column, sort=True):
            result = solve_quality_mixture(group_frame, scenario, targets)
            records.append(
                {
                    "scenario": scenario,
                    "group": group,
                    "target_ediaas": targets["conditional_ediaas"],
                    "target_nrf92": targets["nrf92"],
                    "achieved_ediaas": result.achieved_ediaas,
                    "achieved_nrf92": result.achieved_nrf92,
                    "feed_density_g_per_100g_edible": result.feed_density,
                    "mixture_ep": result.mixture_ep,
                    "increment_feed_t": delta_edible_t * result.feed_density / 100.0,
                    "active_items": result.active_items,
                    "status": result.status,
                    "message": result.message,
                }
            )
    return pd.DataFrame(records)
