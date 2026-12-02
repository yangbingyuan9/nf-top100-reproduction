"""Inferential statistics with fixed-seed permutation and adjustment helpers."""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests


def kruskal_h(values: np.ndarray, labels: np.ndarray) -> float:
    groups = [values[labels == label] for label in np.unique(labels)]
    groups = [group[~np.isnan(group)] for group in groups]
    if any(len(group) == 0 for group in groups):
        return float("nan")
    return float(stats.kruskal(*groups).statistic)


def spearman_rho(values: np.ndarray, scores: np.ndarray) -> float:
    mask = np.isfinite(values) & np.isfinite(scores)
    if mask.sum() < 3:
        return float("nan")
    return float(stats.spearmanr(values[mask], scores[mask]).statistic)


def permutation_p(
    values: np.ndarray,
    labels: np.ndarray,
    statistic: Callable[[np.ndarray, np.ndarray], float],
    n_permutations: int,
    seed: int,
) -> tuple[float, float, float, float]:
    """Return observed statistic, plus-one permutation P, exceedance count and Monte Carlo SE."""

    values = np.asarray(values, dtype=float)
    labels = np.asarray(labels)
    observed = float(statistic(values, labels))
    rng = np.random.default_rng(seed)
    exceedances = 0
    permuted = labels.copy()
    for _ in range(n_permutations):
        rng.shuffle(permuted)
        current = float(statistic(values, permuted))
        if current >= observed - 1e-12:
            exceedances += 1
    p_value = (exceedances + 1) / (n_permutations + 1)
    mcse = np.sqrt(p_value * (1.0 - p_value) / (n_permutations + 1))
    return observed, float(p_value), float(exceedances), float(mcse)


def spearman_permutation_p(values: np.ndarray, scores: np.ndarray, n_permutations: int, seed: int) -> tuple[float, float, float, float]:
    """Permutation test for an absolute two-sided Spearman statistic."""

    values = np.asarray(values, dtype=float)
    scores = np.asarray(scores, dtype=float)
    observed = abs(spearman_rho(values, scores))
    rng = np.random.default_rng(seed)
    exceedances = 0
    permuted = scores.copy()
    for _ in range(n_permutations):
        rng.shuffle(permuted)
        current = abs(spearman_rho(values, permuted))
        if current >= observed - 1e-12:
            exceedances += 1
    p_value = (exceedances + 1) / (n_permutations + 1)
    mcse = np.sqrt(p_value * (1.0 - p_value) / (n_permutations + 1))
    return observed, float(p_value), float(exceedances), float(mcse)


def benjamini_hochberg(p_values: pd.Series | np.ndarray) -> np.ndarray:
    """Return Benjamini-Hochberg adjusted q values."""

    p_values = np.asarray(p_values, dtype=float)
    adjusted = np.full_like(p_values, np.nan, dtype=float)
    valid = np.isfinite(p_values)
    if valid.any():
        adjusted[valid] = multipletests(p_values[valid], alpha=0.05, method="fdr_bh")[1]
    return adjusted


def benjamini_yekutieli(p_values: pd.Series | np.ndarray) -> np.ndarray:
    """Return Benjamini-Yekutieli adjusted q values."""

    p_values = np.asarray(p_values, dtype=float)
    adjusted = np.full_like(p_values, np.nan, dtype=float)
    valid = np.isfinite(p_values)
    if valid.any():
        adjusted[valid] = multipletests(p_values[valid], alpha=0.05, method="fdr_by")[1]
    return adjusted


def group_descriptives(values: pd.Series, groups: pd.Series) -> pd.DataFrame:
    """Return group count, mean, SD, median and quantiles for one endpoint."""

    frame = pd.DataFrame({"value": values, "group": groups}).dropna()
    return frame.groupby("group", sort=True)["value"].agg(
        n="count",
        mean="mean",
        sample_sd="std",
        median="median",
        q1=lambda s: s.quantile(0.25),
        q3=lambda s: s.quantile(0.75),
        minimum="min",
        maximum="max",
    ).reset_index()


def bootstrap_mean_interval(values: np.ndarray, draws: int, seed: int, alpha: float = 0.05) -> tuple[float, float, float]:
    """Percentile interval for the mean from complete-item resampling."""

    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if len(values) == 0:
        return float("nan"), float("nan"), float("nan")
    rng = np.random.default_rng(seed)
    means = np.empty(draws, dtype=float)
    for index in range(draws):
        means[index] = rng.choice(values, size=len(values), replace=True).mean()
    lower, upper = np.quantile(means, [alpha / 2, 1 - alpha / 2])
    return float(means.mean()), float(lower), float(upper)
