from __future__ import annotations

import math
from typing import Callable

import numpy as np
import pandas as pd
from scipy import stats


def _paired_values(data: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    clean = data[["expression_z", "activity_z"]].dropna()
    return clean["expression_z"].to_numpy(), clean["activity_z"].to_numpy()


def _bootstrap_ci(
    x: np.ndarray,
    y: np.ndarray,
    statistic: Callable[[np.ndarray, np.ndarray], float],
    seed: int = 2026,
    samples: int = 1000,
) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    estimates: list[float] = []
    for _ in range(samples):
        indices = rng.integers(0, len(x), len(x))
        x_sample = x[indices]
        y_sample = y[indices]
        if np.std(x_sample) == 0 or np.std(y_sample) == 0:
            continue
        estimates.append(float(statistic(x_sample, y_sample)))
    lower, upper = np.percentile(estimates, [2.5, 97.5])
    return float(lower), float(upper)


def _spearman_statistic(x: np.ndarray, y: np.ndarray) -> float:
    x_ranks = stats.rankdata(x)
    y_ranks = stats.rankdata(y)
    return float(np.corrcoef(x_ranks, y_ranks)[0, 1])


def pair_summary(data: pd.DataFrame, bootstrap_samples: int = 1000) -> dict[str, object]:
    x, y = _paired_values(data)
    if len(x) < 4:
        raise ValueError("At least four complete cell lines are required.")

    pearson = stats.pearsonr(x, y)
    spearman = stats.spearmanr(x, y)
    regression = stats.linregress(x, y)
    pearson_ci = pearson.confidence_interval(confidence_level=0.95)
    spearman_ci = (
        _bootstrap_ci(x, y, _spearman_statistic, samples=bootstrap_samples)
        if bootstrap_samples > 0
        else (math.nan, math.nan)
    )

    groups = [
        group["activity_z"].dropna().to_numpy()
        for _, group in data.groupby("tissue", observed=True)
        if group["activity_z"].notna().sum() >= 2
    ]
    kruskal = stats.kruskal(*groups) if len(groups) >= 2 else None

    return {
        "n": int(len(x)),
        "pearson_r": float(pearson.statistic),
        "pearson_p": float(pearson.pvalue),
        "pearson_ci_low": float(pearson_ci.low),
        "pearson_ci_high": float(pearson_ci.high),
        "spearman_rho": float(spearman.statistic),
        "spearman_p": float(spearman.pvalue),
        "spearman_ci_low": spearman_ci[0],
        "spearman_ci_high": spearman_ci[1],
        "slope": float(regression.slope),
        "intercept": float(regression.intercept),
        "slope_stderr": float(regression.stderr),
        "kruskal_h": float(kruskal.statistic) if kruskal else math.nan,
        "kruskal_p": float(kruskal.pvalue) if kruskal else math.nan,
    }


def leave_one_tissue_out(data: pd.DataFrame) -> pd.DataFrame:
    records = []
    for tissue in sorted(data["tissue"].dropna().unique()):
        subset = data[data["tissue"] != tissue]
        summary = pair_summary(subset, bootstrap_samples=0)
        records.append(
            {
                "excluded_tissue": tissue,
                "n": summary["n"],
                "pearson_r": summary["pearson_r"],
                "spearman_rho": summary["spearman_rho"],
            }
        )
    return pd.DataFrame(records)


def format_p_value(value: float) -> str:
    return "<0.001" if value < 0.001 else f"{value:.3f}"
