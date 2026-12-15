"""Uncertainty quantification per scheme section 4.3:
  - mean +/- SD over n=3 independent replicates (the valid sample unit),
  - Flyvbjerg-Petersen block averaging for single-trajectory autocorrelation,
  - Welch t-test on replicate means for between-group comparison.
"""

from __future__ import annotations
import numpy as np
from scipy import stats as sstats


def replicate_mean_sd(values):
    """values: list/array of per-replicate scalars. Returns (mean, sd, n)."""
    v = np.asarray(values, float)
    return float(v.mean()), float(v.std(ddof=1)), len(v)


def flyvbjerg_petersen(series):
    """Block-averaging error estimate for a correlated 1-D series.
    Returns (mean, sem_estimate, stat_inefficiency)."""
    x = np.asarray(series, float)
    n0 = len(x)
    x = x.copy()
    sems = []
    n = len(x)
    while n >= 4:
        m = x.mean()
        var = x.var(ddof=1)
        sems.append(np.sqrt(var / n))
        # block transform (pairwise average)
        if n % 2:
            x = x[:-1]
        x = 0.5 * (x[0::2] + x[1::2])
        n = len(x)
    sems = np.array(sems)
    sem = float(sems.max())                    # plateau estimate (conservative)
    naive = np.sqrt(np.var(np.asarray(series, float), ddof=1) / n0)
    ineff = float((sem / naive) ** 2) if naive > 0 else 1.0
    return float(np.mean(series)), sem, ineff


def welch_t(group1_values, group2_values):
    """Welch t-test on replicate-level means (n per group). Returns (t, p)."""
    a, b = np.asarray(group1_values, float), np.asarray(group2_values, float)
    if len(a) < 2 or len(b) < 2:
        return float("nan"), float("nan")
    t, p = sstats.ttest_ind(a, b, equal_var=False)
    return float(t), float(p)


def fmt(mean, sd, unit="", sig=3):
    return f"{mean:.{sig}g} ± {sd:.{sig}g} {unit}".strip()
