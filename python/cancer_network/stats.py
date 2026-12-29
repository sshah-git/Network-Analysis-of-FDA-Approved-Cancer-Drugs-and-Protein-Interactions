"""Spearman rank correlation with significance, shared by rq1.investigate_hub_rankings
and rq1.compare_interaction_types.

With only 28 target proteins, a correlation point estimate alone (e.g. rho =
0.083) doesn't say whether that's distinguishable from no relationship at all -
a p-value and confidence interval are needed to interpret it honestly rather
than reading a small rho as proof of "no relationship".

The confidence interval uses a Fisher z-transform of rho with the
Bonett-Wright (2000) standard error for Spearman correlations specifically
(SE = sqrt((1 + rho^2/2) / (n - 3)), not the plain Pearson 1/sqrt(n-3)
formula). This is a large-sample approximation - with n=28 it's indicative,
not exact, and is reported as such.
"""
from __future__ import annotations

import math

from scipy import stats


def spearman_with_ci(x, y, confidence: float = 0.95) -> dict:
    rho, p_value = stats.spearmanr(x, y)
    n = len(x)

    result = {"rho": float(rho), "n": n, "p_value": float(p_value), "ci_low": None, "ci_high": None}

    if n > 3 and abs(rho) < 1:
        z = math.atanh(rho)
        se = math.sqrt((1 + rho**2 / 2) / (n - 3))
        z_crit = stats.norm.ppf(1 - (1 - confidence) / 2)
        result["ci_low"] = float(math.tanh(z - z_crit * se))
        result["ci_high"] = float(math.tanh(z + z_crit * se))

    return result
