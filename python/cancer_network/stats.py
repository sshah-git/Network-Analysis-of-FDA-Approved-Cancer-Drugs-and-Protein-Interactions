"""Spearman rank correlation with significance, shared by rq1.investigate_hub_rankings
and rq1.compare_interaction_types.

With only 29 target proteins, a correlation point estimate alone (e.g. rho =
0.083) doesn't say whether that's distinguishable from no relationship at all -
a p-value and confidence interval are needed to interpret it honestly rather
than reading a small rho as proof of "no relationship".

The confidence interval uses a Fisher z-transform of rho with the
Bonett-Wright (2000) standard error for Spearman correlations specifically
(SE = sqrt((1 + rho^2/2) / (n - 3)), not the plain Pearson 1/sqrt(n-3)
formula). This is a large-sample approximation - with n=29 it's indicative,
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


def partial_spearman(x, y, z, confidence: float = 0.95) -> dict:
    """Partial Spearman correlation between x and y, controlling for z, with
    its own significance test - the standard approach (the same one R's
    ppcor::pcor.test and Python's pingouin.partial_corr use for method=
    "spearman"): combine the three pairwise Spearman correlations via the
    partial-correlation formula, then test significance with the usual
    partial-correlation t-test (df = n - 3 for one control variable).

    This replaces an OLS-residualize-then-rank-correlate approach (regress
    log(y) on log(z), then Spearman-correlate x against the residuals): that
    two-step hybrid doesn't have an established sampling distribution for its
    own significance test, whereas this formula's t-test is the textbook one.
    Verified against an independent cross-check - residualizing rank(x) and
    rank(y) on rank(z) via OLS and taking the Pearson correlation of the
    residuals, which is mathematically equivalent and should agree to
    floating-point precision for a well-conditioned (non-degenerate-rank) case.

    The confidence interval reuses the Fisher z-transform / Bonett-Wright
    standard error from spearman_with_ci, substituting df = n - 3 (the
    correct degrees of freedom here, df = n - 2 - k for k=1 control
    variable) for the n - 3 used there for a different reason (k=0 control
    variables) - the same formula, not the same justification.
    """
    r_xy = stats.spearmanr(x, y).statistic
    r_xz = stats.spearmanr(x, z).statistic
    r_yz = stats.spearmanr(y, z).statistic

    n = len(x)
    df = n - 3

    result = {
        "rho": None,
        "n": n,
        "df": df,
        "p_value": None,
        "ci_low": None,
        "ci_high": None,
        "pairwise": {"xy": float(r_xy), "xz": float(r_xz), "yz": float(r_yz)},
    }

    denom = math.sqrt((1 - r_xz**2) * (1 - r_yz**2))
    if denom == 0:
        return result

    r_partial = (r_xy - r_xz * r_yz) / denom
    result["rho"] = float(r_partial)

    if df > 0 and abs(r_partial) < 1:
        t_stat = r_partial * math.sqrt(df / (1 - r_partial**2))
        result["p_value"] = float(2 * stats.t.sf(abs(t_stat), df))

        z_fisher = math.atanh(r_partial)
        se = math.sqrt((1 + r_partial**2 / 2) / df)
        z_crit = stats.norm.ppf(1 - (1 - confidence) / 2)
        result["ci_low"] = float(math.tanh(z_fisher - z_crit * se))
        result["ci_high"] = float(math.tanh(z_fisher + z_crit * se))

    return result
