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

import numpy as np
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


def bootstrap_spearman_ci(x, y, confidence: float = 0.95, n_boot: int = 10000, seed: int = 0) -> dict:
    """Percentile-bootstrap CI for Spearman rho: resample (x, y) pairs with
    replacement n_boot times and take the empirical percentiles of the
    resulting rho distribution, instead of relying on the Fisher-z/Bonett-
    Wright large-sample approximation in spearman_with_ci. With only ~29
    data points, this is a useful cross-check that doesn't assume the
    asymptotic approximation holds.
    """
    rng = np.random.default_rng(seed)
    x = np.asarray(x)
    y = np.asarray(y)
    n = len(x)

    boot_rhos = np.empty(n_boot)
    for i in range(n_boot):
        idx = rng.integers(0, n, n)
        boot_rhos[i] = stats.spearmanr(x[idx], y[idx]).statistic
    boot_rhos = boot_rhos[~np.isnan(boot_rhos)]

    alpha = 1 - confidence
    ci_low, ci_high = np.percentile(boot_rhos, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return {"ci_low": float(ci_low), "ci_high": float(ci_high), "n_boot": n_boot, "n_boot_valid": int(len(boot_rhos))}


def permutation_pvalue_spearman(x, y, n_perm: int = 10000, seed: int = 0) -> dict:
    """Permutation-test p-value for Spearman rho: shuffle y relative to x
    n_perm times (breaking the pairing, preserving each variable's own
    distribution), and report the fraction of shuffles with |rho| at least
    as large as the observed |rho|. Makes no distributional assumption
    about n, unlike the t-test used for the asymptotic p-value.
    """
    rng = np.random.default_rng(seed)
    x = np.asarray(x)
    y = np.asarray(y)
    observed = float(stats.spearmanr(x, y).statistic)

    count = 0
    for _ in range(n_perm):
        y_perm = rng.permutation(y)
        r = stats.spearmanr(x, y_perm).statistic
        if abs(r) >= abs(observed):
            count += 1
    p_value = (count + 1) / (n_perm + 1)
    return {"observed_rho": observed, "p_value": float(p_value), "n_perm": n_perm}


def bootstrap_partial_spearman_ci(x, y, z, confidence: float = 0.95, n_boot: int = 10000, seed: int = 0) -> dict:
    """Percentile-bootstrap CI for the partial Spearman correlation (see
    partial_spearman), resampling (x, y, z) triples with replacement.
    """
    rng = np.random.default_rng(seed)
    x = np.asarray(x)
    y = np.asarray(y)
    z = np.asarray(z)
    n = len(x)

    boot_rhos = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        r = partial_spearman(x[idx], y[idx], z[idx])["rho"]
        if r is not None and not math.isnan(r):
            boot_rhos.append(r)
    boot_rhos = np.array(boot_rhos)

    alpha = 1 - confidence
    ci_low, ci_high = np.percentile(boot_rhos, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return {"ci_low": float(ci_low), "ci_high": float(ci_high), "n_boot": n_boot, "n_boot_valid": int(len(boot_rhos))}


def permutation_pvalue_partial_spearman(x, y, z, n_perm: int = 10000, seed: int = 0) -> dict:
    """Permutation-test p-value for the partial Spearman correlation: shuffle
    x n_perm times (keeping y and z paired), recompute the partial
    correlation, and report the fraction of shuffles at least as extreme as
    the observed value.

    Note on the permutation scheme: this permutes the raw x values rather
    than residualizing x on z first (the more exact "Freedman-Lane"
    permutation scheme for conditional association tests). Full residual
    permutation is more correct when x and z are themselves correlated, but
    this simpler scheme is a standard, widely-used approximation for partial
    correlation significance testing (see e.g. Anderson & Legendre 1999) and
    is adequate here given x and z's weak pairwise correlation.
    """
    rng = np.random.default_rng(seed)
    x = np.asarray(x)
    y = np.asarray(y)
    z = np.asarray(z)
    observed = partial_spearman(x, y, z)["rho"]

    count = 0
    valid = 0
    for _ in range(n_perm):
        x_perm = rng.permutation(x)
        r = partial_spearman(x_perm, y, z)["rho"]
        if r is None or math.isnan(r):
            continue
        valid += 1
        if abs(r) >= abs(observed):
            count += 1
    p_value = (count + 1) / (valid + 1) if valid else None
    return {"observed_rho": observed, "p_value": p_value, "n_perm": n_perm, "n_perm_valid": valid}
