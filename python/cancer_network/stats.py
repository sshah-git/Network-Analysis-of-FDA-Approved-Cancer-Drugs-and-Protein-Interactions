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
    """Freedman-Lane permutation test for the partial Spearman correlation
    between x and y, controlling for z (Freedman & Lane, 1983; see Winkler
    et al. 2014, "Permutation inference for the general linear model", for
    the general-linear-model framing this follows).

    This replaces an earlier implementation that permuted x directly while
    keeping (y, z) paired. That naive scheme is only valid when x and z are
    independent: shuffling x destroys the real x-z relationship along with
    the x-y one, so when x and z are themselves correlated (as N_Compounds
    and N_EuropePMC_Title_Hits are here, rho~0.25) it builds a null
    distribution that doesn't actually correspond to "x has no partial
    association with y given z" - a real problem documented in the
    partial-correlation/partial-Mantel permutation literature (Anderson &
    Legendre 1999; Legendre 2000) independent of its magnitude in any one
    simulation. Freedman-Lane instead preserves the fitted rank(y)~rank(z)
    relationship from the reduced model and only shuffles what that model
    doesn't explain, which is the actual reason it's used here rather than
    a specific empirically-measured gap between the two methods - but that
    is a conditional property, not an unconditional guarantee: it relies on
    the reduced model being a reasonable fit (approximately linear in rank
    space) and on its residuals being exchangeable under the null (see the
    Assumptions note at the end of this docstring). It is not automatically
    exact under an arbitrary x-z relationship or an arbitrary residual
    structure. The simulations below exercise a family of linear-Gaussian
    data-generating processes across several x-z correlation strengths and
    sample sizes; that's evidence Freedman-Lane is well-calibrated under
    the conditions actually tested, not a proof of validity for every
    possible x-z relationship or residual structure.
    (An earlier, less careful 150-trial check reported the naive scheme at
    ~8.7% vs. a nominal 5% in a strongly-confounded linear-Gaussian
    simulation; repeating that comparison with more trials, more x-z
    strengths and sample sizes, and a paired design found that number was
    mostly Monte Carlo noise - see tests/validate_freedman_lane_calibration.py
    and tests/test_stats.py's TestPermutationCalibration docstrings for the
    full, honest account.) See tests/test_stats.py for a fast calibration/
    power regression check, and tests/validate_freedman_lane_calibration.py
    for a slower, more thorough study across multiple x-z correlation
    strengths and sample sizes with Monte Carlo uncertainty reported
    alongside each rejection rate (run via `.venv/bin/python -m tests.
    validate_freedman_lane_calibration`; results in rq1/results/
    permutation_calibration_validation.csv) - that grid (2000 trials/cell,
    the more meaningful calibration evidence; the fast check in
    tests/test_stats.py below is a 300-trial regression guard, not a
    substitute for it) finds Freedman-Lane well-calibrated: 11 of 12
    conditions' 95% Wilson CIs comfortably contain alpha=0.05, and the
    twelfth is only marginally outside it. If each cell's interval had its
    stated marginal coverage and the 12 cells were independent, ~0.6 false
    exclusions would be expected by chance alone, so one marginal miss
    isn't compelling evidence of a problem there specifically - though the
    12 cells are not actually independent of each other (the grid script
    reuses the same seed=trial sequence for the permutation step across all
    12 cells, only the underlying x/y/z data differs per cell), so that 0.6
    figure is an informal heuristic, not a rigorous joint-probability claim.

    Procedure, worked in rank space since Spearman correlation is the
    Pearson correlation of ranks:
      1. Rank-transform y and z (x's ranks are also needed for the
         correlation but never get shuffled, so they're computed fresh each
         call via partial_spearman and don't need to be cached here).
      2. Fit the reduced model rank(y) ~ rank(z) by OLS; keep its residuals
         and fitted values. This captures exactly the y-z relationship the
         real data has.
      3. For each of n_perm permutations: shuffle the reduced-model
         residuals and add them back onto the fitted values, producing a
         synthetic y* that preserves the real y-z relationship but
         randomizes whatever part of y that relationship doesn't explain -
         exactly the part a genuine x effect would show up in.
      4. Recompute the partial Spearman correlation of x and y* controlling
         z (re-ranking y* each time, since it's a continuous surrogate, not
         itself a rank), and compare |that| to the observed |partial rho|.

    On re-ranking y* in step 4 (rather than feeding the raw fitted+residual
    surrogate straight into the correlation): the quantity being tested is a
    *Spearman* partial correlation, which is defined as the Pearson
    correlation of ranks - that's true of the observed statistic (computed
    by partial_spearman, which ranks x, y, and z before correlating) and it
    has to stay true of every permutation's statistic too, or the null
    distribution isn't built from the same estimator as the one applied to
    the real data. y* = fitted_y + permuted_residual is a continuous value,
    not itself a rank (not a permutation of 1..n), so using it directly
    would silently swap in a Pearson-flavored statistic for y specifically
    while x and z stay rank-based - a hybrid that no longer estimates
    Spearman's rho and would be inconsistent with the observed statistic's
    definition. Re-ranking keeps every permutation's statistic the same
    rank-correlation-of-ranks construction as the real one. Checked
    empirically too, not just by this argument: across 300 simulated trials
    each for a null (x-z confounded, no real x-y effect) and an
    alternative (real injected partial effect) case, re-ranking versus not
    gave p-values correlated at rho>0.997 and nearly identical rejection
    rates at alpha=0.05 (re-ranking is the only one with a defensible
    justification, but in practice it is not a result-changing choice here).

    y is treated as the modeled "response" and x as the predictor of
    interest - a directional choice Freedman-Lane requires even though
    partial correlation itself is symmetric. Swapping x and y asks a
    related but distinct question (whatever part of x isn't explained by z,
    does it line up with y) and need not give an identical p-value. Here
    y=PPI_Degree_All is the natural choice for RQ1's call site: research_
    attention.py already frames this as explaining PPI degree by
    publication attention, so keeping degree as the modeled response
    matches that framing.

    Assumes the reduced model is reasonably linear in ranks and that its
    residuals are exchangeable under the null that x has no partial
    association with y given z - the standard Freedman-Lane assumption, and
    the reason this remains valid when x and z are correlated (unlike the
    naive scheme it replaces). This is an assumption to check, not a
    property that holds unconditionally: the calibration simulations in
    tests/validate_freedman_lane_calibration.py only test it under a family
    of linear-Gaussian data-generating processes across several x-z
    strengths and sample sizes, so good calibration there is evidence the
    assumption holds for data that looks like that, not a demonstration
    that it holds for arbitrary non-linear x-z relationships or other
    residual structures.
    """
    rng = np.random.default_rng(seed)
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    z = np.asarray(z, dtype=float)

    observed = partial_spearman(x, y, z)["rho"]
    if observed is None:
        return {"observed_rho": None, "p_value": None, "n_perm": n_perm, "n_perm_valid": 0, "method": "freedman_lane"}

    rank_x = stats.rankdata(x)
    rank_y = stats.rankdata(y)
    rank_z = stats.rankdata(z)

    # Reduced model rank(y) ~ rank(z); r_xz is fixed across permutations
    # since x and z are never touched, so it's computed once up front.
    reduced_fit = stats.linregress(rank_z, rank_y)
    fitted_y = reduced_fit.intercept + reduced_fit.slope * rank_z
    residuals_y = rank_y - fitted_y
    r_xz = float(np.corrcoef(rank_x, rank_z)[0, 1])

    count = 0
    valid = 0
    for _ in range(n_perm):
        y_star = fitted_y + rng.permutation(residuals_y)
        rank_y_star = stats.rankdata(y_star)

        r_xy = np.corrcoef(rank_x, rank_y_star)[0, 1]
        r_yz = np.corrcoef(rank_y_star, rank_z)[0, 1]
        denom = math.sqrt((1 - r_xz**2) * (1 - r_yz**2))
        if denom == 0:
            continue
        r_partial = (r_xy - r_xz * r_yz) / denom
        if math.isnan(r_partial):
            continue

        valid += 1
        if abs(r_partial) >= abs(observed):
            count += 1

    p_value = (count + 1) / (valid + 1) if valid else None
    return {
        "observed_rho": observed,
        "p_value": p_value,
        "n_perm": n_perm,
        "n_perm_valid": valid,
        "method": "freedman_lane",
    }
