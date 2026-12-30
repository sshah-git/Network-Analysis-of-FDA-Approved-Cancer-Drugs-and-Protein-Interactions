"""Tests for cancer_network.stats, focused on validating
permutation_pvalue_partial_spearman's Freedman-Lane procedure.

Background: an earlier version of permutation_pvalue_partial_spearman
permuted the raw x values directly (keeping y and z paired) to build its
null distribution. That's only valid when x and z are independent - when
they're correlated (as RQ1's N_Compounds and N_EuropePMC_Title_Hits are,
rho~0.25), shuffling x also destroys the real x-z relationship, so the
resulting null distribution doesn't correspond to the actual null
hypothesis ("x has no partial association with y given z") and the test
can be anti-conservative (rejects the null more often than its nominal
alpha, under the null). The calibration tests below reproduce that flawed
scheme (`_naive_permutation_pvalue`, defined only here, for comparison) and
confirm Freedman-Lane doesn't have the same problem.

Run with: .venv/bin/python -m pytest tests/ -v
"""
from __future__ import annotations

import math

import numpy as np
import pytest
from scipy import stats as scipy_stats

from cancer_network.stats import (
    bootstrap_partial_spearman_ci,
    partial_spearman,
    permutation_pvalue_partial_spearman,
)


def _naive_permutation_pvalue(x, y, z, n_perm: int, seed: int) -> float | None:
    """Reproduces the old, flawed permutation scheme (permute x directly,
    keeping y and z paired) purely for comparison in the calibration tests
    below. Not used anywhere in the actual package. Uses the same
    rankdata+corrcoef fast path as the production Freedman-Lane function so
    the calibration comparison isn't confounded by a speed difference.
    """
    rng = np.random.default_rng(seed)
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    z = np.asarray(z, dtype=float)
    observed = partial_spearman(x, y, z)["rho"]
    if observed is None:
        return None

    rank_y = scipy_stats.rankdata(y)
    rank_z = scipy_stats.rankdata(z)
    r_yz = float(np.corrcoef(rank_y, rank_z)[0, 1])

    count = 0
    valid = 0
    for _ in range(n_perm):
        rank_x_perm = scipy_stats.rankdata(rng.permutation(x))
        r_xy = np.corrcoef(rank_x_perm, rank_y)[0, 1]
        r_xz = np.corrcoef(rank_x_perm, rank_z)[0, 1]
        denom = math.sqrt((1 - r_xz**2) * (1 - r_yz**2))
        if denom == 0:
            continue
        r = (r_xy - r_xz * r_yz) / denom
        if math.isnan(r):
            continue
        valid += 1
        if abs(r) >= abs(observed):
            count += 1
    return (count + 1) / (valid + 1) if valid else None


def _make_confounded_null(rng: np.random.Generator, n: int, confound_strength: float = 0.7):
    """x and y both depend on z, with no direct x-y link beyond that - the
    partial correlation of x and y controlling for z should be ~0. x and z
    are correlated by construction (the scenario the naive permutation
    scheme mishandles).
    """
    z = rng.normal(size=n)
    x = confound_strength * z + rng.normal(size=n)
    y = confound_strength * z + rng.normal(size=n)
    return x, y, z


def _make_real_partial_effect(rng: np.random.Generator, n: int, confound_strength: float = 0.6, effect_strength: float = 1.0):
    """x and z both drive y, so the partial correlation of x and y
    controlling for z should be clearly nonzero.
    """
    z = rng.normal(size=n)
    x = confound_strength * z + rng.normal(size=n)
    y = confound_strength * z + effect_strength * x + rng.normal(size=n)
    return x, y, z


class TestPartialSpearmanCorrectness:
    def test_matches_residual_based_crosscheck(self):
        """partial_spearman's formula-based rho should agree with an
        independently-coded cross-check: residualize rank(x) and rank(y) on
        rank(z) via OLS, then Pearson-correlate the residuals. Mathematically
        equivalent for a well-conditioned (non-degenerate) case.
        """
        rng = np.random.default_rng(7)
        x, y, z = _make_real_partial_effect(rng, n=40)

        formula_rho = partial_spearman(x, y, z)["rho"]

        rank_x = scipy_stats.rankdata(x)
        rank_y = scipy_stats.rankdata(y)
        rank_z = scipy_stats.rankdata(z)
        resid_x = rank_x - (scipy_stats.linregress(rank_z, rank_x).slope * rank_z + scipy_stats.linregress(rank_z, rank_x).intercept)
        resid_y = rank_y - (scipy_stats.linregress(rank_z, rank_y).slope * rank_z + scipy_stats.linregress(rank_z, rank_y).intercept)
        crosscheck_rho = float(np.corrcoef(resid_x, resid_y)[0, 1])

        assert formula_rho == pytest.approx(crosscheck_rho, abs=1e-9)

    def test_null_case_rho_near_zero(self):
        rng = np.random.default_rng(1)
        x, y, z = _make_confounded_null(rng, n=50)
        result = partial_spearman(x, y, z)
        assert abs(result["rho"]) < 0.3
        assert result["p_value"] > 0.05

    def test_real_effect_case_is_significant(self):
        rng = np.random.default_rng(2)
        x, y, z = _make_real_partial_effect(rng, n=50)
        result = partial_spearman(x, y, z)
        assert result["rho"] > 0.3
        assert result["p_value"] < 0.01


class TestFreedmanLanePermutation:
    def test_agrees_with_asymptotic_test_on_null_confound(self):
        rng = np.random.default_rng(10)
        x, y, z = _make_confounded_null(rng, n=29)
        asymptotic = partial_spearman(x, y, z)
        perm = permutation_pvalue_partial_spearman(x, y, z, n_perm=4000, seed=10)

        assert perm["method"] == "freedman_lane"
        assert perm["observed_rho"] == pytest.approx(asymptotic["rho"])
        # Both should agree this is not significant.
        assert perm["p_value"] > 0.05
        assert asymptotic["p_value"] > 0.05

    def test_agrees_with_asymptotic_test_on_real_effect(self):
        rng = np.random.default_rng(11)
        x, y, z = _make_real_partial_effect(rng, n=29)
        asymptotic = partial_spearman(x, y, z)
        perm = permutation_pvalue_partial_spearman(x, y, z, n_perm=4000, seed=11)

        assert perm["p_value"] < 0.01
        assert asymptotic["p_value"] < 0.01

    def test_bootstrap_ci_still_meaningful_alongside_permutation(self):
        """The bootstrap CI (resampling whole (x, y, z) triples) doesn't have
        the naive permutation's flaw - it's unaffected by this change and
        should still roughly agree with the permutation test's conclusion.
        """
        rng = np.random.default_rng(12)
        x, y, z = _make_real_partial_effect(rng, n=29)
        ci = bootstrap_partial_spearman_ci(x, y, z, n_boot=4000, seed=12)
        perm = permutation_pvalue_partial_spearman(x, y, z, n_perm=4000, seed=12)

        assert perm["p_value"] < 0.05
        # A significant result should show up as a CI that excludes 0.
        assert ci["ci_low"] > 0


class TestPermutationCalibration:
    """The core validation the methodology review asked for: under a null
    where x and z are correlated but x has no partial effect on y, does each
    permutation scheme's rejection rate at alpha=0.05 match its nominal
    alpha? Freedman-Lane should; the naive (x-shuffling) scheme it replaced
    should not, since x-z correlation breaks its null distribution.

    n_trials/n_perm are kept modest (not 10,000) to keep this test's runtime
    reasonable; the tolerance bands below account for the resulting Monte
    Carlo noise.
    """

    N_TRIALS = 150
    N_PERM = 400
    ALPHA = 0.05

    def test_freedman_lane_is_calibrated_under_confounded_null(self):
        rng = np.random.default_rng(100)
        rejections = 0
        for trial in range(self.N_TRIALS):
            x, y, z = _make_confounded_null(rng, n=29)
            result = permutation_pvalue_partial_spearman(x, y, z, n_perm=self.N_PERM, seed=1000 + trial)
            if result["p_value"] is not None and result["p_value"] < self.ALPHA:
                rejections += 1

        rejection_rate = rejections / self.N_TRIALS
        # Allow generous slack around 0.05 given Monte Carlo noise at this
        # trial count - the point is "not wildly off," not exact calibration.
        assert rejection_rate < 0.15, (
            f"Freedman-Lane rejected the null confounded case {rejection_rate:.1%} of the time "
            f"(expected roughly {self.ALPHA:.0%})"
        )

    def test_naive_scheme_is_anti_conservative_under_confounded_null(self):
        """Reproduces the exact flaw the methodology review flagged: when x
        and z are correlated, permuting x directly rejects the (true) null
        far more often than its nominal alpha.
        """
        rng = np.random.default_rng(200)
        rejections = 0
        for trial in range(self.N_TRIALS):
            x, y, z = _make_confounded_null(rng, n=29, confound_strength=0.9)
            p_value = _naive_permutation_pvalue(x, y, z, n_perm=self.N_PERM, seed=2000 + trial)
            if p_value is not None and p_value < self.ALPHA:
                rejections += 1

        rejection_rate = rejections / self.N_TRIALS
        assert rejection_rate > self.ALPHA * 1.5, (
            f"Expected the naive (x-permuting) scheme to be anti-conservative here, "
            f"but its rejection rate was only {rejection_rate:.1%}"
        )

    def test_freedman_lane_has_power_to_detect_real_effect(self):
        rng = np.random.default_rng(300)
        rejections = 0
        for trial in range(self.N_TRIALS):
            x, y, z = _make_real_partial_effect(rng, n=29)
            result = permutation_pvalue_partial_spearman(x, y, z, n_perm=self.N_PERM, seed=3000 + trial)
            if result["p_value"] is not None and result["p_value"] < self.ALPHA:
                rejections += 1

        rejection_rate = rejections / self.N_TRIALS
        assert rejection_rate > 0.7, (
            f"Freedman-Lane only detected the real injected partial effect {rejection_rate:.1%} of the time"
        )
