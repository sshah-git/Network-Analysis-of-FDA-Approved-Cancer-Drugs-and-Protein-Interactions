"""Tests for cancer_network.stats, focused on validating
permutation_pvalue_partial_spearman's Freedman-Lane procedure.

Background: an earlier version of permutation_pvalue_partial_spearman
permuted the raw x values directly (keeping y and z paired) to build its
null distribution. That's only valid when x and z are independent - when
they're correlated (as RQ1's N_Compounds and N_EuropePMC_Title_Hits are,
rho~0.25), shuffling x also destroys the real x-z relationship, so the
resulting null distribution doesn't correspond to the actual null
hypothesis ("x has no partial association with y given z"), which is a
real theoretical problem documented in the partial-correlation/partial-
Mantel permutation literature (Anderson & Legendre 1999; Legendre 2000),
independent of whether it's a *large* problem in any one simulation design.
The calibration tests below reproduce that scheme (`_naive_permutation_
pvalue`, defined only here, for comparison), but at 300 trials/cell they
are only a fast regression guard - the more meaningful calibration
evidence is tests/validate_freedman_lane_calibration.py's 2000-trial-per-
cell grid, which finds Freedman-Lane's own calibration confirmed across
11 of its 12 conditions - the twelfth (n=50, x-z correlation~0.9) has a
Wilson CI that only marginally excludes the nominal alpha (6.1%, CI
[5.1%, 7.2%]), which would be unremarkable if the 12 cells were
independent 95% intervals (~0.6 false exclusions expected by chance
alone), though they're not fully independent as implemented (that script
reuses the same permutation seed sequence across cells - see its module
docstring), so treat that 0.6 figure as a rough sanity check rather than
an exact probability. Repeated large paired comparisons did *not*
reliably show the naive scheme actually performing worse in this
particular linear-Gaussian simulation (not the dramatic effect an
earlier, less careful 150-trial check suggested) - see
test_naive_scheme_comparison_is_consistent_with_theory's docstring below
for the full account of that investigation. None of this - the grid or
these fast tests - establishes Freedman-Lane's validity for data that
doesn't look like this linear-Gaussian simulation; its actual guarantee
is conditional on the reduced-model-fit and residual-exchangeability
assumptions documented in permutation_pvalue_partial_spearman's own
docstring.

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


def _wilson_ci(successes: int, n: int, confidence: float = 0.95) -> tuple[float, float]:
    """Wilson score interval for a binomial proportion - more accurate than
    the normal approximation near p=0 or at the trial counts used here.
    """
    if n == 0:
        return (float("nan"), float("nan"))
    p_hat = successes / n
    z = scipy_stats.norm.ppf(1 - (1 - confidence) / 2)
    denom = 1 + z**2 / n
    center = (p_hat + z**2 / (2 * n)) / denom
    halfwidth = (z / denom) * math.sqrt(p_hat * (1 - p_hat) / n + z**2 / (4 * n**2))
    return (center - halfwidth, center + halfwidth)


class TestPermutationCalibration:
    """The core validation the methodology review asked for: under a null
    where x and z are correlated but x has no partial effect on y, does each
    permutation scheme's rejection rate at alpha=0.05 match its nominal
    alpha? Freedman-Lane should; the naive (x-shuffling) scheme it replaced
    should not, since x-z correlation breaks its null distribution.

    Rather than checking the observed rejection rate against an arbitrary
    threshold, each test below computes a 95% Wilson score interval for the
    rejection rate and checks where the nominal alpha (0.05) sits relative to
    it - inside the interval means "statistically consistent with being
    calibrated," clearly below it means "anti-conservative." This reports
    the actual rate and its Monte Carlo uncertainty (via the assertion
    message) rather than silently passing/failing against a magic number.
    See tests/validate_freedman_lane_calibration.py for the same approach
    run across multiple sample sizes and x-z correlation strengths, which is
    too slow to run as part of the routine suite.
    """

    N_TRIALS = 300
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
        ci_low, ci_high = _wilson_ci(rejections, self.N_TRIALS)
        assert ci_low <= self.ALPHA <= ci_high, (
            f"Freedman-Lane's rejection rate under the null confounded case was "
            f"{rejection_rate:.1%} (95% CI [{ci_low:.1%}, {ci_high:.1%}], n={self.N_TRIALS}), "
            f"which does not contain the nominal alpha ({self.ALPHA:.0%}) - inconsistent with "
            f"being calibrated"
        )

    def test_naive_scheme_comparison_is_consistent_with_theory(self):
        """What this test can and can't honestly claim: the theoretical case
        against the naive (x-permuting) scheme - that it mis-calibrates the
        null distribution when x and z are correlated - is well established
        in the partial-correlation/partial-Mantel permutation literature
        (Anderson & Legendre 1999; Legendre 2000), independent of whether
        any one simulation happens to show a dramatic effect size.

        An earlier version of this test asserted the naive scheme's
        rejection rate was *statistically* above the nominal alpha here,
        based on a single 150-trial run that showed ~8.7%. Repeating that
        comparison more carefully - a 12-condition calibration grid at
        2000 trials/cell (tests/validate_freedman_lane_calibration.py), an
        independent 1000-trial rerun, and three independent paired (same
        simulated data, both methods) 1000-trial comparisons with
        McNemar's test - did not reproduce that effect as a *significant*
        one: the three paired comparisons gave 13-vs-5 (naive rejecting
        more, p~0.10), 8-vs-9 (a coin flip, p=1.0), and 17-vs-7 (naive
        rejecting more again, p=0.064) discordant pairs. Two of the three
        lean toward the naive scheme rejecting more often - the direction
        theory predicts - but none individually reaches significance at
        1000 pairs, so this remains suggestive, not confirmed, evidence of
        a practical gap. The original 8.7% figure specifically was Monte
        Carlo noise from too few trials, and asserting a hard
        "is anti-conservative" claim here would overstate evidence a more
        careful look doesn't support - the two methods may be close to
        practically indistinguishable for this specific data-generating
        process at n~29-50, even though the naive scheme's lack of a
        validity guarantee for *other* processes (e.g. non-linear x-z
        relationships, or the real RQ1 data) is still a real reason to
        prefer Freedman-Lane.

        So this test only checks the direction that *is* consistently
        supported (naive's point estimate is not reliably below Freedman-
        Lane's) rather than a specific magnitude, and exists mainly so the
        comparison keeps running and getting reported rather than bit-rotting
        silently. See tests/validate_freedman_lane_calibration.py for the
        fuller, non-asserting version of this same comparison with Wilson
        CIs reported at every grid cell.
        """
        rng = np.random.default_rng(200)
        fl_rejections = 0
        naive_rejections = 0
        for trial in range(self.N_TRIALS):
            x, y, z = _make_confounded_null(rng, n=29, confound_strength=0.9)
            fl_result = permutation_pvalue_partial_spearman(x, y, z, n_perm=self.N_PERM, seed=2000 + trial)
            if fl_result["p_value"] is not None and fl_result["p_value"] < self.ALPHA:
                fl_rejections += 1
            naive_p = _naive_permutation_pvalue(x, y, z, n_perm=self.N_PERM, seed=2000 + trial)
            if naive_p is not None and naive_p < self.ALPHA:
                naive_rejections += 1

        fl_rate = fl_rejections / self.N_TRIALS
        naive_rate = naive_rejections / self.N_TRIALS
        # A generous tolerance band, not a tight statistical claim: this
        # only guards against naive suddenly looking dramatically *better*
        # calibrated than Freedman-Lane, which no simulation run has shown
        # and would be surprising given the theory.
        assert naive_rate >= fl_rate - 0.05, (
            f"Naive scheme's rejection rate ({naive_rate:.1%}) was unexpectedly far below "
            f"Freedman-Lane's ({fl_rate:.1%}) - re-examine before trusting either number."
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
        ci_low, _ = _wilson_ci(rejections, self.N_TRIALS)
        assert ci_low > 0.7, (
            f"Freedman-Lane's power to detect the real injected partial effect was only "
            f"{rejection_rate:.1%} (95% CI lower bound {ci_low:.1%}, n={self.N_TRIALS})"
        )


def _freedman_lane_pvalue(x, y, z, n_perm: int, seed: int, rerank: bool) -> float | None:
    """Variant of permutation_pvalue_partial_spearman that can optionally
    skip re-ranking the reconstructed surrogate response y*, so the two
    choices can be compared directly. `rerank=True` reproduces the
    production implementation; `rerank=False` feeds the continuous
    fitted+residual surrogate straight into the correlation instead.
    """
    rng = np.random.default_rng(seed)
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    z = np.asarray(z, dtype=float)
    observed = partial_spearman(x, y, z)["rho"]
    if observed is None:
        return None

    rank_x = scipy_stats.rankdata(x)
    rank_y = scipy_stats.rankdata(y)
    rank_z = scipy_stats.rankdata(z)
    reduced_fit = scipy_stats.linregress(rank_z, rank_y)
    fitted_y = reduced_fit.intercept + reduced_fit.slope * rank_z
    residuals_y = rank_y - fitted_y
    r_xz = float(np.corrcoef(rank_x, rank_z)[0, 1])

    count = 0
    valid = 0
    for _ in range(n_perm):
        y_star = fitted_y + rng.permutation(residuals_y)
        y_eff = scipy_stats.rankdata(y_star) if rerank else y_star

        r_xy = np.corrcoef(rank_x, y_eff)[0, 1]
        r_yz = np.corrcoef(y_eff, rank_z)[0, 1]
        denom = math.sqrt((1 - r_xz**2) * (1 - r_yz**2))
        if denom == 0:
            continue
        r_partial = (r_xy - r_xz * r_yz) / denom
        if math.isnan(r_partial):
            continue

        valid += 1
        if abs(r_partial) >= abs(observed):
            count += 1
    return (count + 1) / (valid + 1) if valid else None


class TestSurrogateResponseReranking:
    """Validates the choice (made in permutation_pvalue_partial_spearman)
    to re-rank the reconstructed surrogate response y* before recomputing
    the partial correlation, rather than feeding the continuous
    fitted+residual surrogate straight in. Re-ranking is the theoretically
    justified choice - see the function's docstring for why - but this
    confirms it also isn't a result-changing choice in practice, at a scale
    kept modest for routine test-suite runtime. A fuller version of this
    comparison (more trials, more conditions) is in
    tests/validate_freedman_lane_calibration.py.
    """

    N_TRIALS = 60
    N_PERM = 300

    def test_rerank_and_no_rerank_agree_closely_under_null(self):
        rng = np.random.default_rng(400)
        p_rerank, p_norerank = [], []
        for trial in range(self.N_TRIALS):
            x, y, z = _make_confounded_null(rng, n=29, confound_strength=0.7)
            p_rerank.append(_freedman_lane_pvalue(x, y, z, self.N_PERM, seed=4000 + trial, rerank=True))
            p_norerank.append(_freedman_lane_pvalue(x, y, z, self.N_PERM, seed=4000 + trial, rerank=False))

        p_rerank = np.array(p_rerank)
        p_norerank = np.array(p_norerank)
        correlation = np.corrcoef(p_rerank, p_norerank)[0, 1]
        assert correlation > 0.95, f"Expected re-rank/no-re-rank p-values to track closely, got corr={correlation:.3f}"

    def test_rerank_and_no_rerank_agree_closely_under_real_effect(self):
        """Under a real effect, nearly all p-values from both variants are
        tiny, which makes a raw correlation coefficient a noisy way to
        compare them (bounded-near-zero values correlate unstably even when
        both are "equally small"). Comparing the alpha=0.05 reject/
        don't-reject decision directly is the more meaningful check here.
        """
        rng = np.random.default_rng(401)
        p_rerank, p_norerank = [], []
        for trial in range(self.N_TRIALS):
            x, y, z = _make_real_partial_effect(rng, n=29)
            p_rerank.append(_freedman_lane_pvalue(x, y, z, self.N_PERM, seed=4100 + trial, rerank=True))
            p_norerank.append(_freedman_lane_pvalue(x, y, z, self.N_PERM, seed=4100 + trial, rerank=False))

        p_rerank = np.array(p_rerank)
        p_norerank = np.array(p_norerank)
        agreement = np.mean((p_rerank < 0.05) == (p_norerank < 0.05))
        assert agreement > 0.9, f"Expected re-rank/no-re-rank reject decisions to agree closely, got {agreement:.1%}"
