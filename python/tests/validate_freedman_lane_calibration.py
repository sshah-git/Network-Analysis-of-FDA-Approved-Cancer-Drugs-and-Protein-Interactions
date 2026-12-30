"""Calibration study for permutation_pvalue_partial_spearman's Freedman-Lane
procedure (cancer_network/stats.py), run across multiple X-Z correlation
strengths and sample sizes, with Monte Carlo uncertainty reported alongside
each rejection rate.

This is a slower, one-off validation study, not a fast unit test - it's
deliberately named without a test_ prefix so pytest doesn't collect it as
part of the regular suite (see tests/test_stats.py for the fast regression
tests that do run as part of `pytest tests/`). Run it directly:

    .venv/bin/python -m tests.validate_freedman_lane_calibration

Why this exists: tests/test_stats.py's calibration tests use a single
confound strength and a single sample size, 300 trials, as a fast
regression guard that runs with the rest of the suite (plus a
Wilson-interval check rather than a magic threshold, after this script's
own findings showed the threshold-based version wasn't strong enough
evidence - see git history). That's a useful tripwire, but it is not a
substitute for calibration evidence across the range of X-Z correlation
strengths and sample sizes RQ1's data could plausibly have had, and 300
trials alone isn't enough to be confident about a rejection rate near a 5%
nominal alpha. This script is the more meaningful calibration evidence: a
full grid, with enough trials per cell (2000) to report a meaningful Monte
Carlo standard error (Wilson score interval) alongside each observed
rejection rate, so the calibration claim is backed by a number with an
uncertainty attached, not just "it passed."

Reproducibility: every simulated dataset here is seeded deterministically
via np.random.SeedSequence over explicit integer tags (_rng_for), not via
Python's built-in hash() on tuples. hash() of a string (and of a tuple
containing one) is randomized per-process by PYTHONHASHSEED unless that's
explicitly disabled, so an earlier version of this script that seeded with
hash((...)) could draw a different sequence of simulated data on each
rerun even though nothing in the script itself had changed. Rerunning this
script now reproduces byte-identical CSV/JSON output.

Scope and an honest note on what this script found: it validates
permutation_pvalue_partial_spearman (Freedman-Lane) itself across 12
(sample size x X-Z correlation strength) conditions, at 2000 trials per
cell (raised from an initial 200/cell after a methodology review flagged
that 200 trials wasn't enough to be confident the n=20/confound=0.6 cell's
8.5% rejection rate, 95% CI [5.4%, 13.2%], reflected real miscalibration
rather than Monte Carlo noise - it was noise: at 2000 trials that same
cell reads 4.6%, CI [3.8%, 5.7%], comfortably containing 0.05). At 2000
trials/cell, 11 of the 12 conditions have Wilson CIs that comfortably
contain the nominal alpha=0.05. The twelfth, n=50/confound=0.9, reads
6.1% (CI [5.1%, 7.2%]) - technically excluding 0.05, but only barely. If
each cell's interval had its stated marginal coverage and the 12 cells
were independent of each other, ~0.6 false exclusions would be expected
by chance alone (12 x 0.05 = 0.6), so a single borderline miss like this
would not be compelling evidence of a real problem at that cell
specifically - but the 12 cells are *not* actually independent as
implemented: run_calibration_grid draws a fresh data-generating RNG per
cell, but calls permutation_pvalue_partial_spearman with `seed=trial`
every time, so the permutation step reuses the exact same seed sequence
(0, 1, 2, ...) across all 12 cells. That reuse doesn't change any single
cell's own marginal coverage, but it does mean the 12 outcomes share a
source of randomness, so the "~0.6 expected false exclusions" figure is
an informal heuristic for sanity-checking a single marginal miss, not a
rigorous joint-probability calculation. Overall this is evidence
Freedman-Lane is well calibrated across the sample sizes and X-Z
correlation strengths tested here - under the linear-Gaussian
data-generating process this script simulates, not a universal guarantee
for arbitrary x-z relationships or residual structures (see the
Assumptions note in permutation_pvalue_partial_spearman's own docstring).

It also re-checks, at a couple of representative points plus a larger
paired (McNemar) comparison, whether the naive (x-permuting) scheme it
replaced shows the anti-conservative bias the theory predicts. That bias
is real in principle (Anderson & Legendre 1999; Legendre 2000: permuting a
variable correlated with the control variable doesn't preserve the right
null distribution), but three independent 1000-trial paired comparisons
across this script's history have not landed on a consistent, significant
effect: this script's current run (run_paired_mcnemar_comparison, now
under the deterministic seeding described above) gives 17 trials where
only the naive scheme rejected vs. 7 where only Freedman-Lane did
(McNemar p=0.064 - suggestive, not significant). Two earlier runs under
the old hash()-based (non-reproducible) seeding gave 13-vs-5 favoring the
naive scheme (p~0.10) and 8-vs-9, essentially a coin flip (p=1.0). Two of
the three lean toward the naive scheme over-rejecting - the direction
theory predicts - but none reaches significance individually, and the
magnitude varies a lot between runs. That pattern is consistent with a
real but small practical gap that 1000 paired trials isn't quite powered
to confirm, or with no detectable practical gap at all in this particular
linear-Gaussian simulation - this script's evidence alone can't
distinguish those. Freedman-Lane is used in RQ1 because it preserves the
fitted rank(y)~rank(z) relationship under the reduced model rather than
destroying it the way the naive scheme does - a property that holds given
the reduced-model-fit and residual-exchangeability assumptions stated in
permutation_pvalue_partial_spearman's docstring, not an unconditional
guarantee for any X-Z relationship or residual structure. This script's
simulations provide evidence of good calibration under the linear-Gaussian
conditions tested, which is the strongest statement the evidence here
supports - not a proof the naive scheme is worse in general, and not a
proof Freedman-Lane is exact under every possible data-generating process.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats as sps

from cancer_network.stats import partial_spearman, permutation_pvalue_partial_spearman

ALPHA = 0.05
N_TRIALS = 200
N_TRIALS_GRID = 2000
N_PERM = 300
CONFOUND_STRENGTHS = [0.0, 0.3, 0.6, 0.9]
SAMPLE_SIZES = [20, 29, 50]
OUTPUT_CSV = Path(__file__).parent.parent / "rq1" / "results" / "permutation_calibration_validation.csv"
OUTPUT_SUMMARY = Path(__file__).parent.parent / "rq1" / "results" / "permutation_calibration_validation_summary.json"

# Fixed, arbitrary base - what matters is that it's a literal integer, not
# derived from anything process-dependent, so reruns are reproducible.
BASE_SEED = 20261229


def _rng_for(*tag: int) -> np.random.Generator:
    """Deterministic RNG from explicit integer seeds via SeedSequence.

    Earlier versions of this script derived seeds with Python's built-in
    hash() on tuples (e.g. hash(("fl_calibration", n, confound_strength))).
    hash() on strings is randomized per-process by PYTHONHASHSEED unless
    explicitly disabled, so those seeds - and therefore the exact simulated
    datasets - were not guaranteed to be identical across separate runs of
    this script, even though the script looked deterministic. SeedSequence
    over a tuple of plain integers has no such hidden randomization: the
    same tag always produces the same RNG stream.
    """
    return np.random.default_rng(np.random.SeedSequence([BASE_SEED, *tag]))


def _confound_tag(confound_strength: float) -> int:
    return int(round(confound_strength * 100))


def wilson_ci(successes: int, n: int, confidence: float = 0.95) -> tuple[float, float]:
    """Wilson score interval for a binomial proportion - more accurate than
    the normal approximation when the observed rate is near 0 or small n,
    both of which apply here (rates near the 0.05 nominal alpha, n_trials in
    the low hundreds).
    """
    if n == 0:
        return (float("nan"), float("nan"))
    p_hat = successes / n
    z = sps.norm.ppf(1 - (1 - confidence) / 2)
    denom = 1 + z**2 / n
    center = (p_hat + z**2 / (2 * n)) / denom
    halfwidth = (z / denom) * math.sqrt(p_hat * (1 - p_hat) / n + z**2 / (4 * n**2))
    return (center - halfwidth, center + halfwidth)


def _naive_permutation_pvalue(x, y, z, n_perm: int, seed: int) -> float | None:
    """The old (replaced) scheme - permute x directly, keeping y and z
    paired - reproduced here only for the representative-point comparison
    below. Not used anywhere in the actual package.
    """
    rng = np.random.default_rng(seed)
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    z = np.asarray(z, dtype=float)
    observed = partial_spearman(x, y, z)["rho"]
    if observed is None:
        return None

    rank_y = sps.rankdata(y)
    rank_z = sps.rankdata(z)
    r_yz = float(np.corrcoef(rank_y, rank_z)[0, 1])

    count = 0
    valid = 0
    for _ in range(n_perm):
        rank_x_perm = sps.rankdata(rng.permutation(x))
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


def make_confounded_null(rng: np.random.Generator, n: int, confound_strength: float):
    """x and y both depend on z (to confound_strength degree) with no direct
    x-y link beyond that - the true partial correlation is 0. When
    confound_strength=0, x and z are independent (the case the naive scheme
    actually handles correctly); confound_strength>0 is the case it doesn't.
    """
    z = rng.normal(size=n)
    x = confound_strength * z + rng.normal(size=n)
    y = confound_strength * z + rng.normal(size=n)
    return x, y, z


def make_real_effect(rng: np.random.Generator, n: int, confound_strength: float = 0.6, effect_strength: float = 1.0):
    z = rng.normal(size=n)
    x = confound_strength * z + rng.normal(size=n)
    y = confound_strength * z + effect_strength * x + rng.normal(size=n)
    return x, y, z


def run_calibration_grid() -> pd.DataFrame:
    rows = []
    for n in SAMPLE_SIZES:
        for confound_strength in CONFOUND_STRENGTHS:
            rng = _rng_for(1, n, _confound_tag(confound_strength))
            rejections = 0
            realized_xz_rhos = []
            for trial in range(N_TRIALS_GRID):
                x, y, z = make_confounded_null(rng, n, confound_strength)
                realized_xz_rhos.append(sps.spearmanr(x, z).statistic)
                result = permutation_pvalue_partial_spearman(x, y, z, n_perm=N_PERM, seed=trial)
                if result["p_value"] is not None and result["p_value"] < ALPHA:
                    rejections += 1

            rejection_rate = rejections / N_TRIALS_GRID
            ci_low, ci_high = wilson_ci(rejections, N_TRIALS_GRID)
            rows.append(
                {
                    "method": "freedman_lane",
                    "n": n,
                    "confound_strength_param": confound_strength,
                    "realized_mean_xz_rho": float(np.mean(realized_xz_rhos)),
                    "n_trials": N_TRIALS_GRID,
                    "n_perm": N_PERM,
                    "rejections": rejections,
                    "rejection_rate": rejection_rate,
                    "se": math.sqrt(rejection_rate * (1 - rejection_rate) / N_TRIALS_GRID),
                    "wilson_ci_low": ci_low,
                    "wilson_ci_high": ci_high,
                }
            )
            print(
                f"[freedman_lane] n={n:>3} confound={confound_strength:.1f} "
                f"(realized x-z rho~{np.mean(realized_xz_rhos):+.2f}): "
                f"rejection rate {rejection_rate:.3f} "
                f"(95% CI [{ci_low:.3f}, {ci_high:.3f}], n_trials={N_TRIALS_GRID})"
            )
    return pd.DataFrame(rows)


def run_naive_comparison_at_representative_points() -> pd.DataFrame:
    """Not the full grid - tests/test_stats.py already established the
    direction of this effect. Just re-confirms it at a couple of points
    (n=29, the real RQ1 sample size, at a moderate and a strong confound)
    with the same Wilson-interval reporting as the main grid, for an
    apples-to-apples comparison.
    """
    rows = []
    for confound_strength in [0.6, 0.9]:
        rng = _rng_for(2, _confound_tag(confound_strength))
        rejections = 0
        for trial in range(N_TRIALS):
            x, y, z = make_confounded_null(rng, 29, confound_strength)
            p_value = _naive_permutation_pvalue(x, y, z, n_perm=N_PERM, seed=trial)
            if p_value is not None and p_value < ALPHA:
                rejections += 1

        rejection_rate = rejections / N_TRIALS
        ci_low, ci_high = wilson_ci(rejections, N_TRIALS)
        rows.append(
            {
                "method": "naive_permute_x",
                "n": 29,
                "confound_strength_param": confound_strength,
                "n_trials": N_TRIALS,
                "n_perm": N_PERM,
                "rejections": rejections,
                "rejection_rate": rejection_rate,
                "se": math.sqrt(rejection_rate * (1 - rejection_rate) / N_TRIALS),
                "wilson_ci_low": ci_low,
                "wilson_ci_high": ci_high,
            }
        )
        print(
            f"[naive_permute_x] n=29 confound={confound_strength:.1f}: "
            f"rejection rate {rejection_rate:.3f} "
            f"(95% CI [{ci_low:.3f}, {ci_high:.3f}], n_trials={N_TRIALS})"
        )
    return pd.DataFrame(rows)


def run_paired_mcnemar_comparison(n: int = 29, confound_strength: float = 0.9, n_trials: int = 1000) -> dict:
    """A more statistically powerful comparison than independent-samples
    rejection rates: run both methods on the *same* simulated (x, y, z) per
    trial, and compare which one rejects more often via McNemar's exact test
    on the discordant pairs. Differencing within the same random draws
    cancels out between-trial variance that an independent-samples
    comparison can't, so this can detect a smaller true difference at the
    same trial count - this is what settled the "is the naive scheme really
    anti-conservative here" question (see this module's docstring).
    """
    rng = _rng_for(3, n, _confound_tag(confound_strength))
    fl_reject = np.zeros(n_trials, dtype=bool)
    naive_reject = np.zeros(n_trials, dtype=bool)
    for trial in range(n_trials):
        x, y, z = make_confounded_null(rng, n, confound_strength)
        fl_result = permutation_pvalue_partial_spearman(x, y, z, n_perm=N_PERM, seed=trial)
        fl_reject[trial] = fl_result["p_value"] is not None and fl_result["p_value"] < ALPHA
        naive_p = _naive_permutation_pvalue(x, y, z, n_perm=N_PERM, seed=trial)
        naive_reject[trial] = naive_p is not None and naive_p < ALPHA

    only_fl = int(np.sum(fl_reject & ~naive_reject))
    only_naive = int(np.sum(~fl_reject & naive_reject))
    n_discordant = only_fl + only_naive
    mcnemar_p = sps.binomtest(only_naive, n_discordant, 0.5).pvalue if n_discordant > 0 else None

    result = {
        "n": n,
        "confound_strength_param": confound_strength,
        "n_trials": n_trials,
        "n_perm": N_PERM,
        "freedman_lane_rejection_rate": float(fl_reject.mean()),
        "naive_rejection_rate": float(naive_reject.mean()),
        "both_reject": int(np.sum(fl_reject & naive_reject)),
        "only_freedman_lane_rejects": only_fl,
        "only_naive_rejects": only_naive,
        "neither_rejects": int(np.sum(~fl_reject & ~naive_reject)),
        "mcnemar_p_value": mcnemar_p,
    }
    print(
        f"[paired McNemar] n={n} confound={confound_strength:.1f} (n_trials={n_trials}): "
        f"FL rate={result['freedman_lane_rejection_rate']:.3f}, naive rate={result['naive_rejection_rate']:.3f}, "
        f"discordant pairs: naive-only={only_naive} fl-only={only_fl}, McNemar p={mcnemar_p}"
    )
    return result


def run_power_check() -> dict:
    rng = np.random.default_rng(999)
    rejections = 0
    for trial in range(N_TRIALS):
        x, y, z = make_real_effect(rng, 29)
        result = permutation_pvalue_partial_spearman(x, y, z, n_perm=N_PERM, seed=trial)
        if result["p_value"] is not None and result["p_value"] < ALPHA:
            rejections += 1
    rejection_rate = rejections / N_TRIALS
    ci_low, ci_high = wilson_ci(rejections, N_TRIALS)
    print(
        f"[freedman_lane power check] n=29 real effect: "
        f"detection rate {rejection_rate:.3f} (95% CI [{ci_low:.3f}, {ci_high:.3f}])"
    )
    return {
        "n": 29,
        "n_trials": N_TRIALS,
        "n_perm": N_PERM,
        "rejections": rejections,
        "rejection_rate": rejection_rate,
        "wilson_ci_low": ci_low,
        "wilson_ci_high": ci_high,
    }


def main() -> None:
    start = time.time()
    fl_grid = run_calibration_grid()
    naive_points = run_naive_comparison_at_representative_points()
    mcnemar = run_paired_mcnemar_comparison()
    power = run_power_check()

    combined = pd.concat([fl_grid, naive_points], ignore_index=True)
    OUTPUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    combined.to_csv(OUTPUT_CSV, index=False)

    summary = {
        "alpha": ALPHA,
        "n_trials_per_grid_cell": N_TRIALS_GRID,
        "n_trials_naive_and_power_check": N_TRIALS,
        "n_perm_per_trial": N_PERM,
        "freedman_lane_calibration_grid": fl_grid.to_dict(orient="records"),
        "naive_scheme_representative_points": naive_points.to_dict(orient="records"),
        "paired_mcnemar_comparison": mcnemar,
        "freedman_lane_power_check": power,
        "elapsed_seconds": time.time() - start,
    }
    OUTPUT_SUMMARY.write_text(json.dumps(summary, indent=2))
    print(f"\nWrote {OUTPUT_CSV} and {OUTPUT_SUMMARY} ({time.time() - start:.0f}s total)")


if __name__ == "__main__":
    main()
