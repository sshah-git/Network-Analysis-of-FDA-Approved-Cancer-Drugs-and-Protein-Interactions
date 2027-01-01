"""RQ2 Stage 3: network-proximity metrics + degree-preserving null models
("Approach B" in the approved RQ2 plan).

Scope: this is where the two questions Stage 2 explicitly left open get
addressed (see rq2/README.md's "Known limitations (Stage 2)" and
stage2_shared_target.py's module docstring):

1. **Is Stage 2's modularity (0.53-0.84 depending on variant) more structure
   than a random graph with the same drug-degree sequence would show?**
   Each variant's drug-drug projection graph (the exact same graph Stage 2
   built, via rq2.stage2_shared_target.build_variants) is rewired many times
   with a degree-preserving double-edge-swap (every drug keeps its real
   number of shared-target partners; WHICH partners is randomized), and
   Leiden/Louvain modularity is recomputed on each rewired draw. The real
   modularity is reported against this null distribution as a z-score and a
   normal-approximation p-value. This number is averaged across many edges
   per draw, so a normal approximation is far more defensible here than for
   (2) below - it is NOT the part this revision's statistical fix targets.

2. **Do target-disjoint drug pairs (no literal shared target - invisible to
   Stage 2's projection entirely) sit closer together in the real human PPI
   network than chance would predict?** This is "Approach B": instead of
   asking whether two drugs hit the EXACT SAME protein, it asks whether their
   DIFFERENT targets sit near each other in the interactome. Uses the
   "closest distance" metric d_c(A,B) from Guney, Menche, Vidal & Barabasi
   (2016, Nat Commun 7:10331): the mean, over every target protein in each
   drug's set, of its shortest-path distance to the nearest target protein
   in the other drug's set.

Statistical revision (this module version) - why the original normal
approximation for (2) was wrong, and what replaces it:

For a drug pair whose target sets are small (the dominant case in this
dataset: most oncology drugs here have one or two literature-curated
targets), d_c(A,B) is built from a handful of single shortest-path-distance
terms, which only take a small number of INTEGER values under
degree-preserving rewiring. A direct investigation (see rq2/README.md's
Stage 3 section) rewired the real PPI graph 300 times and tabulated the
exact null distribution of distance for several top-reported pairs: it is a
near-degenerate 2-4 point discrete distribution (e.g. P(dist=2)=0.03-0.05,
P(dist=3)=0.93-0.96, P(dist=4)<0.02), not anything resembling a normal
curve. Fitting a mean/SD to 50 such draws and reading off a z-score tail
probability from a normal CDF is therefore not just imprecise, it is wrong
by roughly 10 orders of magnitude in the specific cases checked (a
previously-reported p-value of 2.1e-12 for a pair whose true one-sided
empirical probability is closer to 0.03-0.05).

The fix is NOT "run more draws of the full pipeline" - with ~30k-718k
target-disjoint pairs tested per variant, reaching the per-pair resolution
BH-FDR correction would require (roughly 1e-6 to 1e-8 for the single most
significant pair in the larger variants) by brute-force empirical
permutation would need tens of millions of full network rewirings, which is
not computationally tractable here. Instead:

- A SHARED, MODERATE number of real degree-preserving PPI rewiring draws
  (N_PPI_NULL_DRAWS, chosen and justified below) is used once per draw to
  build ONE gene-by-gene null distance matrix over the union of every
  variant's target genes (965 genes total across all 5 variants - see
  _build_shared_gene_universe). Every individual gene-PAIR distance
  observed in that matrix (not just the handful of genes behind any one
  "top hit") is pooled into a degree-bin-stratified empirical reference
  table (_DEGREE_BIN_EDGES; a gene's bin is floor(log2(max(real_degree,1)))
  computed from the REAL graph, since degree-preserving rewiring leaves
  every gene's degree unchanged by construction). This turns a few hundred
  real network rewirings into millions of pooled gene-pair-distance
  observations per degree-bin combination (empirically confirmed in the
  investigation above: two drug pairs resolving to genes in the same degree
  bins showed statistically indistinguishable null distributions,
  independent of which specific genes were involved - degree, not gene
  identity, drives this null).
- That pooled, degree-stratified empirical distribution is then resampled
  (with replacement) to build a much larger (N_BOOTSTRAP_SAMPLES per
  distinct bin-pair / per irregular multi-gene pair) synthetic null sample
  for each tested drug pair's d_c, recomputed through the EXACT same Guney
  mean-of-minimums formula used for the real statistic - not a shortcut
  that only works for 1-gene-vs-1-gene pairs. This is cheap (pure numpy,
  no further graph rewiring) and gives a resolution floor far below what 50,
  or even thousands of, real network rewirings could ever reach directly -
  but that resolution is about how finely the bootstrap can read off a tail
  probability FROM the pooled reference table, not about how many
  independent network simulations were run. 200,000 bootstrap samples is
  NOT equivalent to 200,000 independent rewired networks: it is 200,000
  cheap resamples of a reference built from N_PPI_NULL_DRAWS=300 actual
  rewired networks. Three distinct sources of uncertainty are in play here,
  and should not be conflated:
    (a) Bootstrap Monte Carlo resolution - how precisely the resampling
        step can estimate a tail probability GIVEN a fixed pooled reference
        table; this is what N_BOOTSTRAP_SAMPLES / N_BOOTSTRAP_SAMPLES_MULTI_GENE
        controls, and what the 1/(n_bootstrap+1) resolution floor reports.
    (b) Finite-real-draw uncertainty - whether a DIFFERENT batch of
        N_PPI_NULL_DRAWS=300 real rewiring seeds would have pooled a
        meaningfully different reference table and produced meaningfully
        different p-values. Checked directly, not assumed: see
        rq2/README.md's "Is 300 real draws enough?" section for a
        batch-split sensitivity comparison.
    (c) Within-draw dependence - two gene pairs sharing a gene are
        correlated within any ONE real rewired network, but the bootstrap
        resamples each needed gene-pair term independently (the
        approximation documented immediately below). This is a
        documented, deliberate simplification, not something (a) or (b)
        above can fix.
  at the cost of one explicit, documented approximation covering (c): within a single
  bootstrap replicate, each needed gene-pair distance is resampled
  independently from its own bin's pooled distribution, which drops the
  correlation between different gene pairs that would exist WITHIN one real
  rewired network. This is reported as a limitation, not hidden. (A later
  review found the multi-gene recombination's first implementation did not
  actually satisfy this "independently resampled" design - it cached and
  reused the same drawn sample array across distinct gene-pair terms,
  re-introducing exactly the dependence this paragraph says was being
  dropped deliberately. Fixed in `_bootstrap_pvalues_for_variant` /
  `_draw_fresh_sample`: every distinct (ga, gb) term now gets its own
  fresh, independent draw; only the static per-bin distribution, never a
  drawn sample, is cached.)
- The rank-based empirical p-value (p = (1 + #{bootstrap d_c <= real d_c})
  / (n_bootstrap + 1)) from this bootstrap is what Benjamini-Hochberg FDR is
  now applied to, per variant, replacing the old normal-approximation
  p-value for the headline significance call. The achievable resolution
  floor (1/(n_bootstrap+1)) is reported explicitly per variant, and any pair
  whose bootstrap p-value hits that floor is flagged as "below resolution
  floor" rather than over-claimed as more extreme than the method can show.
- The ORIGINAL 50-draw normal-approximation z-score/p-value is still
  computed and reported (now with its disconnected-pair handling fixed, see
  below), explicitly labeled "exploratory_normal_approx" - retained per the
  project's standing instruction not to discard this analysis, but no
  longer used for any FDR-significance claim.

Two other concrete bugs fixed by this revision (both reported by direct
code inspection, not conjecture):

- **Unseeded rewiring.** `igraph.Graph.rewire()`'s C implementation silently
  bypasses any Python-level `random.seed()` (even with
  `ig.set_random_number_generator(random)` configured, see
  cancer_network.communities) for degree-HETEROGENEOUS graphs - confirmed
  by instrumenting `random.random()` call counts: zero calls for both this
  project's real PPI graph and a synthetic Barabasi scale-free graph of
  similar size, versus full consumption for a uniform-degree Erdos-Renyi
  graph of the same size. The previous `rng_state = np.random.default_rng
  (seed)` line in this module was dead code - declared, never read. Every
  `rewire()` call site is replaced here with `_seeded_double_edge_swap`, a
  pure numpy/Python degree-preserving double-edge-swap seeded via
  `numpy.random.default_rng`, confirmed (see tests) to preserve the exact
  degree sequence, remain a simple graph, and be reproducible under a fixed
  seed and different under different seeds.
- **Disconnected null pairs silently zeroed.** The previous code ran
  `np.nan_to_num(dc_null, posinf=0.0)` before accumulating sum/sumsq -
  treating "this gene pair became unreachable in this rewired draw" the
  same as "distance 0 (identical)", which is backwards (closer, not
  farther). This revision tracks, per pair, how many of the n_draws
  produced a finite dc_null and excludes (not zero-fills) the others from
  the exploratory mean/SD, while reporting the frequency of this event
  explicitly (see "n_draws_disconnected_total" per variant). The bootstrap
  reference table keeps an explicit "disconnected" bucket per degree bin
  (not discarded, not zeroed) so a resampled "disconnected" outcome
  correctly pushes a drug pair's bootstrap d_c up via the real min-of-
  distances formula (a disconnected partner is never picked as the nearest
  one if ANY other, finite, partner exists), rather than down.

Null-model choice, and why it's NOT gene-identity resampling: Guney et al.
(2016) build their null by replacing each protein in a set with a random
OTHER protein from the same degree bin, keeping the network itself fixed.
Rewiring the NETWORK topology instead (keeping every real drug's real
target genes fixed, randomizing which protein pairs are adjacent in the PPI
graph) preserves every gene's degree EXACTLY and lets one batch of rewired-
network draws answer the null question for every pair in every variant at
once - this is what makes both the original z-score approach and this
revision's degree-bin pooling tractable at this scale. It answers "is this
closer than expected given a random network with the same degree
sequence", not "...given random gene sets with the same degree profile" -
documented here so the distinction isn't lost. (Guney-style gene resampling
is exactly what the degree-bin pooling below approximates downstream of the
network rewiring, using the pooled distances actually observed in each
rewired network as the resampling pool.)

Approach A (Stage 2) and Approach B (this module) are complementary, not
competing: a drug pair can be in different Stage-2 communities while still
testing significantly close here (their literal targets don't overlap, but
sit near each other in the interactome) - that is itself an interesting,
reportable finding, not a contradiction.

Run: `.venv/bin/python -m rq2.stage3_network_proximity`
Writes rq2/results/stage3_audit.json (aggregate stats per variant) and
rq2/results/stage3_proximity_top_pairs_<variant>.csv (top
TOP_PAIRS_PER_VARIANT=25 most significant pairs per variant by bootstrap
q-value).
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import random
from collections import Counter, defaultdict
from pathlib import Path
from typing import Callable

import igraph as ig
import numpy as np
from scipy.stats import false_discovery_control, norm

from cancer_network.communities import detect_leiden, detect_louvain, project_drug_drug_graph
from cancer_network.ppi import build_full_ppi_graph, load_human_ppi
from rq2.stage2_shared_target import RESULTS_DIR, SEEDS, build_variants

N_MODULARITY_NULL_DRAWS = 1000

# Shared PPI-rewiring draws used for BOTH the exploratory normal-approx
# stats and the degree-bin pooled empirical reference table. One draw costs
# ~7-13s (rewire + a single gene-gene BFS over the ~965-gene union target
# universe across all 5 variants, computed ONCE per draw and sliced per
# variant - see _build_shared_gene_universe) regardless of how many
# variants use it, so this is not 5x the old 50-draw cost; it's closer to
# 6x ONE variant's old cost, shared across all 5. 300 draws was chosen
# because the investigation behind this revision (rq2/README.md) already
# showed it pools genes into degree bins with thousands to tens of
# thousands of observations each for the smallest (141-gene) variant,
# enough that resampling from them (not running more real rewirings) is
# what buys further p-value resolution - see N_BOOTSTRAP_SAMPLES.
N_PPI_NULL_DRAWS = 300
# Full edge-set-overlap mixing diagnostics (mixing_diagnostics) rebuild two
# ~1.1M-edge sets per call - not free like the swap-acceptance-rate fields,
# which come from graph attributes already set by _seeded_double_edge_swap.
# Sampled on only the first few draws per run so every production run keeps
# carrying this evidence forward without paying the cost N_PPI_NULL_DRAWS times.
MIXING_DIAGNOSTIC_SAMPLE_DRAWS = 5
# Singleton-vs-singleton pairs (the dominant case, see module docstring)
# share one bootstrap sample per degree-bin combination, so 200k samples
# costs the same whether 1 or 700k pairs use it - the resolution floor
# (1/200001 = 5e-6) was chosen to sit close to the smallest per-pair
# Benjamini-Hochberg threshold any variant here actually needs (q=0.05
# applied to the single most significant pair among ~30k-700k tests).
N_BOOTSTRAP_SAMPLES = 200_000
# Multi-gene-target pairs need their own per-pair min-of-distances
# recombination (not shareable across pairs the way the sample itself is -
# see _bootstrap_pvalues_for_variant), so this is deliberately smaller: a
# documented, cost-justified resolution trade (floor 1/20001 = 5e-5, still
# ~1000x finer than the old 50-draw brute-force floor of ~0.02), not an
# oversight.
N_BOOTSTRAP_SAMPLES_MULTI_GENE = 20_000
NULL_SEED = 0
TOP_PAIRS_PER_VARIANT = 25

# A gene's degree bin is floor(log2(max(degree, 1))), computed once from
# the REAL (unrewired) PPI graph - degree-preserving rewiring leaves every
# gene's degree unchanged by construction, so this never needs recomputing
# per draw. Capped so a small number of extreme hub genes don't each get
# their own near-empty bin.
_MAX_DEGREE_BIN = 14


def _stable_seed(*parts) -> int:
    """A deterministic integer seed from arbitrary parts, independent of
    Python's per-process string-hash randomization (plain hash() on a tuple
    containing a string is NOT reproducible across runs unless
    PYTHONHASHSEED is fixed - this avoids relying on that)."""
    digest = hashlib.sha256("|".join(str(p) for p in parts).encode()).digest()
    return int.from_bytes(digest[:4], "big")


def _degree_bin(degree: int) -> int:
    if degree <= 0:
        return 0
    return min(int(math.floor(math.log2(degree))), _MAX_DEGREE_BIN)


def _seeded_double_edge_swap(graph: ig.Graph, n_trials: int, rng: np.random.Generator) -> ig.Graph:
    """Degree-preserving double-edge-swap rewiring with GENUINE seed
    control, replacing igraph.Graph.rewire() - see the module docstring's
    "Unseeded rewiring" note for why rewire() does not actually respond to
    any Python-level seed for this project's graphs.

    Swaps (a,b),(c,d) -> (a,d),(c,b), rejecting (keeping the original pair)
    on a self-loop, a duplicate edge, or non-distinct endpoints. Preserves
    the exact degree sequence and keeps the graph simple by construction.
    All randomness is drawn from `rng` up front, in bulk, so the output is
    reproducible for a fixed seed and independent of any global `random`/
    numpy state.

    n_trials is the number of ATTEMPTED swaps, not successful ones - a
    meaningful fraction of attempts are rejected (self-loop, duplicate
    edge, or non-distinct endpoints), so the actual number of edges changed
    is smaller than n_trials. The returned graph carries two diagnostic
    graph-level attributes for exactly this reason: g2["n_swap_attempts"]
    (== n_trials) and g2["n_swap_successes"] (how many were actually
    committed) - see mixing_diagnostics() for turning these, plus edge-set
    overlap, into a judgment about whether n_trials was actually enough to
    randomize the graph (not just preserve its degree sequence and be
    reproducible, which this function already guaranteed before that
    question was even asked - see rq2/README.md's rewiring-mixing section).
    """
    names = graph.vs["name"] if "name" in graph.vs.attributes() else None
    edge_set = {(min(u, v), max(u, v)) for u, v in graph.get_edgelist()}
    edges = list(edge_set)
    m = len(edges)
    if m < 2:
        g2 = graph.copy()
        g2["n_swap_attempts"] = n_trials
        g2["n_swap_successes"] = 0
        return g2
    idx_pairs = rng.integers(0, m, size=(n_trials, 2))
    flips = rng.integers(0, 2, size=(n_trials, 2)).astype(bool)
    n_successes = 0
    for trial in range(n_trials):
        i, j = int(idx_pairs[trial, 0]), int(idx_pairs[trial, 1])
        if i == j:
            continue
        a, b = edges[i]
        c, d = edges[j]
        if flips[trial, 0]:
            a, b = b, a
        if flips[trial, 1]:
            c, d = d, c
        if a == d or c == b or a == c or b == d:
            continue
        new1 = (a, d) if a < d else (d, a)
        new2 = (c, b) if c < b else (b, c)
        if new1 in edge_set or new2 in edge_set or new1 == new2:
            continue
        edge_set.discard(edges[i])
        edge_set.discard(edges[j])
        edge_set.add(new1)
        edge_set.add(new2)
        edges[i] = new1
        edges[j] = new2
        n_successes += 1
    g2 = ig.Graph()
    g2.add_vertices(graph.vcount())
    g2.add_edges(edges)
    if names is not None:
        g2.vs["name"] = names
    g2["n_swap_attempts"] = n_trials
    g2["n_swap_successes"] = n_successes
    return g2


def mixing_diagnostics(original: ig.Graph, rewired: ig.Graph) -> dict:
    """How well-mixed one rewired draw actually is, beyond "degree sequence
    preserved and reproducible under a seed" (which _seeded_double_edge_swap
    already guarantees structurally, and which does NOT by itself establish
    adequate randomization - see rq2/README.md's rewiring-mixing section,
    written specifically because that distinction was being assumed rather
    than checked).

    Reports: attempted vs. successful swaps (and their ratio - the
    acceptance rate), the fraction of the ORIGINAL edge set no longer
    present in the rewired graph (0 = unchanged, 1 = completely replaced),
    and the edge-set Jaccard overlap between original and rewired (the
    complement of the replaced fraction, reported separately since
    "fraction replaced" and "1 - Jaccard" are subtly different measures
    when edge counts can differ - they can't here by construction, but the
    distinction is kept explicit rather than assumed identical).
    """
    orig_edges = {(min(u, v), max(u, v)) for u, v in original.get_edgelist()}
    rewired_edges = {(min(u, v), max(u, v)) for u, v in rewired.get_edgelist()}
    intersection = orig_edges & rewired_edges
    union = orig_edges | rewired_edges
    n_attempts = rewired["n_swap_attempts"] if "n_swap_attempts" in rewired.attributes() else None
    n_successes = rewired["n_swap_successes"] if "n_swap_successes" in rewired.attributes() else None
    return {
        "n_swap_attempts": n_attempts,
        "n_swap_successes": n_successes,
        "swap_acceptance_rate": (n_successes / n_attempts) if n_attempts else None,
        "n_original_edges": len(orig_edges),
        "n_edges_retained": len(intersection),
        "fraction_of_original_edges_replaced": 1 - len(intersection) / len(orig_edges) if orig_edges else None,
        "edge_set_jaccard_overlap": len(intersection) / len(union) if union else None,
    }


def rewiring_similarity(graph_a: ig.Graph, graph_b: ig.Graph) -> float:
    """Edge-set Jaccard overlap between two independently rewired draws of
    the same original graph - a LOW value is the actual evidence that two
    different seeds explore different parts of the space of degree-
    preserving rewirings (not just "different by construction because the
    seeds differ"); a value close to 1 would mean both draws are nearly
    the same rewiring despite different seeds, i.e. under-mixed."""
    edges_a = {(min(u, v), max(u, v)) for u, v in graph_a.get_edgelist()}
    edges_b = {(min(u, v), max(u, v)) for u, v in graph_b.get_edgelist()}
    union = edges_a | edges_b
    if not union:
        return 1.0
    return len(edges_a & edges_b) / len(union)


def _target_sets(drug_gene_pairs: list[tuple[str, str]]) -> dict[str, set[str]]:
    sets: dict[str, set[str]] = defaultdict(set)
    for drug, gene in drug_gene_pairs:
        sets[drug].add(gene)
    return dict(sets)


def _modularity_null(g: ig.Graph, n_draws: int, seed: int) -> dict:
    """Degree-preserving null distribution for this exact drug-drug
    projection graph's modularity, via the seeded double-edge-swap above
    (replacing igraph's silently-unseedable rewire()). Rewiring clears edge
    attributes - that is why the weight multiset is explicitly reassigned
    (shuffled, not regenerated) onto the rewired edge set afterwards,
    preserving the real shared-target-count distribution without
    pretending any specific rewired edge's weight is meaningful.

    Modularity is a sum over many edges per draw, so (unlike the per-pair
    proximity statistic below) a normal approximation here is not the part
    this revision's statistical fix targets - retained unchanged.
    """
    rng = np.random.default_rng(seed)
    if g.ecount() == 0:
        return {
            "observed_leiden_modularity": 0.0, "observed_louvain_modularity": 0.0,
            "null_leiden": {"mean": 0.0, "sd": 0.0, "z": None, "p_value_normal_approx": None},
            "null_louvain": {"mean": 0.0, "sd": 0.0, "z": None, "p_value_normal_approx": None},
            "n_draws": n_draws,
        }

    real_weights = list(g.es["weight"])
    random.seed(seed)
    leiden_obs = g.community_leiden(objective_function="modularity", weights="weight", n_iterations=2)
    random.seed(seed)
    louvain_obs = g.community_multilevel(weights="weight")
    obs_leiden_mod = g.modularity(leiden_obs.membership, weights="weight")
    obs_louvain_mod = g.modularity(louvain_obs.membership, weights="weight")

    leiden_null = np.empty(n_draws)
    louvain_null = np.empty(n_draws)
    for i in range(n_draws):
        draw_rng = np.random.default_rng((seed, i))
        g2 = _seeded_double_edge_swap(g, g.ecount(), draw_rng)
        g2.es["weight"] = rng.permutation(real_weights).tolist()
        random.seed(_stable_seed(seed, i, "leiden"))
        leiden_null[i] = g2.modularity(
            g2.community_leiden(objective_function="modularity", weights="weight", n_iterations=2).membership,
            weights="weight",
        )
        random.seed(_stable_seed(seed, i, "louvain"))
        louvain_null[i] = g2.modularity(g2.community_multilevel(weights="weight").membership, weights="weight")

    def _summary(observed: float, null_values: np.ndarray) -> dict:
        mean = float(null_values.mean())
        sd = float(null_values.std(ddof=1))
        if sd == 0:
            return {"mean": mean, "sd": sd, "z": None, "p_value_normal_approx": None}
        z = (observed - mean) / sd
        return {"mean": mean, "sd": sd, "z": float(z), "p_value_normal_approx": float(norm.sf(z))}

    return {
        "observed_leiden_modularity": float(obs_leiden_mod),
        "observed_louvain_modularity": float(obs_louvain_mod),
        "null_leiden": _summary(obs_leiden_mod, leiden_null),
        "null_louvain": _summary(obs_louvain_mod, louvain_null),
        "n_draws": n_draws,
    }


def _closest_distance_all_pairs(
    D: np.ndarray, gene_index: dict[str, int], drug_genes: dict[str, set[str]], drug_order: list[str]
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Guney et al. (2016) 'closest distance' d_c(A,B) for EVERY pair of
    drugs in drug_order at once, via two matrix multiplications instead of a
    per-pair Python loop (the only reason this is tractable for ~500k pairs):

    minvec[A, g] = min distance from drug A's target set to gene g.
    d_c(A,B) = (sum_{b in B} minvec[A,b] + sum_{a in A} minvec[B,a]) / (|A|+|B|)
             = ((minvec @ M.T) + (M @ minvec.T)) / (sizes[:,None] + sizes[None,:])
    where M is the (n_drugs x n_genes) 0/1 drug-target membership matrix.

    Returns (dc_matrix, shared_gene_count_matrix, sizes). A drug with zero
    target genes mapped into the PPI graph gets size 0 and an all-NaN dc
    row/column (excluded by the caller, not silently treated as distance 0).
    """
    n_drugs = len(drug_order)
    n_genes = D.shape[0]
    M = np.zeros((n_drugs, n_genes), dtype=float)
    sizes = np.zeros(n_drugs, dtype=float)
    for i, drug in enumerate(drug_order):
        idxs = [gene_index[gn] for gn in drug_genes[drug] if gn in gene_index]
        sizes[i] = len(idxs)
        if idxs:
            M[i, idxs] = 1.0

    minvec = np.full((n_drugs, n_genes), np.inf)
    for i in range(n_drugs):
        idxs = np.nonzero(M[i])[0]
        if idxs.size:
            minvec[i] = D[idxs, :].min(axis=0)

    with np.errstate(invalid="ignore"):
        # inf * 0 (a drug with zero PPI-mapped genes contributes an all-inf
        # minvec row but an all-zero M row) produces a harmless nan here -
        # overwritten explicitly below, not silently relied upon.
        term1 = minvec @ M.T
        term2 = M @ minvec.T
    denom = sizes[:, None] + sizes[None, :]
    with np.errstate(divide="ignore", invalid="ignore"):
        dc = (term1 + term2) / denom
    dc[(sizes == 0), :] = np.nan
    dc[:, (sizes == 0)] = np.nan
    shared = M @ M.T
    return dc, shared, sizes


def _build_shared_gene_universe(variants: dict, ppi_graph: ig.Graph) -> tuple[list[str], dict[str, int]]:
    """Every target gene across every variant that is actually present in
    the PPI graph, in one sorted list - computed once so the (expensive)
    rewire + full gene-gene BFS pair can be shared across all 5 variants
    per null draw instead of repeated per variant (see N_PPI_NULL_DRAWS)."""
    ppi_nodes = set(ppi_graph.vs["name"])
    union: set[str] = set()
    for pairs in variants.values():
        union.update(gn for _, gn in pairs if gn in ppi_nodes)
    genes = sorted(union)
    return genes, {gn: i for i, gn in enumerate(genes)}


def _build_null_reference(
    ppi_graph: ig.Graph,
    union_genes: list[str],
    union_gene_index: dict[str, int],
    variant_specs: dict[str, dict],
    n_draws: int,
    seed: int,
) -> tuple[dict, dict]:
    """The single shared loop of n_draws PPI rewirings. For each draw:
    (a) slices the one gene-gene distance matrix per variant and
    accumulates that variant's exploratory sum/sumsq/valid-draw-count per
    drug pair (the fixed, non-zero-filling version of the old
    normal-approximation inputs), and (b) pools every gene-PAIR distance in
    the union universe into a degree-bin-stratified frequency table shared
    across all variants (this is what the bootstrap step resamples from).

    Returns (pooled_bin_freq, per_variant_null_accumulators) where
    pooled_bin_freq maps (bin_lo, bin_hi) -> Counter({distance_or_-1_for_inf: count})
    and per_variant_null_accumulators maps variant_name -> dict with
    sum_null, sumsq_null, valid_count, inf_count arrays (all shaped like
    that variant's dc_real matrix).
    """
    real_degree = {name: deg for name, deg in zip(ppi_graph.vs["name"], ppi_graph.degree())}
    gene_bin = np.array([_degree_bin(real_degree[gn]) for gn in union_genes])
    n_union = len(union_genes)
    n_bins = _MAX_DEGREE_BIN + 1

    # bin-pair key (unordered) -> flat index, distance bucketed 0..30, 31 = inf
    dist_cap = 31
    n_keys = n_bins * n_bins
    pooled_counts = np.zeros(n_keys * (dist_cap + 1), dtype=np.int64)

    iu = np.triu_indices(n_union, k=1)
    bin_lo = np.minimum(gene_bin[iu[0]], gene_bin[iu[1]])
    bin_hi = np.maximum(gene_bin[iu[0]], gene_bin[iu[1]])
    key = bin_lo * n_bins + bin_hi

    accum: dict[str, dict] = {}
    for vname, spec in variant_specs.items():
        shape = spec["dc_real"].shape
        accum[vname] = {
            "sum_null": np.zeros(shape),
            "sumsq_null": np.zeros(shape),
            "valid_count": np.zeros(shape, dtype=np.int64),
        }

    # Mixing diagnostics (see mixing_diagnostics docstring and the
    # rq2/README.md rewiring-mixing section): swap acceptance rate is free
    # (read off graph attributes _seeded_double_edge_swap already sets), so
    # it's tracked on every draw. The edge-set Jaccard overlap check is not
    # free (rebuilds two ~1.1M-edge sets per call) - a direct sensitivity
    # investigation (30 reduced draws at n_trials = 1x/2x/5x ecount())
    # found degree-bin null distributions and representative drug-pair
    # bootstrap p-values stable well within sampling noise across that 5x
    # range, so n_trials = ecount() is kept and this diagnostic is sampled
    # on only the first MIXING_DIAGNOSTIC_SAMPLE_DRAWS draws, not all
    # n_draws, to report real evidence without paying its cost every draw.
    swap_acceptance_rates: list[float] = []
    sampled_mixing_diagnostics: list[dict] = []
    n_disconnected_draws_union = 0
    for i in range(n_draws):
        draw_rng = np.random.default_rng((seed, i))
        g2 = _seeded_double_edge_swap(ppi_graph, ppi_graph.ecount(), draw_rng)
        if "n_swap_attempts" in g2.attributes() and g2["n_swap_attempts"]:
            swap_acceptance_rates.append(g2["n_swap_successes"] / g2["n_swap_attempts"])
        if i < MIXING_DIAGNOSTIC_SAMPLE_DRAWS:
            sampled_mixing_diagnostics.append(mixing_diagnostics(ppi_graph, g2))
        D = np.array(g2.distances(source=union_genes, target=union_genes))

        d_upper = D[iu]
        inf_mask = ~np.isfinite(d_upper)
        if inf_mask.any():
            n_disconnected_draws_union += 1
        bucketed = np.where(inf_mask, dist_cap, np.minimum(d_upper, dist_cap - 1).astype(np.int64))
        flat_idx = key * (dist_cap + 1) + bucketed
        pooled_counts += np.bincount(flat_idx, minlength=n_keys * (dist_cap + 1))

        for vname, spec in variant_specs.items():
            positions = spec["positions_in_union"]
            D_variant = D[np.ix_(positions, positions)]
            dc_null, _, _ = _closest_distance_all_pairs(
                D_variant, spec["variant_gene_index"], spec["drug_genes"], spec["drug_order"]
            )
            finite = np.isfinite(dc_null)
            acc = accum[vname]
            acc["sum_null"] += np.where(finite, dc_null, 0.0)
            acc["sumsq_null"] += np.where(finite, dc_null, 0.0) ** 2
            acc["valid_count"] += finite.astype(np.int64)

    pooled_bin_freq: dict[tuple[int, int], Counter] = {}
    pooled_counts = pooled_counts.reshape(n_keys, dist_cap + 1)
    for lo in range(n_bins):
        for hi in range(lo, n_bins):
            k = lo * n_bins + hi
            row = pooled_counts[k]
            if row.sum() == 0:
                continue
            counter: Counter = Counter()
            for d in range(dist_cap):
                if row[d] > 0:
                    counter[d] = int(row[d])
            if row[dist_cap] > 0:
                counter[-1] = int(row[dist_cap])  # -1 sentinel for "disconnected"
            pooled_bin_freq[(lo, hi)] = counter

    meta = {
        "n_draws": n_draws,
        "n_draws_with_any_disconnected_gene_pair": n_disconnected_draws_union,
        "n_gene_pairs_in_union_universe": int(iu[0].size),
        "rewiring_mixing_diagnostics": {
            "note": (
                "swap_acceptance_rate is averaged over all n_draws (free to "
                "compute); the edge-overlap fields are averaged over only "
                "the first draws (see n_draws_sampled_for_edge_overlap) - "
                "see rq2/README.md's rewiring-mixing section for the "
                "n_trials sensitivity check (1x/2x/5x ecount()) that "
                "justified keeping n_trials = ecount() in production rather "
                "than assuming it from degree-preservation and seed "
                "reproducibility alone."
            ),
            "mean_swap_acceptance_rate": float(np.mean(swap_acceptance_rates)) if swap_acceptance_rates else None,
            "n_draws_sampled_for_edge_overlap": len(sampled_mixing_diagnostics),
            "mean_fraction_of_original_edges_replaced": (
                float(np.mean([d["fraction_of_original_edges_replaced"] for d in sampled_mixing_diagnostics]))
                if sampled_mixing_diagnostics else None
            ),
            "mean_edge_set_jaccard_overlap_vs_original": (
                float(np.mean([d["edge_set_jaccard_overlap"] for d in sampled_mixing_diagnostics]))
                if sampled_mixing_diagnostics else None
            ),
        },
    }
    return pooled_bin_freq, accum, gene_bin, meta


def _bin_slot_table(pooled_bin_freq: dict[tuple[int, int], Counter], lo: int, hi: int) -> np.ndarray | None:
    """The pooled empirical distribution for degree-bin pair (lo, hi),
    expanded into a flat array of raw observed values (one slot per
    observation, e.g. {1: 3, 2: 5} -> [1,1,1,2,2,2,2,2]). This is
    DETERMINISTIC data - the same slot table for a given (lo, hi) every
    time - so, unlike an actual drawn SAMPLE, it is always safe to build
    once and cache: caching it never introduces the kind of cross-term
    correlation that caching a drawn sample would (see
    _bootstrap_pvalues_for_variant's multi-gene path, which depends on this
    distinction). Disconnected observations (sentinel -1) become np.inf so
    the Guney min-of-distances formula treats them correctly (a far/
    unreachable partner, never preferred over a closer one), not discarded
    or zeroed. Uniform-index sampling from this flat table (via
    np.random.Generator.integers, see _draw_fresh_sample) is both exactly
    equivalent to weighted resampling from the empirical distribution AND
    several times faster than rng.choice(..., p=probs), since it skips the
    latter's internal cumulative-sum/searchsorted step - the only reason
    giving every multi-gene gene-pair term its own fresh, independent draw
    (see the fix below) stays computationally tractable at this scale.
    """
    counter = pooled_bin_freq.get((lo, hi))
    if not counter:
        return None
    slots: list[float] = []
    for d, count in counter.items():
        slots.extend([np.inf if d == -1 else float(d)] * count)
    return np.array(slots)


def _draw_fresh_sample(slot_table: np.ndarray | None, n_samples: int, rng: np.random.Generator) -> np.ndarray:
    """ONE fresh, independent resample of n_samples values (with
    replacement) from slot_table. Every call advances rng's state and
    returns independent output - callers must call this ONCE PER DISTINCT
    gene-pair term that needs a draw, never cache and reuse the returned
    array for a different term (that reuse is exactly the dependence bug
    this function's call sites were fixed to avoid)."""
    if slot_table is None or slot_table.size == 0:
        return np.array([])
    idx = rng.integers(0, slot_table.size, size=n_samples)
    return slot_table[idx]


def _bootstrap_distribution_for_bin_pair(
    pooled_bin_freq: dict[tuple[int, int], Counter], lo: int, hi: int, n_samples: int, rng: np.random.Generator
) -> np.ndarray:
    """One fresh resample of n_samples synthetic gene-pair distances from
    the pooled empirical distribution for degree-bin pair (lo, hi). Thin
    wrapper over _bin_slot_table + _draw_fresh_sample for callers (the
    singleton-pair path) that only ever need one draw per bin and don't
    need to manage a slot-table cache themselves."""
    return _draw_fresh_sample(_bin_slot_table(pooled_bin_freq, lo, hi), n_samples, rng)


def _bootstrap_pvalues_for_variant(
    drug_genes: dict[str, set[str]],
    drug_order: list[str],
    dc_real: np.ndarray,
    sizes: np.ndarray,
    gene_bin_lookup: dict[str, int],
    pooled_bin_freq: dict[tuple[int, int], Counter],
    pairs_i: np.ndarray,
    pairs_j: np.ndarray,
    n_bootstrap: int,
    n_bootstrap_multi_gene: int,
    seed: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Empirical bootstrap p-value for each (pairs_i[k], pairs_j[k]) drug
    pair's real d_c, built by resampling every needed gene-pair distance
    independently from its degree-bin's pooled empirical reference
    distribution (see module docstring for the documented independence
    approximation this makes), recombined through the exact Guney formula.

    Singleton-target pairs (|A|=|B|=1) share ONE bootstrap sample array per
    distinct (bin_lo, bin_hi) combination across every drug pair that
    reduces to that bin pair, compared via np.searchsorted against a single
    sorted sample - O(log n_bootstrap) per pair, not O(n_bootstrap). This is
    NOT the same kind of sharing the multi-gene fix below removes: here,
    each singleton pair's own real d_c is a single number compared against
    one shared reference null distribution (standard Monte Carlo p-value
    practice - the same thing as comparing many test statistics against one
    t-table), never COMBINED with another pair's draw inside a formula. It
    is what makes testing hundreds of thousands of pairs with a 200k-sample
    bootstrap tractable at all.

    Multi-gene-target pairs are NOT rare in the multiprotein-sensitivity
    variants (40-48% of drugs there have 2+ targets, confirmed by direct
    count). Unlike the singleton case, a multi-gene pair's bootstrap null
    COMBINES several gene-pair draws via the Guney min-of-distances formula
    within one replicate - so every distinct (ga, gb) term needed must get
    its own fresh, independent draw (see _draw_fresh_sample and the
    "Shared across EVERY multi-gene pair" comment below for why an earlier
    version of this function got this wrong by caching the drawn SAMPLE,
    not just the static per-bin distribution, across terms). Each pair's
    own combination of gene bins still has to be recombined individually
    through the min-of-distances formula (that part can't be shared across
    pairs), at a smaller n_bootstrap_multi_gene - a resolution deliberately
    traded down from the singleton case's; both floors are reported
    explicitly per variant, not conflated.
    """
    rng = np.random.default_rng(_stable_seed(seed, "bootstrap"))
    n_pairs = pairs_i.size
    p_values = np.full(n_pairs, np.nan)
    at_floor = np.zeros(n_pairs, dtype=bool)
    resolution_floor = np.full(n_pairs, np.nan)

    # Bucket every tested pair into "singleton vs singleton" (the dominant
    # case) grouped by its (bin_lo, bin_hi), or "multi-gene" (rarer, needs
    # its own bootstrap because the specific combination of gene bins
    # varies pair to pair). Grouping lets every pair sharing a bin pair
    # reuse ONE sorted bootstrap sample via np.searchsorted (O(log
    # n_bootstrap) per pair) instead of a fresh O(n_bootstrap) comparison
    # per pair - the difference between this being tractable at
    # hundreds-of-thousands-of-pairs scale or not.
    singleton_groups: dict[tuple[int, int], list[int]] = defaultdict(list)
    multi_gene_idx: list[int] = []
    pair_genes: dict[int, tuple[list[str], list[str]]] = {}

    for k in range(n_pairs):
        a_idx, b_idx = int(pairs_i[k]), int(pairs_j[k])
        if not np.isfinite(dc_real[a_idx, b_idx]):
            continue
        drug_a, drug_b = drug_order[a_idx], drug_order[b_idx]
        genes_a = sorted(drug_genes[drug_a])
        genes_b = sorted(drug_genes[drug_b])
        if len(genes_a) == 1 and len(genes_b) == 1:
            ga, gb = genes_a[0], genes_b[0]
            if ga not in gene_bin_lookup or gb not in gene_bin_lookup:
                continue
            bin_a, bin_b = gene_bin_lookup[ga], gene_bin_lookup[gb]
            singleton_groups[(min(bin_a, bin_b), max(bin_a, bin_b))].append(k)
        else:
            multi_gene_idx.append(k)
            pair_genes[k] = (genes_a, genes_b)

    for (lo, hi), idxs in singleton_groups.items():
        boot = _bootstrap_distribution_for_bin_pair(pooled_bin_freq, lo, hi, n_bootstrap, rng)
        if boot.size == 0:
            continue
        boot_sorted = np.sort(boot)
        a_idxs = pairs_i[idxs].astype(int)
        b_idxs = pairs_j[idxs].astype(int)
        real_vals = dc_real[a_idxs, b_idxs]
        count_le = np.searchsorted(boot_sorted, real_vals, side="right")
        p = (1 + count_le) / (n_bootstrap + 1)
        p_values[idxs] = p
        at_floor[idxs] = count_le == 0
        resolution_floor[idxs] = 1.0 / (n_bootstrap + 1)

    # Only the STATIC slot tables (see _bin_slot_table) are cached and
    # shared across every multi-gene pair in this variant - that data is
    # deterministic, so caching it is always safe. What must NEVER be
    # cached/reused is an actual DRAWN sample: a previous version of this
    # function cached the drawn array itself per (bin_lo, bin_hi) and
    # reused it for every (ga, gb) term that happened to land in the same
    # bin - both within one pair's own min_a/min_b computation and across
    # every other multi-gene pair in the variant - which silently forced
    # those distinct, supposedly-independent gene-pair comparisons to take
    # the IDENTICAL value in every bootstrap replicate. That artificial
    # perfect correlation narrows the resulting d_c_boot distribution
    # (min(X, X) = X loses the averaging effect two genuinely independent
    # draws would have), which inflates apparent significance. Fixed here
    # via _bootstrap_dc_for_multi_gene_pair: every distinct (ga, gb) term
    # gets its own fresh, independent draw via _draw_fresh_sample (see
    # test_bootstrap_distinct_gene_pair_terms_get_independent_draws).
    multi_gene_rng = np.random.default_rng(_stable_seed(seed, "bootstrap", "multigene"))
    multi_gene_slot_table_cache: dict[tuple[int, int], np.ndarray | None] = {}

    def _slot_table(lo: int, hi: int) -> np.ndarray | None:
        key = (lo, hi)
        if key not in multi_gene_slot_table_cache:
            multi_gene_slot_table_cache[key] = _bin_slot_table(pooled_bin_freq, lo, hi)
        return multi_gene_slot_table_cache[key]

    for k in multi_gene_idx:
        a_idx, b_idx = int(pairs_i[k]), int(pairs_j[k])
        genes_a, genes_b = pair_genes[k]
        real_dc = dc_real[a_idx, b_idx]
        boot_dc = _bootstrap_dc_for_multi_gene_pair(
            genes_a, genes_b, gene_bin_lookup, _slot_table, n_bootstrap_multi_gene, multi_gene_rng
        )

        count_le = int(np.sum(boot_dc <= real_dc))
        p_values[k] = (1 + count_le) / (n_bootstrap_multi_gene + 1)
        at_floor[k] = count_le == 0
        resolution_floor[k] = 1.0 / (n_bootstrap_multi_gene + 1)

    return p_values, at_floor, resolution_floor


def _bootstrap_dc_for_multi_gene_pair(
    genes_a: list[str],
    genes_b: list[str],
    gene_bin_lookup: dict[str, int],
    slot_table_for_bin: Callable[[int, int], np.ndarray | None],
    n_bootstrap: int,
    rng: np.random.Generator,
) -> np.ndarray:
    """The bootstrap null array (length n_bootstrap) for one multi-gene
    drug pair's d_c, via the exact Guney mean-of-minimums formula:
    d_c = (sum_a min_b dist(a,b) + sum_b min_a dist(a,b)) / (|A|+|B|).

    Every distinct (ga, gb) term gets exactly ONE fresh, independent draw
    from its degree bin's slot table (via slot_table_for_bin + a single
    shared `rng`) - reused for BOTH its min_a[ai] and min_b[bi]
    contribution within this one pair's computation, since those refer to
    the same physical gene-pair distance in one synthetic replicate, not
    two independent quantities. Pulled out of
    `_bootstrap_pvalues_for_variant` specifically so this independence
    property, and the exact recombination arithmetic, are both directly
    unit-testable (see tests/test_stage3_network_proximity.py) rather than
    only indirectly observable through a single resulting p-value.
    """
    min_a = np.full((len(genes_a), n_bootstrap), np.inf)
    min_b = np.full((len(genes_b), n_bootstrap), np.inf)

    for ai, ga in enumerate(genes_a):
        if ga not in gene_bin_lookup:
            continue
        for bi, gb in enumerate(genes_b):
            if gb not in gene_bin_lookup:
                continue
            bin_a, bin_b = gene_bin_lookup[ga], gene_bin_lookup[gb]
            table = slot_table_for_bin(min(bin_a, bin_b), max(bin_a, bin_b))
            sample = _draw_fresh_sample(table, n_bootstrap, rng)
            if sample.size == 0:
                continue
            min_a[ai] = np.minimum(min_a[ai], sample)
            min_b[bi] = np.minimum(min_b[bi], sample)

    with np.errstate(invalid="ignore"):
        return (min_a.sum(axis=0) + min_b.sum(axis=0)) / (len(genes_a) + len(genes_b))


def _proximity_analysis(
    variant_name: str,
    drug_gene_pairs: list[tuple[str, str]],
    molecule_names: dict[str, str | None],
    ppi_graph: ig.Graph,
) -> tuple[dict, dict]:
    """Builds this variant's real d_c matrix and the inputs
    _build_null_reference needs; the actual null-draw loop is shared across
    variants by the caller (main()), not run per-variant here."""
    drug_genes = _target_sets(drug_gene_pairs)
    drug_order = sorted(drug_genes.keys())

    all_genes = sorted({gn for genes in drug_genes.values() for gn in genes})
    ppi_node_set = set(ppi_graph.vs["name"])
    genes_in_ppi = [gn for gn in all_genes if gn in ppi_node_set]
    genes_dropped = [gn for gn in all_genes if gn not in ppi_node_set]
    gene_index = {gn: i for i, gn in enumerate(genes_in_ppi)}

    D_real = np.array(ppi_graph.distances(source=genes_in_ppi, target=genes_in_ppi))
    n_disconnected_gene_pairs = int(np.isinf(D_real).sum())

    dc_real, shared, sizes = _closest_distance_all_pairs(D_real, gene_index, drug_genes, drug_order)
    n_drugs_excluded_no_ppi_genes = int((sizes == 0).sum())

    spec = {
        "drug_genes": drug_genes,
        "drug_order": drug_order,
        "dc_real": dc_real,
        "shared": shared,
        "sizes": sizes,
        "genes_in_ppi": genes_in_ppi,
        "variant_gene_index": gene_index,
        "n_drugs": len(drug_order),
        "n_distinct_target_genes": len(all_genes),
        "n_target_genes_in_ppi": len(genes_in_ppi),
        "n_target_genes_dropped_not_in_ppi": len(genes_dropped),
        "n_drugs_excluded_no_ppi_mapped_targets": n_drugs_excluded_no_ppi_genes,
        "n_disconnected_gene_pairs_in_real_ppi": n_disconnected_gene_pairs,
    }
    return spec, molecule_names


def _finalize_proximity_result(
    variant_name: str,
    spec: dict,
    molecule_names: dict[str, str | None],
    accum: dict,
    gene_bin: np.ndarray,
    union_genes: list[str],
    pooled_bin_freq: dict,
    n_draws: int,
    n_bootstrap: int,
    n_bootstrap_multi_gene: int,
    seed: int,
) -> dict:
    drug_order = spec["drug_order"]
    drug_genes = spec["drug_genes"]
    dc_real = spec["dc_real"]
    shared = spec["shared"]
    sizes = spec["sizes"]
    n_drugs = spec["n_drugs"]

    sum_null, sumsq_null, valid_count = accum["sum_null"], accum["sumsq_null"], accum["valid_count"]
    with np.errstate(divide="ignore", invalid="ignore"):
        mean_null = np.where(valid_count > 0, sum_null / np.maximum(valid_count, 1), np.nan)
        var_raw = sumsq_null / np.maximum(valid_count, 1) - mean_null**2
        var_null = np.where(valid_count > 1, np.clip(var_raw, 0, None) * (valid_count / np.maximum(valid_count - 1, 1)), np.nan)
        sd_null = np.sqrt(var_null)
        z_explore = (dc_real - mean_null) / sd_null
    p_explore = norm.cdf(z_explore)
    inf_count = n_draws - valid_count

    iu = np.triu_indices(n_drugs, k=1)
    valid = (
        (shared[iu] == 0)
        & (sizes[iu[0]] > 0) & (sizes[iu[1]] > 0)
        & np.isfinite(dc_real[iu])
    )
    rows_i, rows_j = iu[0][valid], iu[1][valid]

    gene_bin_lookup = {gn: int(b) for gn, b in zip(union_genes, gene_bin)}
    p_boot, at_floor, resolution_floor = _bootstrap_pvalues_for_variant(
        drug_genes, drug_order, dc_real, sizes, gene_bin_lookup, pooled_bin_freq,
        rows_i, rows_j, n_bootstrap, n_bootstrap_multi_gene, seed,
    )
    testable = np.isfinite(p_boot)
    rows_i_t, rows_j_t = rows_i[testable], rows_j[testable]
    p_boot_t = p_boot[testable]
    at_floor_t = at_floor[testable]
    resolution_floor_t = resolution_floor[testable]
    q_boot_t = false_discovery_control(p_boot_t) if p_boot_t.size else np.array([])

    pair_z_explore = z_explore[rows_i_t, rows_j_t]
    pair_p_explore = p_explore[rows_i_t, rows_j_t]
    pair_inf_count = inf_count[rows_i_t, rows_j_t]
    # sd_null is 0 (every null draw gave the exact same d_c) whenever the
    # bootstrap tail is also near-degenerate - np.nanmean/nanmedian silently
    # include the resulting +-inf z-scores, which is how mean_z_score ended
    # up literally "Infinity" in earlier runs. Exclude non-finite values from
    # the aggregate and report how many pairs they affected instead of
    # letting them leak in silently.
    finite_z_mask = np.isfinite(pair_z_explore)
    n_nonfinite_z = int((~finite_z_mask).sum())
    finite_z = pair_z_explore[finite_z_mask]

    order = np.argsort(p_boot_t)
    top_rows = []
    for rank in order[:TOP_PAIRS_PER_VARIANT]:
        a, b = drug_order[rows_i_t[rank]], drug_order[rows_j_t[rank]]
        top_rows.append({
            "molecule_a_id": a, "molecule_a_name": molecule_names.get(a),
            "molecule_b_id": b, "molecule_b_name": molecule_names.get(b),
            "closest_distance_dc": round(float(dc_real[rows_i_t[rank], rows_j_t[rank]]), 4),
            "bootstrap_p_value": float(p_boot_t[rank]),
            "bootstrap_p_at_resolution_floor": bool(at_floor_t[rank]),
            "bootstrap_resolution_floor_for_this_pair": float(resolution_floor_t[rank]),
            "bootstrap_q_value_bh_fdr": float(q_boot_t[rank]) if q_boot_t.size else None,
            "exploratory_z_score_normal_approx": round(float(pair_z_explore[rank]), 4) if np.isfinite(pair_z_explore[rank]) else None,
            "exploratory_p_value_normal_approx": float(pair_p_explore[rank]) if np.isfinite(pair_p_explore[rank]) else None,
            "n_null_draws_disconnected_this_pair": int(pair_inf_count[rank]),
        })

    return {
        "n_drugs": n_drugs,
        "n_distinct_target_genes": spec["n_distinct_target_genes"],
        "n_target_genes_in_ppi": spec["n_target_genes_in_ppi"],
        "n_target_genes_dropped_not_in_ppi": spec["n_target_genes_dropped_not_in_ppi"],
        "n_drugs_excluded_no_ppi_mapped_targets": spec["n_drugs_excluded_no_ppi_mapped_targets"],
        "n_disconnected_gene_pairs_in_real_ppi": spec["n_disconnected_gene_pairs_in_real_ppi"],
        "n_ppi_null_draws": n_draws,
        "n_bootstrap_samples_singleton_pairs": n_bootstrap,
        "n_bootstrap_samples_multi_gene_pairs": n_bootstrap_multi_gene,
        "bootstrap_p_value_resolution_floor_singleton_pairs": 1.0 / (n_bootstrap + 1),
        "bootstrap_p_value_resolution_floor_multi_gene_pairs": 1.0 / (n_bootstrap_multi_gene + 1),
        "n_target_disjoint_pairs_tested": int(valid.sum()),
        "n_target_disjoint_pairs_bootstrap_testable": int(testable.sum()),
        "n_pairs_at_bootstrap_resolution_floor": int(at_floor_t.sum()),
        "n_significant_q_lt_0.05": int((q_boot_t < 0.05).sum()) if q_boot_t.size else 0,
        "n_significant_q_lt_0.10": int((q_boot_t < 0.10).sum()) if q_boot_t.size else 0,
        "median_bootstrap_p_value": float(np.median(p_boot_t)) if p_boot_t.size else None,
        "exploratory_normal_approx": {
            "note": (
                "Retained per the project's standing instruction not to discard this "
                "analysis - NOT used for the significant-pair / FDR headline above. "
                "Mean/SD now exclude (not zero-fill) null draws where this specific "
                "pair's d_c was undefined due to a disconnected gene pair in that "
                "rewired draw; n_null_draws_disconnected (per pair, in the top-pairs "
                "CSV) reports how often that happened. mean/median_z_score below "
                "additionally exclude pairs whose own z-score is +-inf (sd_null == 0, "
                "i.e. every null draw gave this pair the exact same d_c) or NaN - "
                "n_pairs_with_nonfinite_z_score reports how many pairs that affected, "
                "rather than letting an infinite value leak into mean/median silently."
            ),
            "n_pairs_with_nonfinite_z_score": n_nonfinite_z,
            "mean_z_score": float(np.mean(finite_z)) if finite_z.size else None,
            "median_z_score": float(np.median(finite_z)) if finite_z.size else None,
        },
        "top_pairs": top_rows,
    }


def _write_csv(rows: list[dict], path: Path, fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _json_safe(obj):
    """Recursively replace non-finite floats (inf, -inf, NaN) with None so
    json.dumps emits standards-compliant JSON. Python's json module happily
    writes the bare tokens Infinity/-Infinity/NaN by default, which many
    JSON parsers (and the JSON spec itself) reject - this is a belt-and-
    suspenders pass over the whole audit dict, on top of the aggregate-level
    fixes in _finalize_proximity_result, in case any other non-finite value
    ever reaches this function."""
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, dict):
        return {k: _json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_safe(v) for v in obj]
    return obj


def main() -> None:
    variants, dominance_by_parent_per_variant, molecule_names, _, _, _ = build_variants()

    ppi_df = load_human_ppi()
    ppi_graph = build_full_ppi_graph(ppi_df)
    print(f"Loaded PPI graph: {ppi_graph.vcount()} proteins, {ppi_graph.ecount()} edges.")

    union_genes, union_gene_index = _build_shared_gene_universe(variants, ppi_graph)
    print(f"Shared target-gene universe across all variants: {len(union_genes)} genes in PPI.")

    print("Building per-variant real d_c matrices...")
    variant_specs: dict[str, dict] = {}
    for variant_name, pairs in variants.items():
        spec, _ = _proximity_analysis(variant_name, pairs, molecule_names, ppi_graph)
        positions = np.array([union_gene_index[gn] for gn in spec["genes_in_ppi"]], dtype=int)
        spec["positions_in_union"] = positions
        variant_specs[variant_name] = spec

    print(f"Running {N_PPI_NULL_DRAWS} shared PPI-rewiring draws (seeded double-edge-swap)...")
    pooled_bin_freq, accum, gene_bin, null_meta = _build_null_reference(
        ppi_graph, union_genes, union_gene_index, variant_specs, N_PPI_NULL_DRAWS, NULL_SEED
    )
    print(
        f"  done. {null_meta['n_draws_with_any_disconnected_gene_pair']}/{N_PPI_NULL_DRAWS} draws "
        f"produced at least one disconnected gene pair in the {len(union_genes)}-gene union universe."
    )

    audit: dict = {
        "caveat": (
            "This stage tests two things Stage 2 explicitly left open: (1) whether Stage 2's "
            "modularity is more than a degree-preserving random graph would show, and (2) "
            "whether target-disjoint drug pairs sit closer together in the real PPI network "
            "than a degree-preserving random network would predict. For (2), significance is "
            "now assessed via a degree-stratified empirical bootstrap (see module docstring), "
            "not a normal approximation - a direct investigation showed the normal "
            "approximation's p-values were wrong by roughly 10 orders of magnitude in the tail "
            "for small-target-set drug pairs, because the true null distance distribution is a "
            "near-degenerate few-point discrete distribution, not anything resembling normal. "
            "The old normal-approximation z-score/p-value is still reported per pair, labeled "
            "exploratory_normal_approx, but is not used for the significant-pair/FDR count."
        ),
        "n_modularity_null_draws": N_MODULARITY_NULL_DRAWS,
        "n_ppi_null_draws": N_PPI_NULL_DRAWS,
        "n_bootstrap_samples_singleton_pairs": N_BOOTSTRAP_SAMPLES,
        "n_bootstrap_samples_multi_gene_pairs": N_BOOTSTRAP_SAMPLES_MULTI_GENE,
        "shared_gene_universe_size": len(union_genes),
        "null_reference_build": null_meta,
        "variants": {},
    }

    for variant_name, pairs in variants.items():
        print(f"\n=== {variant_name} ===")
        g = project_drug_drug_graph(pairs)
        print(f"Modularity null model ({N_MODULARITY_NULL_DRAWS} draws)...")
        modularity_result = _modularity_null(g, N_MODULARITY_NULL_DRAWS, NULL_SEED)
        print(
            f"  Leiden modularity {modularity_result['observed_leiden_modularity']:.3f} "
            f"vs. null mean {modularity_result['null_leiden']['mean']:.3f} "
            f"(z={modularity_result['null_leiden']['z']})"
        )

        print("Bootstrap-calibrating proximity p-values...")
        proximity_result = _finalize_proximity_result(
            variant_name, variant_specs[variant_name], molecule_names,
            accum[variant_name], gene_bin, union_genes, pooled_bin_freq,
            N_PPI_NULL_DRAWS, N_BOOTSTRAP_SAMPLES, N_BOOTSTRAP_SAMPLES_MULTI_GENE, NULL_SEED,
        )
        print(
            f"  {proximity_result['n_target_disjoint_pairs_tested']} target-disjoint pairs tested; "
            f"{proximity_result['n_significant_q_lt_0.05']} significant at q<0.05 (bootstrap)."
        )

        _write_csv(
            proximity_result.pop("top_pairs"),
            RESULTS_DIR / f"stage3_proximity_top_pairs_{variant_name}.csv",
            [
                "molecule_a_id", "molecule_a_name", "molecule_b_id", "molecule_b_name",
                "closest_distance_dc", "bootstrap_p_value", "bootstrap_p_at_resolution_floor",
                "bootstrap_resolution_floor_for_this_pair", "bootstrap_q_value_bh_fdr",
                "exploratory_z_score_normal_approx",
                "exploratory_p_value_normal_approx", "n_null_draws_disconnected_this_pair",
            ],
        )

        audit["variants"][variant_name] = {
            "modularity_significance": modularity_result,
            "network_proximity": proximity_result,
        }

    audit_path = RESULTS_DIR / "stage3_audit.json"
    audit_path.write_text(json.dumps(_json_safe(audit), indent=2))
    print(f"\nWrote {audit_path} and stage3_proximity_top_pairs_<variant>.csv files to {RESULTS_DIR}")


if __name__ == "__main__":
    main()
