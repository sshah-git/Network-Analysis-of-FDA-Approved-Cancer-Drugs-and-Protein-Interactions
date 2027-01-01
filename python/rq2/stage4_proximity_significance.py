"""RQ2 Stage 4, step 6: is observed gene-to-target proximity closer than
chance?

stage4_target_proximity.py found that almost every NCG gene sits within 1-2
hops of *some* directly-targeted gene, and flagged that this is close to
uninformative on its own in a graph this dense - nearly anything would look
"close" to a sizeable target set by chance. This module is the significance
test that descriptive pass explicitly deferred: for each NCG gene (and for
each gene set as a whole), is its observed nearest-target distance closer
than a *degree-aware randomized* target set of the same size would produce?

**Null model, exactly as specified on review**: for a given real target set
T (size k), a random draw replaces T with a same-size set T' built to have
a comparable *degree distribution* to T, not drawn uniformly from every
protein in the graph - a uniform draw would systematically favor low-degree
vertices (most proteins are low-degree) and bias every gene toward looking
"far" from a typical random set, inflating the apparent enrichment of the
real, typically higher-degree target set. Concretely: every vertex is
binned by `floor(log2(degree))` (capped at bin 14) - the identical binning
Stage 3's proximity bootstrap already uses and was validated there, reused
here rather than inventing a second scheme - and a random draw samples,
*within each bin*, exactly as many vertices (without replacement, from that
bin's full vertex pool) as the real target set has in that bin. This
preserves both the target-set size and its degree-bin profile exactly,
every single draw.

**One BFS per draw, not more** - the same supersource trick
stage4_target_proximity.py uses (one BFS gives the nearest-distance for
every vertex in the graph simultaneously, which is every NCG gene's null
value for that draw in one pass - not one BFS per gene).

**Two levels of test, both reported, neither substituting for the other:**

- **Per-gene**: for each NCG gene with a finite *observed* distance, build
  its null distribution from that gene's distance across every draw, and
  compute an empirical one-sided p-value - the fraction of random draws
  where this gene ended up at least as close to a random target set as it
  is to the real one (smaller p = stronger evidence the gene is genuinely
  near real targets, not just near any same-size/degree set). A draw where
  the gene is unreachable from that draw's random targets counts against
  closeness (it cannot be "at least as close" as a finite observed
  distance), never silently dropped from the denominator.
- **Per-gene-set**: the same idea applied to the gene set's *median*
  distance (over its finite-distance genes) as the test statistic, against
  a null distribution of that same median recomputed per draw - this is the
  more robust, lower-multiple-comparison-burden answer to the motivating
  question ("are cancer-driver genes as a whole closer to drug targets than
  chance"), and is less sensitive to any single gene's idiosyncrasies than
  the per-gene test.

Both use the same empirical p-value formula as Stage 3's bootstrap:
`p = (1 + count_at_least_as_close) / (n_draws + 1)`, with resolution floor
`1/(n_draws + 1)` reported explicitly. Benjamini-Hochberg FDR correction
(`scipy.stats.false_discovery_control`, same as Stage 3) is applied **within
each (graph_variant, target_variant) combination separately** - a
population- and network-variant-specific family of tests, not pooled
across approved/investigational, primary/multi-protein, or
physical-only/all-interaction, for the same reason those are never pooled
elsewhere in this analysis.

**What this does not do**: genes with no observed distance at all
(`absent_from_graph` or `undetermined_identity`, from
stage4_target_proximity.py) are excluded here too - there is nothing to
test. A gene whose *observed* distance is itself
`unreachable_different_component` is also excluded from the significance
test (there is no finite observed value to ask "is this closer than
chance" about), and reported in its own category rather than silently
dropped.

**Genes that are themselves already a direct drug target (observed
distance 0) are also excluded from the per-gene test**, discovered as a
necessary fix partway through this module's first production run, not
designed in from the start: for such a gene, "is it closer than chance to
a target" degenerates into "how often does a degree-matched random draw
happen to re-pick this exact vertex" - a question about sampling a finite
vertex pool, not about genuine network proximity. Confirmed empirically
before this exclusion was added: in the first run, every nominally
"significant" (p<0.05, pre-FDR) per-gene result in 6 of the 8
(graph_variant, target_variant) combinations had observed_distance exactly
0, and the 1-3 exceptions in the remaining 2 combinations did not survive
FDR correction either - a spurious signal, not a real one. The exclusion
count is reported explicitly as `n_genes_excluded_already_direct_target` in
`compute_significance_for_variant`'s returned `meta` dict (alongside
`n_genes_excluded_unreachable` and `n_genes_tested`), and these distance-0
genes are excluded from the gene-set-level median statistic too, for the
same reason.
"""
from __future__ import annotations

import json
import math
from collections import Counter
from dataclasses import asdict, dataclass
from pathlib import Path

import igraph as ig
import numpy as np
from scipy.stats import false_discovery_control

from cancer_network.hgnc import load_hgnc_tables
from rq2.stage4_gene_mapping import build_ncg_gene_sets
from rq2.stage4_target_proximity import (
    GRAPH_VARIANTS,
    TARGET_EDGE_FILES,
    build_graph_and_gene_resolution,
    load_target_gene_symbols,
    nearest_target_distance_by_vertex,
    resolve_target_symbols_to_graph_vertices,
)

RESULTS_DIR = Path(__file__).parent / "results"

N_RANDOM_TARGET_DRAWS = 1000
NULL_SEED = 0
_MAX_DEGREE_BIN = 14  # matches stage3_network_proximity._degree_bin exactly


def _degree_bin(degree: int) -> int:
    """Intentionally identical to stage3_network_proximity._degree_bin -
    duplicated rather than imported, to keep this module decoupled from
    Stage 3's internals while still using the same, already-reviewed
    binning scheme."""
    return min(int(math.floor(math.log2(max(degree, 1)))), _MAX_DEGREE_BIN)


def build_degree_bin_index(graph: ig.Graph) -> dict[int, list[str]]:
    """Every vertex name in `graph`, grouped by its degree bin."""
    index: dict[int, list[str]] = {}
    for name, degree in zip(graph.vs["name"], graph.degree()):
        index.setdefault(_degree_bin(degree), []).append(name)
    return index


def target_set_bin_counts(target_vertex_names: set[str], degree_by_vertex: dict[str, int]) -> Counter:
    return Counter(_degree_bin(degree_by_vertex[name]) for name in target_vertex_names)


def sample_degree_matched_target_set(
    bin_counts: Counter, bin_index: dict[int, list[str]], rng: np.random.Generator
) -> set[str]:
    """One random target set of the same size and degree-bin profile as the
    real one: for every bin, draw exactly as many vertices (without
    replacement) as the real target set has in that bin."""
    sampled: set[str] = set()
    for degree_bin_value, count in bin_counts.items():
        pool = bin_index.get(degree_bin_value, [])
        if count > len(pool):
            raise ValueError(
                f"degree bin {degree_bin_value} needs {count} vertices but the graph only has "
                f"{len(pool)} - degree-matched sampling without replacement is infeasible here."
            )
        chosen = rng.choice(len(pool), size=count, replace=False)
        sampled.update(pool[i] for i in chosen)
    return sampled


@dataclass(frozen=True)
class GeneSignificanceResult:
    gene: str
    observed_distance: int
    n_draws: int
    n_null_unreachable: int  # draws where this gene had no path to that draw's random targets
    p_value: float
    q_value_bh_fdr: float | None  # filled in after BH correction across the family


@dataclass(frozen=True)
class GeneSetSignificanceResult:
    gene_set_name: str
    n_genes_with_observed_distance: int  # finite-distance genes actually used in the test
    observed_median_distance: float
    n_draws: int
    n_null_draws_fully_unreachable: int  # draws where every gene in the set was unreachable
    p_value: float
    q_value_bh_fdr: float | None


def _median(values: list[int]) -> float:
    s = sorted(values)
    n = len(s)
    mid = n // 2
    return float(s[mid]) if n % 2 == 1 else (s[mid - 1] + s[mid]) / 2.0


def compute_significance_for_variant(
    graph: ig.Graph,
    gene_resolution: dict,
    gene_sets: dict[str, set[str]],
    target_vertices: set[str],
    n_draws: int = N_RANDOM_TARGET_DRAWS,
    seed: int = NULL_SEED,
) -> tuple[dict[str, GeneSignificanceResult], dict[str, GeneSetSignificanceResult], dict]:
    observed_distance = nearest_target_distance_by_vertex(graph, target_vertices)
    degree_by_vertex = dict(zip(graph.vs["name"], graph.degree()))
    bin_index = build_degree_bin_index(graph)
    bin_counts = target_set_bin_counts(target_vertices, degree_by_vertex)

    genes_in_graph = {
        gene: res.vertex_name for gene, res in gene_resolution.items() if res.status == "in_graph"
    }
    # null_by_gene[gene][i] = this gene's nearest-target distance on draw i (None if unreachable)
    null_by_gene: dict[str, list[int | None]] = {gene: [] for gene in genes_in_graph}

    rng = np.random.default_rng(seed)
    for _ in range(n_draws):
        random_targets = sample_degree_matched_target_set(bin_counts, bin_index, rng)
        draw_distance = nearest_target_distance_by_vertex(graph, random_targets)
        for gene, vertex in genes_in_graph.items():
            null_by_gene[gene].append(draw_distance[vertex])

    gene_results: dict[str, GeneSignificanceResult] = {}
    n_excluded_unreachable = 0
    n_excluded_already_direct_target = 0
    for gene, vertex in genes_in_graph.items():
        obs = observed_distance[vertex]
        if obs is None:
            n_excluded_unreachable += 1
            continue  # observed itself unreachable - no finite value to test
        if obs == 0:
            # This gene IS itself a drug target. "Closer than chance to a
            # target" is ill-posed here - it would just measure how likely
            # a degree-matched random draw is to re-pick this exact vertex,
            # not whether the gene sits near *other* targets. Confirmed
            # empirically, not just reasoned about: on the first production
            # run, every one of these genes' trivially small p-values (from
            # rarely being re-selected by chance) accounted for effectively
            # all nominally "p<0.05" hits before FDR correction, while zero
            # genes at distance >= 1 reached that threshold - a spurious
            # signal this exclusion removes, not a real one it discards.
            n_excluded_already_direct_target += 1
            continue
        null_values = null_by_gene[gene]
        n_unreachable = sum(1 for d in null_values if d is None)
        count_at_least_as_close = sum(1 for d in null_values if d is not None and d <= obs)
        p_value = (1 + count_at_least_as_close) / (n_draws + 1)
        gene_results[gene] = GeneSignificanceResult(
            gene=gene,
            observed_distance=obs,
            n_draws=n_draws,
            n_null_unreachable=n_unreachable,
            p_value=p_value,
            q_value_bh_fdr=None,
        )

    gene_set_results: dict[str, GeneSetSignificanceResult] = {}
    for gene_set_name, gene_set in gene_sets.items():
        testable_genes = [g for g in sorted(gene_set) if g in gene_results]
        if not testable_genes:
            continue
        observed_values = [gene_results[g].observed_distance for g in testable_genes]
        observed_median = _median(observed_values)

        null_medians: list[float | None] = []
        n_fully_unreachable = 0
        for i in range(n_draws):
            draw_values = [null_by_gene[g][i] for g in testable_genes]
            finite_draw_values = [d for d in draw_values if d is not None]
            if finite_draw_values:
                null_medians.append(_median(finite_draw_values))
            else:
                null_medians.append(None)
                n_fully_unreachable += 1

        count_at_least_as_close = sum(
            1 for m in null_medians if m is not None and m <= observed_median
        )
        p_value = (1 + count_at_least_as_close) / (n_draws + 1)
        gene_set_results[gene_set_name] = GeneSetSignificanceResult(
            gene_set_name=gene_set_name,
            n_genes_with_observed_distance=len(testable_genes),
            observed_median_distance=observed_median,
            n_draws=n_draws,
            n_null_draws_fully_unreachable=n_fully_unreachable,
            p_value=p_value,
            q_value_bh_fdr=None,
        )

    meta = {
        "n_genes_in_graph": len(genes_in_graph),
        "n_genes_excluded_unreachable": n_excluded_unreachable,
        "n_genes_excluded_already_direct_target": n_excluded_already_direct_target,
        "n_genes_tested": len(gene_results),
    }
    return gene_results, gene_set_results, meta


def _apply_bh_fdr(results: dict[str, GeneSignificanceResult | GeneSetSignificanceResult]) -> None:
    """In-place: fills q_value_bh_fdr for every result in this family."""
    if not results:
        return
    keys = list(results.keys())
    p_values = np.array([results[k].p_value for k in keys])
    q_values = false_discovery_control(p_values)
    for key, q in zip(keys, q_values):
        r = results[key]
        if isinstance(r, GeneSignificanceResult):
            results[key] = GeneSignificanceResult(
                gene=r.gene, observed_distance=r.observed_distance, n_draws=r.n_draws,
                n_null_unreachable=r.n_null_unreachable, p_value=r.p_value, q_value_bh_fdr=float(q),
            )
        else:
            results[key] = GeneSetSignificanceResult(
                gene_set_name=r.gene_set_name, n_genes_with_observed_distance=r.n_genes_with_observed_distance,
                observed_median_distance=r.observed_median_distance, n_draws=r.n_draws,
                n_null_draws_fully_unreachable=r.n_null_draws_fully_unreachable,
                p_value=r.p_value, q_value_bh_fdr=float(q),
            )


def main() -> None:
    print("Loading HGNC reference tables and NCG gene sets...")
    tables = load_hgnc_tables()
    gene_sets = build_ncg_gene_sets()

    output_by_combo: dict[str, dict] = {}

    for graph_variant, ppi_path in GRAPH_VARIANTS.items():
        print(f"\n=== Graph variant: {graph_variant} ===")
        canonical_graph, canonical_vertex_by_hgnc_id, gene_resolution = build_graph_and_gene_resolution(
            ppi_path, tables, gene_sets
        )
        print(f"  canonicalized graph: {canonical_graph.vcount()} vertices, {canonical_graph.ecount()} edges")

        for target_variant, path in TARGET_EDGE_FILES.items():
            print(f"  Target variant: {target_variant} ({N_RANDOM_TARGET_DRAWS} random draws)...")
            target_symbols = load_target_gene_symbols(path)
            target_vertices = resolve_target_symbols_to_graph_vertices(
                target_symbols, tables, canonical_vertex_by_hgnc_id
            )

            gene_results, gene_set_results, meta = compute_significance_for_variant(
                canonical_graph, gene_resolution, gene_sets, target_vertices
            )
            _apply_bh_fdr(gene_results)
            _apply_bh_fdr(gene_set_results)

            for name, r in sorted(gene_set_results.items()):
                print(f"    {name}: observed_median={r.observed_median_distance} "
                      f"p={r.p_value:.4f} q={r.q_value_bh_fdr:.4f}")

            n_sig_gene_q05 = sum(1 for r in gene_results.values() if r.q_value_bh_fdr < 0.05)
            print(f"    per-gene: {meta['n_genes_tested']} tested "
                  f"({meta['n_genes_excluded_already_direct_target']} excluded as already-direct-target, "
                  f"{meta['n_genes_excluded_unreachable']} excluded as unreachable), "
                  f"{n_sig_gene_q05} at q<0.05")

            combo_key = f"{graph_variant}__{target_variant}"
            output_by_combo[combo_key] = {
                "graph_variant": graph_variant,
                "target_variant": target_variant,
                "n_draws": N_RANDOM_TARGET_DRAWS,
                "resolution_floor": 1.0 / (N_RANDOM_TARGET_DRAWS + 1),
                "n_targets_total": len(target_symbols),
                "n_targets_placed_in_graph": len(target_vertices),
                "gene_testing_meta": meta,
                "gene_set_results": {k: asdict(v) for k, v in gene_set_results.items()},
                "gene_results": {k: asdict(v) for k, v in gene_results.items()},
            }

    output = {
        "note": (
            "Step 6 of the underserved-region scan: empirical significance "
            "of observed gene-to-nearest-target hop distance against a "
            "degree-matched randomized target-set null (see module "
            "docstring for the exact binning and null-construction "
            "method). p = (1 + count_at_least_as_close) / (n_draws + 1); "
            "q is Benjamini-Hochberg FDR, corrected within each "
            "(graph_variant, target_variant) family separately - never "
            "pooled across approved/investigational, primary/multi-protein, "
            "or physical-only/all-interaction."
        ),
        "n_random_target_draws": N_RANDOM_TARGET_DRAWS,
        "null_seed": NULL_SEED,
        "results_by_combination": output_by_combo,
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "stage4_proximity_significance_audit.json"
    out_path.write_text(json.dumps(output, indent=2, sort_keys=True))
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
