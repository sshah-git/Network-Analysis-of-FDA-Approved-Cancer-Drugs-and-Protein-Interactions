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
   normal-approximation p-value.

2. **Do target-disjoint drug pairs (no literal shared target - invisible to
   Stage 2's projection entirely) sit closer together in the real human PPI
   network than chance would predict?** This is "Approach B": instead of
   asking whether two drugs hit the EXACT SAME protein, it asks whether their
   DIFFERENT targets sit near each other in the interactome. Uses the
   "closest distance" metric d_c(A,B) from Guney, Menche, Vidal & Barabasi
   (2016, Nat Commun 7:10331): the mean, over every target protein in each
   drug's set, of its shortest-path distance to the nearest target protein
   in the other drug's set. Significance is assessed the same way as (1): a
   degree-preserving double-edge-swap rewiring of the real human PPI network
   (cancer_network.ppi, BioGRID, gene-symbol-keyed) generates a null
   distribution of d_c for every pair at once (see
   _closest_distance_all_pairs's vectorization note for how this stays
   tractable even for the ~500k investigational target-disjoint pairs),
   giving each pair a z-score and normal-approximation p-value; Benjamini-
   Hochberg FDR correction (scipy.stats.false_discovery_control) is applied
   across every target-disjoint pair actually tested in a variant, since
   "do SOME of these hundreds of thousands of pairs look close" is exactly
   the kind of mass-testing problem FDR exists for.

Null-model choice, and why it's NOT gene-identity resampling: Guney et al.
(2016) build their null by replacing each protein in a set with a random
OTHER protein from the same degree bin, keeping the network itself fixed.
That is combinatorially impractical to do per-PAIR here (500k+ pairs would
each need their own few-hundred-draw reference calibration). Rewiring the
NETWORK topology instead (keeping every real drug's real target genes fixed,
randomizing which protein pairs are adjacent in the PPI graph) preserves
every gene's degree EXACTLY (not just degree-bin-matched) and lets one batch
of rewired-network draws answer the null question for every pair
SIMULTANEOUSLY (one gene-gene distance matrix per draw, reused for every
pair via the vectorized closest-distance computation) - this is the only
reason the analysis is tractable at this scale, and it is a different
(though related, and equally standard in the network-medicine literature -
e.g. Menche et al. 2015 use network rewiring as one of their null variants)
null-model framing than Guney's gene-identity resampling. It answers "is
this closer than expected given a random network with the same degree
sequence", not "...given random gene sets with the same degree profile" -
documented here so the distinction isn't lost.

Approach A (Stage 2) and Approach B (this module) are complementary, not
competing: a drug pair can be in different Stage-2 communities while still
testing significantly close here (their literal targets don't overlap, but
sit near each other in the interactome) - that is itself an interesting,
reportable finding, not a contradiction.

Run: `.venv/bin/python -m rq2.stage3_network_proximity`
Writes rq2/results/stage3_audit.json (aggregate stats - counts tested/
significant, mean/median z-score - per variant) and
rq2/results/stage3_proximity_top_pairs_<variant>.csv (only the top
TOP_PAIRS_PER_VARIANT=25 most significant pairs per variant, not the full
several-hundred-thousand-pair table - the largest variant here has ~718k
target-disjoint pairs, and a full pairwise table that size per variant
would bloat the repository for no interpretive benefit over the aggregate
stats plus a curated top-N list, consistent with Stage 2's "top 10 largest
communities" exhibit rather than a full community-membership dump for
every reader-facing table).
"""
from __future__ import annotations

import csv
import json
import random
from collections import defaultdict
from pathlib import Path

import igraph as ig
import numpy as np
from scipy.stats import false_discovery_control, norm

from cancer_network.communities import detect_leiden, detect_louvain, project_drug_drug_graph
from cancer_network.ppi import build_full_ppi_graph, load_human_ppi
from rq2.stage2_shared_target import RESULTS_DIR, SEEDS, build_variants

N_MODULARITY_NULL_DRAWS = 1000
# PPI-level rewiring + full gene-gene BFS costs ~3-6s/draw depending on the
# variant's target-gene universe size; 30 draws already showed a stable
# mean/median z-score in a smoke test (mean dropped from the 5-draw test's
# 24983, an artifact of estimating variance from too few samples, to 0.08,
# in line with the already-stable median of 0.18) - 50 is a documented
# compute-budget choice above that floor, not a claim of asymptotic
# precision (the same "convenience sample, not exhaustive" caveat Stage 2
# makes about its 5 community-detection seeds).
N_PROXIMITY_NULL_DRAWS = 50
NULL_SEED = 0
TOP_PAIRS_PER_VARIANT = 25


def _target_sets(drug_gene_pairs: list[tuple[str, str]]) -> dict[str, set[str]]:
    sets: dict[str, set[str]] = defaultdict(set)
    for drug, gene in drug_gene_pairs:
        sets[drug].add(gene)
    return dict(sets)


def _modularity_null(g: ig.Graph, n_draws: int, seed: int) -> dict:
    """Degree-preserving null distribution for this exact drug-drug
    projection graph's modularity. Rewiring (igraph's double-edge-swap)
    clears edge attributes - that is why the weight multiset is explicitly
    reassigned (shuffled, not regenerated) onto the rewired edge set
    afterwards, preserving the real shared-target-count distribution without
    pretending any specific rewired edge's weight is meaningful."""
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
        g2 = g.copy()
        g2.rewire(n=g2.ecount(), allowed_edge_types="simple")
        g2.es["weight"] = rng.permutation(real_weights).tolist()
        random.seed(i)
        leiden_null[i] = g2.modularity(
            g2.community_leiden(objective_function="modularity", weights="weight", n_iterations=2).membership,
            weights="weight",
        )
        random.seed(i)
        louvain_null[i] = g2.modularity(g2.community_multilevel(weights="weight").membership, weights="weight")

    def _summary(observed: float, null_values: np.ndarray) -> dict:
        mean = float(null_values.mean())
        sd = float(null_values.std(ddof=1))
        if sd == 0:
            return {"mean": mean, "sd": sd, "z": None, "p_value_normal_approx": None}
        z = (observed - mean) / sd
        # One-sided: is the observed modularity MORE than a degree-preserving
        # random graph would typically show.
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


def _proximity_analysis(
    variant_name: str,
    drug_gene_pairs: list[tuple[str, str]],
    molecule_names: dict[str, str | None],
    ppi_graph: ig.Graph,
    n_draws: int,
    seed: int,
) -> dict:
    drug_genes = _target_sets(drug_gene_pairs)
    drug_order = sorted(drug_genes.keys())
    n_drugs = len(drug_order)

    all_genes = sorted({gn for genes in drug_genes.values() for gn in genes})
    ppi_node_set = set(ppi_graph.vs["name"])
    genes_in_ppi = [gn for gn in all_genes if gn in ppi_node_set]
    genes_dropped = [gn for gn in all_genes if gn not in ppi_node_set]
    gene_index = {gn: i for i, gn in enumerate(genes_in_ppi)}

    D_real = np.array(ppi_graph.distances(source=genes_in_ppi, target=genes_in_ppi))
    n_disconnected_gene_pairs = int(np.isinf(D_real).sum())  # diagonal is always 0, never inf

    dc_real, shared, sizes = _closest_distance_all_pairs(D_real, gene_index, drug_genes, drug_order)
    n_drugs_excluded_no_ppi_genes = int((sizes == 0).sum())

    sum_null = np.zeros_like(dc_real)
    sumsq_null = np.zeros_like(dc_real)
    rng_state = np.random.default_rng(seed)
    for i in range(n_draws):
        g2 = ppi_graph.copy()
        g2.rewire(n=g2.ecount(), allowed_edge_types="simple")
        D_null = np.array(g2.distances(source=genes_in_ppi, target=genes_in_ppi))
        dc_null, _, _ = _closest_distance_all_pairs(D_null, gene_index, drug_genes, drug_order)
        sum_null += np.nan_to_num(dc_null, nan=0.0, posinf=0.0)
        sumsq_null += np.nan_to_num(dc_null, nan=0.0, posinf=0.0) ** 2

    mean_null = sum_null / n_draws
    var_null = np.clip(sumsq_null / n_draws - mean_null**2, 0, None) * (n_draws / (n_draws - 1))
    sd_null = np.sqrt(var_null)

    with np.errstate(divide="ignore", invalid="ignore"):
        z = (dc_real - mean_null) / sd_null
    # One-sided: is the real distance SMALLER (closer) than the null predicts.
    p_value = norm.cdf(z)

    iu = np.triu_indices(n_drugs, k=1)
    valid = (
        (shared[iu] == 0)
        & (sizes[iu[0]] > 0) & (sizes[iu[1]] > 0)
        & np.isfinite(dc_real[iu]) & (sd_null[iu] > 0) & np.isfinite(z[iu])
    )
    rows_i, rows_j = iu[0][valid], iu[1][valid]
    pair_z = z[rows_i, rows_j]
    pair_p = p_value[rows_i, rows_j]
    pair_q = false_discovery_control(pair_p) if pair_p.size else np.array([])

    order = np.argsort(pair_p)
    top_rows = []
    for rank in order[:TOP_PAIRS_PER_VARIANT]:
        a, b = drug_order[rows_i[rank]], drug_order[rows_j[rank]]
        top_rows.append(
            {
                "molecule_a_id": a, "molecule_a_name": molecule_names.get(a),
                "molecule_b_id": b, "molecule_b_name": molecule_names.get(b),
                "closest_distance_dc": round(float(dc_real[rows_i[rank], rows_j[rank]]), 4),
                "null_mean_dc": round(float(mean_null[rows_i[rank], rows_j[rank]]), 4),
                "z_score": round(float(pair_z[rank]), 4),
                "p_value_normal_approx": float(pair_p[rank]),
                "q_value_bh_fdr": float(pair_q[rank]) if pair_q.size else None,
            }
        )

    return {
        "n_drugs": n_drugs,
        "n_distinct_target_genes": len(all_genes),
        "n_target_genes_in_ppi": len(genes_in_ppi),
        "n_target_genes_dropped_not_in_ppi": len(genes_dropped),
        "n_drugs_excluded_no_ppi_mapped_targets": n_drugs_excluded_no_ppi_genes,
        "n_disconnected_gene_pairs_in_real_ppi": n_disconnected_gene_pairs,
        "n_draws": n_draws,
        "n_target_disjoint_pairs_tested": int(valid.sum()),
        "n_significant_q_lt_0.05": int((pair_q < 0.05).sum()) if pair_q.size else 0,
        "n_significant_q_lt_0.10": int((pair_q < 0.10).sum()) if pair_q.size else 0,
        "mean_z_score": float(pair_z.mean()) if pair_z.size else None,
        "median_z_score": float(np.median(pair_z)) if pair_z.size else None,
        "top_pairs": top_rows,
    }


def _write_csv(rows: list[dict], path: Path, fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    variants, dominance_by_parent_per_variant, molecule_names, _, _, _ = build_variants()

    ppi_df = load_human_ppi()
    ppi_graph = build_full_ppi_graph(ppi_df)
    print(f"Loaded PPI graph: {ppi_graph.vcount()} proteins, {ppi_graph.ecount()} edges.")

    audit: dict = {
        "caveat": (
            "This stage tests two things Stage 2 explicitly left open: (1) whether Stage 2's "
            "modularity is more than a degree-preserving random graph would show, and (2) "
            "whether target-disjoint drug pairs (invisible to Stage 2's shared-target "
            "projection) sit closer together in the real PPI network than a degree-preserving "
            "random network would predict. The null model rewires NETWORK topology (keeping "
            "every real drug's real target genes fixed), not gene identity - see the module "
            "docstring for why, and for what this choice does and doesn't test. All p-values "
            "here are normal-approximation z-score p-values (mean/SD estimated from a finite "
            "number of null draws), not exact permutation p-values - documented, not hidden."
        ),
        "n_modularity_null_draws": N_MODULARITY_NULL_DRAWS,
        "n_proximity_null_draws": N_PROXIMITY_NULL_DRAWS,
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

        print(f"Proximity null model ({N_PROXIMITY_NULL_DRAWS} draws, PPI rewiring)...")
        proximity_result = _proximity_analysis(
            variant_name, pairs, molecule_names, ppi_graph, N_PROXIMITY_NULL_DRAWS, NULL_SEED
        )
        print(
            f"  {proximity_result['n_target_disjoint_pairs_tested']} target-disjoint pairs tested; "
            f"{proximity_result['n_significant_q_lt_0.05']} significant at q<0.05."
        )

        _write_csv(
            proximity_result.pop("top_pairs"),
            RESULTS_DIR / f"stage3_proximity_top_pairs_{variant_name}.csv",
            [
                "molecule_a_id", "molecule_a_name", "molecule_b_id", "molecule_b_name",
                "closest_distance_dc", "null_mean_dc", "z_score", "p_value_normal_approx", "q_value_bh_fdr",
            ],
        )

        audit["variants"][variant_name] = {
            "modularity_significance": modularity_result,
            "network_proximity": proximity_result,
        }

    audit_path = RESULTS_DIR / "stage3_audit.json"
    audit_path.write_text(json.dumps(audit, indent=2))
    print(f"\nWrote {audit_path} and stage3_proximity_top_pairs_<variant>.csv files to {RESULTS_DIR}")


if __name__ == "__main__":
    main()
