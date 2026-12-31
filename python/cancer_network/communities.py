"""Shared-target drug-drug projection and community detection utilities for
RQ2 Stage 2 ("Approach A" in the approved RQ2 plan).

Scope: this module only builds the drug-drug projection and runs community
detection on it. It makes NO claim about what a shared community means
biologically - see rq2/README.md's Stage 2 section for why community
co-membership here is evidence of shared-target similarity only, not of
proximity, shared mechanism, synergy, or clinical equivalence (that
distinction is Approach B / Stage 3's job, not this module's).
"""
from __future__ import annotations

import random
from collections import defaultdict

import igraph as ig

# python-igraph's community_leiden (and community_multilevel's tie-breaking)
# draw from Python's own `random` module once this is set, so a `random.seed`
# call before each run makes results reproducible - confirmed directly: without
# this, repeated community_leiden calls on an identical graph give different
# partitions every time.
ig.set_random_number_generator(random)


def build_drug_gene_pairs(edge_rows: list[dict]) -> list[tuple[str, str]]:
    """Deduplicated (molecule_chembl_id, gene_symbol) pairs from one or more
    edge-table row lists (e.g. single-protein + multi-protein combined for a
    sensitivity variant)."""
    return sorted({(r["molecule_chembl_id"], r["gene_symbol"]) for r in edge_rows})


def project_drug_drug_graph(drug_gene_pairs: list[tuple[str, str]]) -> ig.Graph:
    """Weighted drug-drug graph: edge weight = number of shared gene targets.

    Built via an inverted gene->drugs index (only drugs sharing >=1 gene are
    ever compared), not a blind O(n^2) pairwise scan.

    Drugs that share no target with any other drug in this population are
    kept as zero-degree vertices, not dropped - igraph's community-detection
    functions treat them as singleton communities automatically, and the
    isolate count is exactly the kind of thing refinement #5 (preserve
    negative/sensitivity findings) says to report rather than quietly drop.
    """
    genes_by_drug: dict[str, set[str]] = defaultdict(set)
    drugs_by_gene: dict[str, set[str]] = defaultdict(set)
    for drug, gene in drug_gene_pairs:
        genes_by_drug[drug].add(gene)
        drugs_by_gene[gene].add(drug)

    drugs = sorted(genes_by_drug)
    index = {d: i for i, d in enumerate(drugs)}

    shared_counts: dict[tuple[str, str], int] = defaultdict(int)
    for gene_drugs in drugs_by_gene.values():
        ordered = sorted(gene_drugs)
        for i, drug_a in enumerate(ordered):
            for drug_b in ordered[i + 1 :]:
                shared_counts[(drug_a, drug_b)] += 1

    edges = [(index[a], index[b]) for a, b in shared_counts]
    weights = list(shared_counts.values())

    g = ig.Graph(n=len(drugs), edges=edges)
    g.vs["name"] = drugs
    g.es["weight"] = weights
    return g


def isolate_count(g: ig.Graph) -> int:
    """Number of vertices with degree 0 (drugs sharing no target with any
    other drug in this population's projection)."""
    return sum(1 for d in g.degree() if d == 0)


def detect_louvain(g: ig.Graph, seed: int) -> ig.VertexClustering:
    random.seed(seed)
    return g.community_multilevel(weights="weight")


def detect_leiden(
    g: ig.Graph, seed: int, objective_function: str = "modularity", resolution: float = 1.0
) -> ig.VertexClustering:
    random.seed(seed)
    return g.community_leiden(
        objective_function=objective_function, weights="weight", resolution=resolution, n_iterations=2
    )


def summarize_communities(
    g: ig.Graph,
    membership: list[int],
    drug_gene_pairs: list[tuple[str, str]],
    molecule_names: dict[str, str | None],
) -> dict:
    """Per-community size distribution and, for every non-singleton
    community, which gene(s) its members share WITHIN that community - not
    just "80 communities" with no further detail. A gene only counts as a
    within-community shared target if >=2 drugs in that SAME community share
    it (a gene one drug in the community happens to also hit, with no other
    member sharing it, doesn't count).

    IMPORTANT - what this is NOT: a within-community shared target is not
    claimed to be the complete explanation for why the community-detection
    algorithm grouped every member together. Modularity optimization can
    group a drug into a community via its aggregate similarity to the whole
    community, not necessarily via any single reported gene, and a drug can
    belong to a community through a path of several different shared targets
    with different members. This reports what IS shared within the
    community, not a causal account of the algorithm's decision. It also
    does not itself claim biological significance for any community - it
    only answers "which protein(s) do these specific drugs have in common
    here", which is exactly the shared-target-overlap-only scope of Stage 2
    (see this module's docstring).
    """
    names = g.vs["name"]
    genes_by_drug: dict[str, set[str]] = defaultdict(set)
    for drug, gene in drug_gene_pairs:
        genes_by_drug[drug].add(gene)

    community_members: dict[int, list[str]] = defaultdict(list)
    for idx, comm_id in enumerate(membership):
        community_members[comm_id].append(names[idx])

    sizes = {comm_id: len(members) for comm_id, members in community_members.items()}
    size_distribution = {
        "singleton_1": sum(1 for s in sizes.values() if s == 1),
        "small_2_to_5": sum(1 for s in sizes.values() if 2 <= s <= 5),
        "medium_6_to_20": sum(1 for s in sizes.values() if 6 <= s <= 20),
        "large_over_20": sum(1 for s in sizes.values() if s > 20),
    }

    community_details = []
    for comm_id, members in community_members.items():
        if len(members) < 2:
            continue  # singletons have no shared-target story by definition
        gene_drug_counts: dict[str, int] = defaultdict(int)
        for drug in members:
            for gene in genes_by_drug[drug]:
                gene_drug_counts[gene] += 1
        shared_targets = sorted(
            ((gene, count) for gene, count in gene_drug_counts.items() if count >= 2),
            key=lambda kv: (-kv[1], kv[0]),
        )
        community_details.append(
            {
                "community_id": comm_id,
                "size": len(members),
                "members": sorted(members),
                "member_names": [molecule_names.get(m) for m in sorted(members)],
                "within_community_shared_targets": [
                    {"gene_symbol": gene, "n_drugs_sharing_it": count} for gene, count in shared_targets
                ],
            }
        )
    community_details.sort(key=lambda d: -d["size"])

    return {
        "n_communities": len(sizes),
        "size_distribution": size_distribution,
        "communities_size_2_or_more": community_details,
    }
