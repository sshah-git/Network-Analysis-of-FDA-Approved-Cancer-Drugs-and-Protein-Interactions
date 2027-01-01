"""RQ2 Stage 4: network proximity of NCG driver genes to drug targets.

Even when a cancer-driver gene is not directly targeted by any approved
drug (see stage4_therapeutic_coverage.py), it could still sit immediately
next to a heavily-drugged gene in the PPI network - or it could sit far
away, or in a different connected component entirely. This module answers
that question: for every NCG gene, what is the shortest-path hop distance
in the BioGRID-derived PPI graph to its *nearest* directly-targeted gene,
computed separately for the approved and investigational populations (never
combined), and for the primary/multi-protein-sensitivity target variants
(also never combined, for the same reason stage4_therapeutic_coverage never
combines them - a multi-protein "target" is a weaker claim).

This is steps 1-5 of the underserved-region scan as specified on review; step
6 (testing whether the observed proximity is closer than a degree-aware
randomized target set would produce by chance) is deliberately NOT
implemented here - it is the next step, once this descriptive pass is
reviewed. Nothing in this module should be read as a significance claim:
"gene X is 1 hop from a drug target" says nothing yet about whether that is
closer than chance would predict for a gene with X's degree.

**Graph**: the canonicalized graph from stage4_graph_identity.py (BioGRID's
same-locus duplicate vertex pairs already merged), not the raw,
uncanonicalized graphs Stage 1-3 use - using a raw graph here would
silently split some genes' true connectivity across two vertices, as
documented in stage4_graph_identity's module docstring.

**Physical-only as the primary network, all-interaction as a sensitivity
check** - per review: a question about whether a gene sits close to a
*physical* drug target should be asked primarily on the physical-only PPI
(`data/biogrid_human_ppi_physical.tsv`), not the all-interaction network
that also includes genetic interactions (synthetic lethality and other
functional relationships that don't imply direct or indirect physical
contact). Both are canonicalized and run through the identical pipeline
below - `GRAPH_VARIANTS` lists `physical_only` first, and every result
record carries its own `graph_variant` field so the two are never
conflated into one number. The two canonicalized graphs are not identical
in vertex count or even connectivity: physical-only is smaller (20,867 vs
21,416 vertices - some genes have only genetic-interaction BioGRID records
and so have no physical-only vertex at all) and has 2 connected components
rather than 1 (confirmed directly) - the `unreachable_different_component`
bucket below is therefore expected to be non-trivial for physical-only in
a way it isn't for all-interaction.

**Distance computation**: a single BFS per target-variant from a virtual
"supersource" vertex connected to every target vertex in that variant,
rather than running a separate BFS from every individual target and taking
the minimum - this is O(V+E) regardless of how many targets there are
(hundreds, in the multi-protein variants), and is exact: vertex v's hop
distance to its nearest target is its supersource-BFS distance minus 1 (a
target vertex itself is distance 1 from the supersource, i.e. 0 from
itself).

**Two distinct "can't measure this" categories, never merged** (the
methodological point raised on review): a gene can fail to get a distance
for two structurally different reasons, and conflating them would be
wrong, not just imprecise:

- `absent_from_graph` - the gene has no vertex in the canonicalized graph at
  all (the same genes stage4_gene_mapping already reports as
  `resolved_but_absent_from_biogrid`). No distance is definable, not even
  "infinite" - there is nothing to measure from.
- `unreachable_different_component` - the gene IS a vertex in the graph,
  but no path exists from it to any target vertex in that variant's target
  set, because they sit in different connected components. This is a real,
  finite-information fact about graph topology, categorically different
  from "very far away" (which is still one connected trip away) or from
  "not in the graph" (which isn't a vertex at all). On the current BioGRID
  snapshot this bucket is empty for every variant checked - the
  canonicalized graph is a single connected component (21,416 vertices, one
  component, confirmed directly) - but the code computes and reports it
  explicitly rather than assuming it away, since that is a property of this
  specific graph snapshot, not a general guarantee.

A third category, `undetermined_identity` (ambiguous or unresolved in
HGNC), is carried over unchanged from the earlier Stage 4 modules - on the
current data this is empty for every NCG gene set.

Hop distances are bucketed into `direct` (0 - the gene is itself a drug
target), `one_hop`, `two_hop`, `three_hop`, and `four_plus_hop`, per the
review that set this up, plus the two "can't measure" categories above.
"""
from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path

import igraph as ig

from cancer_network.hgnc import HgncTables, load_hgnc_tables, resolve_symbols
from cancer_network.ppi import (
    DEFAULT_PHYSICAL_PPI_PATH,
    DEFAULT_PPI_PATH,
    build_full_ppi_graph,
    load_human_ppi,
)
from rq2.stage4_gene_mapping import build_biogrid_hgnc_index, build_ncg_gene_sets
from rq2.stage4_graph_identity import build_canonicalized_graph
from rq2.stage4_therapeutic_coverage import TARGET_EDGE_FILES, load_target_gene_symbols

RESULTS_DIR = Path(__file__).parent / "results"

# physical_only listed first: the primary analysis per review (a drug-target
# proximity question should be asked on physical PPI first); all_interaction
# is the sensitivity check, not a replacement.
GRAPH_VARIANTS = {
    "physical_only": DEFAULT_PHYSICAL_PPI_PATH,
    "all_interaction": DEFAULT_PPI_PATH,
}

HOP_BUCKET_ORDER = [
    "direct",
    "one_hop",
    "two_hop",
    "three_hop",
    "four_plus_hop",
    "unreachable_different_component",
    "absent_from_graph",
    "undetermined_identity",
]


def build_canonical_vertex_index(canonical_graph: ig.Graph, tables: HgncTables) -> dict[str, str]:
    """hgnc_id -> the single vertex name representing it in the
    canonicalized graph. Canonicalization already merges every BioGRID-side
    identity collapse into one vertex, so every HGNC ID reachable from the
    canonicalized graph's vertex set must map to exactly one vertex -
    asserted here, not assumed, as a direct check that canonicalization
    actually did its job."""
    index = build_biogrid_hgnc_index(set(canonical_graph.vs["name"]), tables)
    for hgnc_id, names in index.items():
        assert len(names) == 1, f"canonicalization left a residual collapse: {hgnc_id} -> {names}"
    return {hgnc_id: next(iter(names)) for hgnc_id, names in index.items()}


@dataclass(frozen=True)
class GeneGraphResolution:
    status: str  # "in_graph" | "undetermined_identity" | "absent_from_graph"
    vertex_name: str | None


def resolve_genes_to_graph_vertices(
    genes: set[str], tables: HgncTables, canonical_vertex_by_hgnc_id: dict[str, str]
) -> dict[str, GeneGraphResolution]:
    resolved = resolve_symbols(sorted(genes), tables)
    out: dict[str, GeneGraphResolution] = {}
    for gene in sorted(genes):
        r = resolved[gene]
        if r.match_type in ("ambiguous", "unresolved"):
            out[gene] = GeneGraphResolution("undetermined_identity", None)
            continue
        vertex_name = canonical_vertex_by_hgnc_id.get(r.hgnc_id)
        out[gene] = (
            GeneGraphResolution("in_graph", vertex_name)
            if vertex_name is not None
            else GeneGraphResolution("absent_from_graph", None)
        )
    return out


def resolve_target_symbols_to_graph_vertices(
    target_symbols: set[str], tables: HgncTables, canonical_vertex_by_hgnc_id: dict[str, str]
) -> set[str]:
    """Distinct canonicalized-graph vertex names reached by this target set.
    A target symbol that doesn't resolve in HGNC, or resolves but has no
    vertex in the graph (some multi-protein-complex targets aren't
    BioGRID-represented at all - see stage4_therapeutic_coverage), is
    silently excluded from the target *vertex* set here, but the caller
    reports how many targets this affected."""
    resolved = resolve_symbols(sorted(target_symbols), tables)
    vertices = set()
    for sym in target_symbols:
        r = resolved[sym]
        if r.match_type in ("ambiguous", "unresolved"):
            continue
        v = canonical_vertex_by_hgnc_id.get(r.hgnc_id)
        if v is not None:
            vertices.add(v)
    return vertices


def nearest_target_distance_by_vertex(
    graph: ig.Graph, target_vertex_names: set[str]
) -> dict[str, int | None]:
    """Hop distance from every vertex in `graph` to its nearest member of
    `target_vertex_names`, via one BFS from a virtual supersource vertex
    connected to every target. `None` means no path exists at all (a
    different connected component) - never silently treated as "very far"."""
    g2 = graph.copy()
    supersource_idx = g2.add_vertex(name="__proximity_supersource__").index
    name_to_idx = {v["name"]: v.index for v in g2.vs}
    target_indices = [name_to_idx[t] for t in target_vertex_names]
    g2.add_edges([(supersource_idx, idx) for idx in target_indices])

    raw = g2.distances(source=supersource_idx, target=None)[0]
    result: dict[str, int | None] = {}
    for v in g2.vs:
        if v.index == supersource_idx:
            continue
        d = raw[v.index]
        result[v["name"]] = (int(d) - 1) if math.isfinite(d) else None
    return result


def classify_hop_distance(distance: int | None) -> str:
    if distance is None:
        return "unreachable_different_component"
    if distance == 0:
        return "direct"
    if distance == 1:
        return "one_hop"
    if distance == 2:
        return "two_hop"
    if distance == 3:
        return "three_hop"
    return "four_plus_hop"


@dataclass(frozen=True)
class ProximityResult:
    gene_set_name: str
    graph_variant: str  # "physical_only" (primary) or "all_interaction" (sensitivity)
    target_variant: str
    n_genes_total: int
    n_targets_total: int  # distinct raw target gene symbols for this variant
    n_targets_placed_in_graph: int  # subset resolvable to a canonicalized-graph vertex
    hop_bucket_counts: dict[str, int]  # HOP_BUCKET_ORDER keys -> count, always present even if 0
    median_hop_distance: float | None  # over in_graph genes only; None if none are in_graph
    gene_distances: dict[str, int | None]  # gene -> hop distance, or None if not measurable
    gene_status: dict[str, str]  # gene -> hop_bucket classification (incl. the two "can't measure" ones)


def compute_proximity(
    gene_set_name: str,
    gene_set: set[str],
    gene_resolution: dict[str, GeneGraphResolution],
    graph_variant: str,
    target_variant: str,
    n_targets_total: int,
    n_targets_placed_in_graph: int,
    vertex_distance: dict[str, int | None],
) -> ProximityResult:
    hop_bucket_counts = {bucket: 0 for bucket in HOP_BUCKET_ORDER}
    gene_distances: dict[str, int | None] = {}
    gene_status: dict[str, str] = {}
    finite_distances: list[int] = []

    for gene in sorted(gene_set):
        res = gene_resolution[gene]
        if res.status == "undetermined_identity":
            hop_bucket_counts["undetermined_identity"] += 1
            gene_distances[gene] = None
            gene_status[gene] = "undetermined_identity"
            continue
        if res.status == "absent_from_graph":
            hop_bucket_counts["absent_from_graph"] += 1
            gene_distances[gene] = None
            gene_status[gene] = "absent_from_graph"
            continue

        distance = vertex_distance[res.vertex_name]
        bucket = classify_hop_distance(distance)
        hop_bucket_counts[bucket] += 1
        gene_distances[gene] = distance
        gene_status[gene] = bucket
        if distance is not None:
            finite_distances.append(distance)

    median_distance = None
    if finite_distances:
        finite_distances.sort()
        n = len(finite_distances)
        mid = n // 2
        median_distance = (
            float(finite_distances[mid])
            if n % 2 == 1
            else (finite_distances[mid - 1] + finite_distances[mid]) / 2.0
        )

    return ProximityResult(
        gene_set_name=gene_set_name,
        graph_variant=graph_variant,
        target_variant=target_variant,
        n_genes_total=len(gene_set),
        n_targets_total=n_targets_total,
        n_targets_placed_in_graph=n_targets_placed_in_graph,
        hop_bucket_counts=hop_bucket_counts,
        median_hop_distance=median_distance,
        gene_distances=gene_distances,
        gene_status=gene_status,
    )


def build_graph_and_gene_resolution(
    ppi_path: Path, tables: HgncTables, gene_sets: dict[str, set[str]]
) -> tuple[ig.Graph, dict[str, str], dict[str, GeneGraphResolution]]:
    """Shared setup reused by both this module's main() and
    stage4_proximity_significance.py: load, canonicalize, and resolve every
    NCG gene to a graph vertex for one PPI edge list (physical-only or
    all-interaction)."""
    ppi_df = load_human_ppi(ppi_path)
    original_graph = build_full_ppi_graph(ppi_df)
    canonical_graph, _ = build_canonicalized_graph(original_graph, tables)
    canonical_vertex_by_hgnc_id = build_canonical_vertex_index(canonical_graph, tables)
    all_genes: set[str] = set().union(*gene_sets.values())
    gene_resolution = resolve_genes_to_graph_vertices(all_genes, tables, canonical_vertex_by_hgnc_id)
    return canonical_graph, canonical_vertex_by_hgnc_id, gene_resolution


def main() -> None:
    print("Loading HGNC reference tables and NCG gene sets...")
    tables = load_hgnc_tables()
    gene_sets = build_ncg_gene_sets()

    results: list[ProximityResult] = []
    graph_stats: dict[str, dict] = {}

    for graph_variant, ppi_path in GRAPH_VARIANTS.items():
        print(f"\n=== Graph variant: {graph_variant} ===")
        canonical_graph, canonical_vertex_by_hgnc_id, gene_resolution = build_graph_and_gene_resolution(
            ppi_path, tables, gene_sets
        )
        n_components = len(canonical_graph.connected_components(mode="weak"))
        print(f"  canonicalized graph: {canonical_graph.vcount()} vertices, "
              f"{canonical_graph.ecount()} edges, {n_components} connected component(s)")
        graph_stats[graph_variant] = {
            "n_vertices": canonical_graph.vcount(),
            "n_edges": canonical_graph.ecount(),
            "n_connected_components": n_components,
        }

        n_in_graph = sum(1 for r in gene_resolution.values() if r.status == "in_graph")
        n_absent = sum(1 for r in gene_resolution.values() if r.status == "absent_from_graph")
        n_undetermined = sum(1 for r in gene_resolution.values() if r.status == "undetermined_identity")
        print(f"  NCG genes: {n_in_graph} in graph, {n_absent} absent from graph, "
              f"{n_undetermined} undetermined identity")

        for target_variant, path in TARGET_EDGE_FILES.items():
            print(f"  Target variant: {target_variant}")
            target_symbols = load_target_gene_symbols(path)
            target_vertices = resolve_target_symbols_to_graph_vertices(
                target_symbols, tables, canonical_vertex_by_hgnc_id
            )
            print(f"    {len(target_symbols)} distinct target gene symbols, "
                  f"{len(target_vertices)} placed in the canonicalized graph")

            vertex_distance = nearest_target_distance_by_vertex(canonical_graph, target_vertices)

            for gene_set_name, gene_set in gene_sets.items():
                result = compute_proximity(
                    gene_set_name,
                    gene_set,
                    gene_resolution,
                    graph_variant,
                    target_variant,
                    len(target_symbols),
                    len(target_vertices),
                    vertex_distance,
                )
                results.append(result)
                counts = result.hop_bucket_counts
                print(
                    f"    {gene_set_name}: direct={counts['direct']} one_hop={counts['one_hop']} "
                    f"two_hop={counts['two_hop']} three_hop={counts['three_hop']} "
                    f"four_plus_hop={counts['four_plus_hop']} "
                    f"unreachable={counts['unreachable_different_component']} "
                    f"absent_from_graph={counts['absent_from_graph']} "
                    f"undetermined={counts['undetermined_identity']} "
                    f"| median_hop={result.median_hop_distance}"
                )

    output = {
        "note": (
            "Steps 1-5 of the underserved-region scan only (descriptive hop "
            "distances to the nearest directly-targeted gene) - step 6, "
            "testing whether observed proximity is closer than a "
            "degree-aware randomized target set would produce by chance, "
            "is in stage4_proximity_significance.py, not here. See module "
            "docstring for the absent_from_graph vs "
            "unreachable_different_component distinction, and for why "
            "physical_only is the primary graph variant and all_interaction "
            "a sensitivity check."
        ),
        "canonical_graph_stats": graph_stats,
        "gene_set_sizes": {name: len(gs) for name, gs in gene_sets.items()},
        "results": [asdict(r) for r in results],
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "stage4_target_proximity_audit.json"
    out_path.write_text(json.dumps(output, indent=2, sort_keys=True))
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
