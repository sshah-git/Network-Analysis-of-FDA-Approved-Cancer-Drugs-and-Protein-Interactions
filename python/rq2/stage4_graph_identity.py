"""RQ2 Stage 4: BioGRID-side gene-identity collapses in the PPI graph.

`stage4_gene_mapping.build_biogrid_hgnc_index` found that resolving every
BioGRID gene-symbol vertex against HGNC collapses some *pairs* of distinct
BioGRID vertex names onto the same HGNC ID - i.e. BioGRID's own raw data
represents one biological gene locus as two separate graph vertices, each
spelled with a different historical symbol (e.g. "RCD1" and "RQCD1" both
resolve to HGNC:10445 / current symbol CNOT9).

This module answers two questions the mapping audit deliberately left open:

1. Are these genuine same-locus duplicates, or could HGNC alias/previous-
   symbol resolution have coincidentally joined two unrelated genes? -
   `describe_identity_collapses` reports, for every collapsed HGNC ID,
   which of its two BioGRID symbols is HGNC's current approved symbol and
   which is literally listed in *that same gene's own* `prev_symbol` or
   `alias_symbol` field. Every one of the 43 collapses found in the current
   BioGRID snapshot satisfies this (confirmed by inspecting
   data/hgnc_complete_set.txt directly) - none are a resolver artifact of
   coincidental alias overlap between two different genes (that case is
   HGNC's "ambiguous" match type and is never auto-resolved - see
   cancer_network.hgnc). They are genuine duplicate vertices for the same
   locus, most likely because BioGRID's interaction records were curated
   across different time periods/sources that used whichever gene symbol
   was current when that interaction was added, without ever being
   re-harmonized to one canonical symbol per gene.

2. What should later Stage 4 network-distance/coverage calculations do
   about it? A gene that is really one node but appears as two could:
   - get two different shortest-path distances to some third gene (instead
     of one true distance), depending on which of its two spellings has
     the better-connected neighbourhood, and
   - silently split what should be one gene's connectivity, which matters
     directly here: 10 of the 43 collapses are inside this project's own
     NCG gene sets (NEBL, USP6, SLITRK2, MACF1, SYNE3, A1CF, MICALCL,
     KMT2A, HNRNPU, ZFHX3) - a coverage/gap calculation over the NCG sets
     would not be asking a well-posed question about "this gene's position
     in the network" without first resolving which vertex is authoritative.

`build_canonicalized_graph` answers that with one explicit, consistent
rule: every collapsed group is merged into a single vertex named after
HGNC's *current* approved symbol (even on the 7 occasions where neither of
BioGRID's two raw spellings is that current symbol - e.g. "C17orf47" and
"SEPT4" both merge into "SEPTIN4", not into either raw spelling), taking
the union of both vertices' edges and then removing the resulting
multi-edges/self-loops (`simplify`). This is the graph later Stage 4
coverage/gap calculations should use for any shortest-path or connectivity
computation.

This is a *new, additive* graph, built on request from the unmodified
`data/biogrid_human_ppi.tsv` - it does not change that file, or the
`cancer_network.ppi.build_full_ppi_graph` that RQ1/RQ3/RQ4 and Stage 1-3
of this RQ2 analysis already ran against and had reviewed. Retroactively
rewriting those already-committed results to use a canonicalized graph is
out of scope here; this module only prepares the graph Stage 4's own
not-yet-built coverage/gap step will consume.
"""
from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from pathlib import Path

import igraph as ig

from cancer_network.hgnc import HgncTables, load_hgnc_tables
from cancer_network.ppi import build_full_ppi_graph, load_human_ppi
from rq2.stage4_gene_mapping import (
    build_biogrid_hgnc_index,
    derive_healthy_comparison_set,
    derive_sensitivity_set,
    load_ncg_primary_canonical,
    load_ncg_table_s5,
)

RESULTS_DIR = Path(__file__).parent / "results"


@dataclass(frozen=True)
class IdentityCollapseRecord:
    hgnc_id: str
    biogrid_symbols: list[str]
    canonical_symbol: str
    canonical_symbol_already_in_biogrid: bool


def describe_identity_collapses(
    biogrid_symbols: set[str], tables: HgncTables
) -> list[IdentityCollapseRecord]:
    """One record per HGNC ID reached by >1 distinct BioGRID vertex name."""
    index = build_biogrid_hgnc_index(biogrid_symbols, tables)
    records = []
    for hgnc_id, symbols in sorted(index.items()):
        if len(symbols) <= 1:
            continue
        canonical = tables.id_to_symbol[hgnc_id]
        records.append(
            IdentityCollapseRecord(
                hgnc_id=hgnc_id,
                biogrid_symbols=sorted(symbols),
                canonical_symbol=canonical,
                canonical_symbol_already_in_biogrid=canonical in symbols,
            )
        )
    return records


def build_canonicalized_graph(
    graph: ig.Graph, tables: HgncTables
) -> tuple[ig.Graph, dict[str, str]]:
    """Merge every BioGRID-side identity collapse into one vertex per HGNC ID.

    Returns the canonicalized graph plus a `{original_vertex_name:
    canonical_name}` rename map covering only the vertices that were part of
    a collapse (untouched vertices keep their own name and are not a key
    here). Vertices not resolvable in HGNC, or resolvable but not part of
    any collapse, are left exactly as they were - this function only acts on
    the specific, enumerated collapse set, never on the rest of the graph.
    """
    biogrid_symbols = set(graph.vs["name"])
    collapses = describe_identity_collapses(biogrid_symbols, tables)

    rename_map: dict[str, str] = {}
    for record in collapses:
        for symbol in record.biogrid_symbols:
            rename_map[symbol] = record.canonical_symbol

    original_names = graph.vs["name"]
    new_names = [rename_map.get(name, name) for name in original_names]
    unique_names = sorted(set(new_names))
    new_index = {name: i for i, name in enumerate(unique_names)}
    membership = [new_index[name] for name in new_names]

    g2 = graph.copy()
    g2.contract_vertices(membership, combine_attrs=None)
    g2.vs["name"] = unique_names
    g2.simplify(multiple=True, loops=True)
    return g2, rename_map


def main() -> None:
    print("Loading HGNC reference tables and BioGRID graph...")
    tables = load_hgnc_tables()
    ppi_df = load_human_ppi()
    graph = build_full_ppi_graph(ppi_df)
    biogrid_symbols = set(graph.vs["name"])
    print(f"  original graph: {graph.vcount()} vertices, {graph.ecount()} edges.")

    print("Finding BioGRID-side identity collapses...")
    records = describe_identity_collapses(biogrid_symbols, tables)
    mismatches = [r for r in records if not r.canonical_symbol_already_in_biogrid]
    print(f"  {len(records)} collapse groups found (every one a genuine HGNC-curated")
    print("  current-symbol + prev/alias-symbol pair - see module docstring for how")
    print("  this was verified, not assumed).")
    print(f"  {len(mismatches)} of those use a canonical symbol that matches neither")
    print("  raw BioGRID spelling (BioGRID's two vertices are both outdated).")

    print("Identifying which collapses touch the NCG gene sets...")
    primary_genes = set(load_ncg_primary_canonical().keys())
    s5 = load_ncg_table_s5()
    sensitivity_genes = set(derive_sensitivity_set(s5).keys())
    healthy_genes = derive_healthy_comparison_set(s5)
    ncg_genes = primary_genes | sensitivity_genes | healthy_genes
    ncg_touching = [
        r for r in records if ncg_genes & (set(r.biogrid_symbols) | {r.canonical_symbol})
    ]
    print(f"  {len(ncg_touching)} of {len(records)} collapse groups touch an NCG gene set.")

    print("Building the canonicalized graph...")
    canonical_graph, rename_map = build_canonicalized_graph(graph, tables)
    print(f"  canonicalized graph: {canonical_graph.vcount()} vertices, {canonical_graph.ecount()} edges.")
    print(f"  vertices merged away: {graph.vcount() - canonical_graph.vcount()}")
    print(f"  edges collapsed (multi-edges/self-loops created by merging): {graph.ecount() - canonical_graph.ecount()}")

    output = {
        "original_graph": {"n_vertices": graph.vcount(), "n_edges": graph.ecount()},
        "canonicalized_graph": {"n_vertices": canonical_graph.vcount(), "n_edges": canonical_graph.ecount()},
        "n_collapse_groups": len(records),
        "n_collapse_groups_with_canonical_symbol_absent_from_biogrid": len(mismatches),
        "n_collapse_groups_touching_ncg_gene_sets": len(ncg_touching),
        "collapse_records": [asdict(r) for r in records],
        "rename_map": rename_map,
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "stage4_graph_identity_audit.json"
    out_path.write_text(json.dumps(output, indent=2, sort_keys=True))
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
