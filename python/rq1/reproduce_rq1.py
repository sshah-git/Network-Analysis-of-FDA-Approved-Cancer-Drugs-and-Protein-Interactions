"""RQ1 (hub centrality) and RQ4 (co-targeted proteins).

RQ1: Which proteins act as central hubs in the drug-target interaction network?
RQ4: Which proteins are co-targeted by multiple drugs?

See rq1/README.md for how this builds the graph and maps identifiers.

Usage (from the python/ directory):

    .venv/bin/python -m rq1.reproduce_rq1
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import igraph as ig
import pandas as pd

from cancer_network.data import load_compound_target, load_target_mapping, map_to_gene_symbols
from cancer_network.paths import DEFAULT_COMPOUND_TARGET_PATH, DEFAULT_MAPPING_PATH
from cancer_network.ppi import DEFAULT_PPI_PATH, load_human_ppi, restrict_to_targets

TOP_N_HUBS = 10


def build_graph(drug_target_edges: pd.DataFrame, ppi_edges: pd.DataFrame) -> ig.Graph:
    """Combine drug-target and protein-protein edges into one graph.

    drug_target_edges: columns "from" (ChEMBL_ID), "to" (gene_symbol)
    ppi_edges: columns "from", "to" (gene_symbol, gene_symbol)
    """
    drug_nodes = set(drug_target_edges["from"])
    protein_nodes = set(drug_target_edges["to"]) | set(ppi_edges["from"]) | set(ppi_edges["to"])

    g = ig.Graph()
    g.add_vertices(sorted(drug_nodes) + sorted(protein_nodes))
    g.vs["type"] = ["drug"] * len(drug_nodes) + ["protein"] * len(protein_nodes)

    all_edges = list(zip(drug_target_edges["from"], drug_target_edges["to"])) + list(
        zip(ppi_edges["from"], ppi_edges["to"])
    )
    g.add_edges(all_edges)
    g.simplify(multiple=True, loops=True)
    return g


def top_hubs(g: ig.Graph, top_n: int = TOP_N_HUBS) -> pd.DataFrame:
    centrality = pd.DataFrame(
        {
            "Protein": g.vs["name"],
            "Degree": g.degree(),
            "Betweenness": g.betweenness(),
            "Type": g.vs["type"],
        }
    )
    proteins = centrality[centrality["Type"] == "protein"]
    return proteins.sort_values("Degree", ascending=False).head(top_n).reset_index(drop=True)


def co_targeted(drug_target_edges: pd.DataFrame) -> pd.DataFrame:
    counts = (
        drug_target_edges.groupby("to")["from"]
        .nunique()
        .rename("Num_Drugs")
        .reset_index()
        .rename(columns={"to": "Protein"})
    )
    return counts[counts["Num_Drugs"] > 1].sort_values("Num_Drugs", ascending=False).reset_index(drop=True)


def load_graph(
    input_csv: Path, mapping_csv: Path, ppi_path: Path
) -> tuple[ig.Graph, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Load the data and build the combined drug-target + PPI graph.

    Returns (graph, drug_target_edges, ppi_edges, merged_compound_target) so
    callers (the CLI below, and rq1.visualize) can reuse the same build
    without re-deriving it.
    """
    compound_target = load_compound_target(input_csv)
    mapping = load_target_mapping(mapping_csv)
    merged = map_to_gene_symbols(compound_target, mapping)

    drug_target_edges = (
        merged.dropna(subset=["gene_symbol"])[["ChEMBL_ID", "gene_symbol"]]
        .drop_duplicates()
        .rename(columns={"ChEMBL_ID": "from", "gene_symbol": "to"})
    )
    target_proteins = set(drug_target_edges["to"])

    ppi = load_human_ppi(ppi_path)
    ppi_edges = restrict_to_targets(ppi, target_proteins)

    g = build_graph(drug_target_edges, ppi_edges)
    return g, drug_target_edges, ppi_edges, merged


def run(input_csv: Path, mapping_csv: Path, ppi_path: Path, output_dir: Path) -> dict:
    g, drug_target_edges, ppi_edges, merged = load_graph(input_csv, mapping_csv, ppi_path)
    hubs = top_hubs(g)
    co_targeted_df = co_targeted(drug_target_edges)

    output_dir.mkdir(parents=True, exist_ok=True)
    hubs.to_csv(output_dir / "top_hubs.csv", index=False)
    co_targeted_df.to_csv(output_dir / "co_targeted.csv", index=False)

    summary = {
        "n_drug_nodes": sum(1 for t in g.vs["type"] if t == "drug"),
        "n_protein_nodes": sum(1 for t in g.vs["type"] if t == "protein"),
        "n_drug_target_edges": len(drug_target_edges),
        "n_ppi_edges_among_targets": len(ppi_edges),
        "n_unmapped_targets_dropped": int(merged["gene_symbol"].isna().sum()),
    }
    (output_dir / "run_summary.json").write_text(json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--input", type=Path, default=DEFAULT_COMPOUND_TARGET_PATH)
    p.add_argument("--mapping", type=Path, default=DEFAULT_MAPPING_PATH)
    p.add_argument("--ppi", type=Path, default=DEFAULT_PPI_PATH)
    p.add_argument("--output", type=Path, default=Path("rq1/results"))
    args = p.parse_args()
    print(run(args.input, args.mapping, args.ppi, args.output))
