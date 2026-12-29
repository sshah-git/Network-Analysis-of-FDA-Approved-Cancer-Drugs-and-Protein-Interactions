"""RQ1 - network metrics, kept separate instead of collapsed into one "degree".

rq1.analysis reports each target's "Degree" in the combined drug+PPI graph.
But a protein tested against by thousands of compounds gets a huge combined
degree even with zero real protein-protein interactions among the other drug
targets (KDR is exactly this case - see rq1/README.md) - which says nothing
about whether it's actually central in the PPI network. This produces one
table with all four quantities kept apart, for every target protein:

- N_Compounds: distinct drugs tested against this target. A property of the
  dataset's assay coverage, not the protein's biology.
- PPI_Degree_All / PPI_Betweenness_All: centrality in the full human
  all-interaction BioGRID network (~21,000 proteins, every experimental
  system type BioGRID records - physical and genetic) - independent of the
  drug data entirely. This is *not* a conventional physical PPI network by
  itself; see PPI_Degree_Physical below.
- PPI_Degree_Physical / PPI_Betweenness_Physical: the same, computed on a
  physical-interactions-only BioGRID network - the closer match to what
  "PPI network" conventionally means, since BioGRID's "genetic" interactions
  (e.g. synthetic lethality) describe a functional relationship, not
  necessarily direct protein binding. Kept alongside (not instead of) the
  "All" numbers so hub rankings can be checked for robustness to this
  choice - see rq1/compare_interaction_types.py.
- PPI_Node_Present_All / PPI_Node_Present_Physical: whether the protein
  appears as a node in that PPI graph at all. A missing node (False) is a
  different situation from a node with zero recorded interactions (True,
  degree 0) - the former means BioGRID has no data on this protein at all,
  the latter means it does and found no partners.
- Combined_Degree: degree in the combined drug+PPI graph that rq1.analysis
  reports (built from the "All" PPI edges) - included for comparison, since
  it's dominated by N_Compounds whenever PPI_Degree_All is small.

Answers: are proteins with many compounds also biologically central in the
PPI network, or is that just assumed?

Usage (from the python/ directory) - betweenness on the full human PPI
network is the expensive part, and this now runs it twice (All + Physical);
expect this to take roughly twice as long as before:

    .venv/bin/python -m rq1.network_metrics
"""
from __future__ import annotations

import argparse
from pathlib import Path

import igraph as ig
import pandas as pd

from cancer_network.paths import DEFAULT_COMPOUND_TARGET_PATH, DEFAULT_MAPPING_PATH
from cancer_network.ppi import (
    DEFAULT_PHYSICAL_PPI_PATH,
    DEFAULT_PPI_PATH,
    build_full_ppi_graph,
    load_human_ppi,
)
from rq1.analysis import load_graph


def _centrality(proteins: list[str], graph: ig.Graph) -> dict[str, dict]:
    degree = graph.degree()
    betweenness = graph.betweenness()
    name_to_idx = {name: i for i, name in enumerate(graph.vs["name"])}
    result = {}
    for protein in proteins:
        idx = name_to_idx.get(protein)
        result[protein] = {
            "degree": int(degree[idx]) if idx is not None else 0,
            "betweenness": float(betweenness[idx]) if idx is not None else 0.0,
            "present": idx is not None,
        }
    return result


def network_metrics(
    target_proteins: set[str],
    drug_target_edges: pd.DataFrame,
    combined_graph: ig.Graph,
    full_ppi_graph: ig.Graph,
    physical_ppi_graph: ig.Graph,
) -> pd.DataFrame:
    proteins = sorted(target_proteins)
    n_compounds = drug_target_edges.groupby("to")["from"].nunique()
    combined_degree = dict(zip(combined_graph.vs["name"], combined_graph.degree()))

    all_centrality = _centrality(proteins, full_ppi_graph)
    physical_centrality = _centrality(proteins, physical_ppi_graph)

    rows = []
    for protein in proteins:
        a = all_centrality[protein]
        p = physical_centrality[protein]
        rows.append(
            {
                "Protein": protein,
                "N_Compounds": int(n_compounds.get(protein, 0)),
                "PPI_Degree_All": a["degree"],
                "PPI_Betweenness_All": a["betweenness"],
                "PPI_Node_Present_All": a["present"],
                "PPI_Degree_Physical": p["degree"],
                "PPI_Betweenness_Physical": p["betweenness"],
                "PPI_Node_Present_Physical": p["present"],
                "Combined_Degree": int(combined_degree[protein]),
            }
        )
    return pd.DataFrame(rows).sort_values("Combined_Degree", ascending=False).reset_index(drop=True)


def run(
    input_csv: Path,
    mapping_csv: Path,
    ppi_path: Path,
    physical_ppi_path: Path,
    output_dir: Path,
) -> pd.DataFrame:
    g, drug_target_edges, _ppi_edges, _merged = load_graph(input_csv, mapping_csv, ppi_path)
    target_proteins = set(drug_target_edges["to"])

    full_graph = build_full_ppi_graph(load_human_ppi(ppi_path))
    physical_graph = build_full_ppi_graph(load_human_ppi(physical_ppi_path))

    metrics = network_metrics(target_proteins, drug_target_edges, g, full_graph, physical_graph)

    output_dir.mkdir(parents=True, exist_ok=True)
    metrics.to_csv(output_dir / "network_metrics.csv", index=False)
    return metrics


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--input", type=Path, default=DEFAULT_COMPOUND_TARGET_PATH)
    p.add_argument("--mapping", type=Path, default=DEFAULT_MAPPING_PATH)
    p.add_argument("--ppi", type=Path, default=DEFAULT_PPI_PATH)
    p.add_argument("--physical-ppi", type=Path, default=DEFAULT_PHYSICAL_PPI_PATH)
    p.add_argument("--output", type=Path, default=Path("rq1/results"))
    args = p.parse_args()
    print(run(args.input, args.mapping, args.ppi, args.physical_ppi, args.output))
