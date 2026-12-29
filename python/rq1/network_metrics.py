"""RQ1 - network metrics, kept separate instead of collapsed into one "degree".

rq1.analysis reports each target's "Degree" in the combined drug+PPI graph.
But a protein tested against by thousands of compounds gets a huge combined
degree even with zero real protein-protein interactions among the other drug
targets (KDR is exactly this case - see rq1/README.md) - which says nothing
about whether it's actually central in the PPI network. This produces one
table with all four quantities kept apart, for every target protein:

- N_Compounds: distinct drugs tested against this target. A property of the
  dataset's assay coverage, not the protein's biology.
- PPI_Degree / PPI_Betweenness: centrality in the full human PPI network
  (~21,000 proteins) - independent of the drug data entirely.
- Combined_Degree: degree in the combined drug+PPI graph that rq1.analysis
  reports - included for comparison, since it's dominated by N_Compounds
  whenever PPI_Degree is small.

Answers: are proteins with many compounds also biologically central in the
PPI network, or is that just assumed?

Usage (from the python/ directory) - betweenness on the full human PPI
network is the expensive part; expect this to take several minutes:

    .venv/bin/python -m rq1.network_metrics
"""
from __future__ import annotations

import argparse
from pathlib import Path

import igraph as ig
import pandas as pd

from cancer_network.paths import DEFAULT_COMPOUND_TARGET_PATH, DEFAULT_MAPPING_PATH
from cancer_network.ppi import DEFAULT_PPI_PATH, build_full_ppi_graph, load_human_ppi
from rq1.analysis import load_graph


def network_metrics(
    target_proteins: set[str],
    drug_target_edges: pd.DataFrame,
    combined_graph: ig.Graph,
    full_ppi_graph: ig.Graph,
) -> pd.DataFrame:
    n_compounds = drug_target_edges.groupby("to")["from"].nunique()
    combined_degree = dict(zip(combined_graph.vs["name"], combined_graph.degree()))

    full_degree = full_ppi_graph.degree()
    full_betweenness = full_ppi_graph.betweenness()
    name_to_idx = {name: i for i, name in enumerate(full_ppi_graph.vs["name"])}

    rows = []
    for protein in sorted(target_proteins):
        idx = name_to_idx.get(protein)
        rows.append(
            {
                "Protein": protein,
                "N_Compounds": int(n_compounds.get(protein, 0)),
                "PPI_Degree": int(full_degree[idx]) if idx is not None else 0,
                "PPI_Betweenness": float(full_betweenness[idx]) if idx is not None else 0.0,
                "Combined_Degree": int(combined_degree[protein]),
            }
        )
    return pd.DataFrame(rows).sort_values("Combined_Degree", ascending=False).reset_index(drop=True)


def run(input_csv: Path, mapping_csv: Path, ppi_path: Path, output_dir: Path) -> pd.DataFrame:
    g, drug_target_edges, _ppi_edges, _merged = load_graph(input_csv, mapping_csv, ppi_path)
    target_proteins = set(drug_target_edges["to"])

    full_ppi = load_human_ppi(ppi_path)
    full_graph = build_full_ppi_graph(full_ppi)

    metrics = network_metrics(target_proteins, drug_target_edges, g, full_graph)

    output_dir.mkdir(parents=True, exist_ok=True)
    metrics.to_csv(output_dir / "network_metrics.csv", index=False)
    return metrics


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--input", type=Path, default=DEFAULT_COMPOUND_TARGET_PATH)
    p.add_argument("--mapping", type=Path, default=DEFAULT_MAPPING_PATH)
    p.add_argument("--ppi", type=Path, default=DEFAULT_PPI_PATH)
    p.add_argument("--output", type=Path, default=Path("rq1/results"))
    args = p.parse_args()
    print(run(args.input, args.mapping, args.ppi, args.output))
