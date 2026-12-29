"""RQ1 - are the hub rankings robust to the BioGRID interaction-type definition?

BioGRID records two experimental system types: "physical" (direct protein
binding) and "genetic" (functional relationships, like synthetic lethality,
that don't necessarily mean two proteins touch). rq1.network_metrics computes
PPI_Degree/PPI_Betweenness twice per protein - once on the all-interaction
BioGRID network (every interaction type, "_All") and once on a
physical-interactions-only BioGRID network ("_Physical") - so this script
can check whether a protein's hub
status depends on which one you use, rather than assuming the two are
interchangeable. Correlations report rho, n, a p-value, and an approximate
95% confidence interval (cancer_network.stats.spearman_with_ci) rather than
a bare point estimate.

Usage (from the python/ directory):

    .venv/bin/python -m rq1.compare_interaction_types
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

from cancer_network.stats import spearman_with_ci

TOP_N = 10
COLOR_POINT = "#257de0"
COLOR_DIAGONAL = "#9c9c9c"
COLOR_INK = "#191919"
COLOR_SECONDARY_INK = "#666666"
COLOR_GRID = "#e7e7e7"


def degree_correlation(metrics: pd.DataFrame) -> dict:
    return {
        "degree_all_vs_physical": spearman_with_ci(metrics["PPI_Degree_All"], metrics["PPI_Degree_Physical"]),
        "betweenness_all_vs_physical": spearman_with_ci(
            metrics["PPI_Betweenness_All"], metrics["PPI_Betweenness_Physical"]
        ),
    }


def top_hub_overlap(metrics: pd.DataFrame, column_all: str, column_physical: str, top_n: int = TOP_N) -> dict:
    top_all = set(metrics.sort_values(column_all, ascending=False).head(top_n)["Protein"])
    top_physical = set(metrics.sort_values(column_physical, ascending=False).head(top_n)["Protein"])
    return {
        "top_all": sorted(top_all),
        "top_physical": sorted(top_physical),
        "in_both": sorted(top_all & top_physical),
        "only_all": sorted(top_all - top_physical),
        "only_physical": sorted(top_physical - top_all),
    }


def missing_nodes(metrics: pd.DataFrame) -> dict:
    """Proteins BioGRID has no data on at all, split by interaction-type network."""
    return {
        "missing_from_all": sorted(metrics.loc[~metrics["PPI_Node_Present_All"], "Protein"]),
        "missing_from_physical": sorted(metrics.loc[~metrics["PPI_Node_Present_Physical"], "Protein"]),
    }


def plot_degree_comparison(metrics: pd.DataFrame, output_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(7.5, 7))

    ax.scatter(
        metrics["PPI_Degree_All"],
        metrics["PPI_Degree_Physical"],
        s=70,
        color=COLOR_POINT,
        edgecolors="white",
        linewidths=0.5,
        zorder=2,
    )

    lo = max(1, min(metrics["PPI_Degree_All"].min(), metrics["PPI_Degree_Physical"].min()))
    hi = max(metrics["PPI_Degree_All"].max(), metrics["PPI_Degree_Physical"].max()) * 1.1
    ax.plot([lo, hi], [lo, hi], color=COLOR_DIAGONAL, linewidth=1, linestyle="--", zorder=1, label="All = Physical")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("PPI_Degree_All (every interaction type, log scale)", color=COLOR_SECONDARY_INK)
    ax.set_ylabel("PPI_Degree_Physical (physical only, log scale)", color=COLOR_SECONDARY_INK)
    ax.set_title("PPI degree: all interaction types vs. physical only", color=COLOR_INK, pad=14)
    ax.grid(True, which="both", color=COLOR_GRID, linewidth=0.6, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(colors=COLOR_SECONDARY_INK)
    ax.legend(loc="upper left", frameon=False, fontsize=9)

    fig.tight_layout()
    fig.savefig(output_path, dpi=150)
    plt.close(fig)


def run(metrics_csv: Path, output_dir: Path) -> dict:
    metrics = pd.read_csv(metrics_csv)

    correlations = degree_correlation(metrics)
    degree_overlap = top_hub_overlap(metrics, "PPI_Degree_All", "PPI_Degree_Physical")
    betweenness_overlap = top_hub_overlap(metrics, "PPI_Betweenness_All", "PPI_Betweenness_Physical")
    missing = missing_nodes(metrics)

    output_dir.mkdir(parents=True, exist_ok=True)
    plot_degree_comparison(metrics, output_dir / "interaction_type_comparison.png")

    summary = {
        "spearman_correlations": correlations,
        "top_ppi_degree_overlap": degree_overlap,
        "top_ppi_betweenness_overlap": betweenness_overlap,
        "missing_nodes": missing,
    }
    (output_dir / "interaction_type_comparison_summary.json").write_text(json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--metrics", type=Path, default=Path("rq1/results/network_metrics.csv"))
    p.add_argument("--output", type=Path, default=Path("rq1/results"))
    args = p.parse_args()
    print(json.dumps(run(args.metrics, args.output), indent=2))
