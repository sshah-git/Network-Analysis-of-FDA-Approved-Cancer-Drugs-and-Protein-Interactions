"""RQ1 - investigating the hub rankings in rq1/results/network_metrics.csv.

rq1.network_metrics keeps compound coverage (N_Compounds) separate from real
PPI centrality (PPI_Degree_All, PPI_Betweenness_All). This script asks the
follow-up questions that separation makes possible, using the "All
interaction types" PPI network (see rq1/compare_interaction_types.py for
whether these rankings hold up on the physical-interactions-only network):

- Which proteins have the highest PPI degree? Highest PPI betweenness?
- Do the most frequently targeted proteins (by N_Compounds) also rank highly
  on PPI centrality, or are those two largely independent?
- Are there proteins with relatively few compound associations but
  unusually high PPI centrality - i.e. undersampled by this drug dataset
  despite being biologically important hubs?

Correlation is Spearman rank correlation (pandas' .corr(method="spearman"),
no scipy dependency) since we care about rank agreement, not a linear
relationship between wildly different scales (compound counts in the
hundreds vs. betweenness in the millions).

Usage (from the python/ directory):

    .venv/bin/python -m rq1.investigate_hub_rankings
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

TOP_N = 10
COLOR_OTHER = "#257de0"
COLOR_UNDERSAMPLED = "#ec4647"
COLOR_INK = "#191919"
COLOR_SECONDARY_INK = "#666666"
COLOR_GRID = "#e7e7e7"


def top_by(metrics: pd.DataFrame, column: str, top_n: int = TOP_N) -> pd.DataFrame:
    return metrics.sort_values(column, ascending=False).head(top_n)[["Protein", column]].reset_index(drop=True)


def rank_correlations(metrics: pd.DataFrame) -> dict:
    corr = metrics[["N_Compounds", "PPI_Degree_All", "PPI_Betweenness_All"]].corr(method="spearman")
    return {
        "n_compounds_vs_ppi_degree": corr.loc["N_Compounds", "PPI_Degree_All"],
        "n_compounds_vs_ppi_betweenness": corr.loc["N_Compounds", "PPI_Betweenness_All"],
    }


def undersampled_hubs(metrics: pd.DataFrame, top_n: int = TOP_N) -> pd.DataFrame:
    """Proteins ranked low on compound count but high on PPI centrality.

    N_Compounds_Rank 1 = most compounds; PPI_Degree_Rank 1 = highest degree.
    A protein far down the compound ranking but near the top of the degree
    ranking is tested by relatively few of this dataset's drugs despite being
    a real hub in the broader PPI network - "Divergence" is how many rank
    positions that gap spans.
    """
    ranked = metrics.copy()
    ranked["N_Compounds_Rank"] = ranked["N_Compounds"].rank(ascending=False, method="min").astype(int)
    ranked["PPI_Degree_Rank"] = ranked["PPI_Degree_All"].rank(ascending=False, method="min").astype(int)
    ranked["Divergence"] = ranked["N_Compounds_Rank"] - ranked["PPI_Degree_Rank"]
    return (
        ranked.sort_values("Divergence", ascending=False)
        .head(top_n)[
            ["Protein", "N_Compounds", "N_Compounds_Rank", "PPI_Degree_All", "PPI_Degree_Rank", "Divergence"]
        ]
        .reset_index(drop=True)
    )


def plot_rank_divergence(metrics: pd.DataFrame, undersampled: pd.DataFrame, output_path: Path) -> None:
    """N_Compounds vs. PPI_Degree, log-scaled on both axes given the wide
    range (compounds: ~100-1500; degree: ~17-3180). Undersampled hubs - low
    compound coverage, high real PPI centrality - are highlighted and labeled;
    everything else is a plain point, since labeling all 28 would collide.
    """
    fig, ax = plt.subplots(figsize=(9, 7))

    undersampled_proteins = set(undersampled["Protein"])
    is_undersampled = metrics["Protein"].isin(undersampled_proteins)

    ax.scatter(
        metrics.loc[~is_undersampled, "N_Compounds"],
        metrics.loc[~is_undersampled, "PPI_Degree_All"],
        s=70,
        color=COLOR_OTHER,
        edgecolors="white",
        linewidths=0.5,
        label="Other target proteins",
        zorder=2,
    )
    ax.scatter(
        metrics.loc[is_undersampled, "N_Compounds"],
        metrics.loc[is_undersampled, "PPI_Degree_All"],
        s=90,
        color=COLOR_UNDERSAMPLED,
        edgecolors="white",
        linewidths=0.5,
        label="Undersampled hub (few compounds, high PPI degree)",
        zorder=3,
    )

    # Several undersampled hubs sit close enough together that default
    # offsets collide; these get manual nudges.
    label_offsets = {
        "AR": (6, 10),
        "CDK2": (-32, -14),
        "AURKB": (6, -16),
        "HDAC6": (-42, 8),
        "AKT1": (6, 10),
    }
    for _, row in metrics[is_undersampled].iterrows():
        ax.annotate(
            row["Protein"],
            (row["N_Compounds"], row["PPI_Degree_All"]),
            textcoords="offset points",
            xytext=label_offsets.get(row["Protein"], (6, 4)),
            fontsize=9,
            color=COLOR_INK,
        )

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("N_Compounds (log scale)", color=COLOR_SECONDARY_INK)
    ax.set_ylabel("PPI_Degree_All, full human PPI network (log scale)", color=COLOR_SECONDARY_INK)
    ax.set_title("Compound coverage vs. real PPI centrality, per target protein", color=COLOR_INK, pad=14)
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

    top_degree = top_by(metrics, "PPI_Degree_All")
    top_betweenness = top_by(metrics, "PPI_Betweenness_All")
    correlations = rank_correlations(metrics)
    undersampled = undersampled_hubs(metrics)

    output_dir.mkdir(parents=True, exist_ok=True)
    top_degree.to_csv(output_dir / "top_ppi_degree.csv", index=False)
    top_betweenness.to_csv(output_dir / "top_ppi_betweenness.csv", index=False)
    undersampled.to_csv(output_dir / "undersampled_hubs.csv", index=False)
    plot_rank_divergence(metrics, undersampled, output_dir / "rank_divergence.png")

    summary = {
        "n_proteins": len(metrics),
        "top_ppi_degree": top_degree["Protein"].tolist(),
        "top_ppi_betweenness": top_betweenness["Protein"].tolist(),
        "spearman_correlations": correlations,
        "undersampled_hubs": undersampled["Protein"].tolist(),
    }
    (output_dir / "hub_rankings_summary.json").write_text(json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--metrics", type=Path, default=Path("rq1/results/network_metrics.csv"))
    p.add_argument("--output", type=Path, default=Path("rq1/results"))
    args = p.parse_args()
    print(json.dumps(run(args.metrics, args.output), indent=2))
