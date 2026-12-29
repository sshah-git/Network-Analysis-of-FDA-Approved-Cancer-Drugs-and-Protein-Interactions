"""RQ1 - does research attention explain away the PPI-centrality findings?

BioGRID degree is partly a function of how intensively a protein has been
studied, not purely its biological connectivity - a heavily-researched
protein (TP53 is the extreme case) accumulates recorded interactions faster
than an understudied one with similar true connectivity, simply because more
labs have run more experiments on it. Before trusting rq1.investigate_hub_rankings'
finding that compound coverage (N_Compounds) and PPI_Degree_All are nearly
uncorrelated, this checks whether that finding - or PPI_Degree_All itself -
is actually being driven by research attention.

How publication counts were generated and matched: data/biogrid_gene_publication_counts.tsv
counts distinct PubMed IDs per "Official Symbol Interactor" value directly from
the raw BioGRID release - the same gene-symbol field, and the same raw file,
that data/biogrid_human_ppi.tsv's edges are built from. There is no separate
ID-mapping or join step between the two (unlike the ChEMBL-target-ID ->
gene-symbol mapping RQ1 needs elsewhere) - a target protein's gene symbol
here is compared by exact string match against that same column, so there's
no fuzzy-matching or cross-database-identifier risk to audit on this join.
`run()` still verifies the match is complete (asserts/reports 0 unmatched
target proteins) rather than assuming it.

Model: both PPI_Degree_All and N_Publications span several orders of
magnitude (17-3180 and roughly similarly wide), so an ordinary linear
regression of degree on raw publication count would be dominated by the one
or two largest proteins. Fitting log1p(PPI_Degree_All) ~ log1p(N_Publications)
(ordinary least squares, scipy.stats.linregress) instead models a
proportional/multiplicative relationship, which is the standard choice for
this kind of skewed count data. The residuals of that fit are "degree that
publication count doesn't explain" - correlating N_Compounds against those
residuals (rather than against raw PPI_Degree_All) is this script's
attention-adjusted version of rq1.investigate_hub_rankings' headline
correlation.

Usage (from the python/ directory):

    .venv/bin/python -m rq1.research_attention
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from cancer_network.paths import REPO_ROOT
from cancer_network.stats import spearman_with_ci

DEFAULT_PUBLICATION_COUNTS_PATH = REPO_ROOT / "data" / "biogrid_gene_publication_counts.tsv"
COLOR_POINT = "#257de0"
COLOR_FIT = "#f47230"
COLOR_INK = "#191919"
COLOR_SECONDARY_INK = "#666666"
COLOR_GRID = "#e7e7e7"


def merge_publication_counts(metrics: pd.DataFrame, publication_counts: pd.DataFrame) -> pd.DataFrame:
    merged = metrics.merge(
        publication_counts, left_on="Protein", right_on="gene_symbol", how="left", validate="one_to_one"
    )
    unmatched = merged.loc[merged["gene_symbol"].isna(), "Protein"].tolist()
    if unmatched:
        raise ValueError(f"{len(unmatched)} target protein(s) had no publication-count match: {unmatched}")
    return merged.drop(columns=["gene_symbol"])


def fit_degree_vs_publications(merged: pd.DataFrame) -> dict:
    """OLS of log1p(PPI_Degree_All) ~ log1p(N_Publications); returns the fit plus residuals."""
    log_pubs = np.log1p(merged["n_distinct_publications"])
    log_degree = np.log1p(merged["PPI_Degree_All"])

    fit = stats.linregress(log_pubs, log_degree)
    predicted = fit.intercept + fit.slope * log_pubs
    residuals = log_degree - predicted

    return {
        "slope": float(fit.slope),
        "intercept": float(fit.intercept),
        "r_value": float(fit.rvalue),
        "r_squared": float(fit.rvalue**2),
        "p_value": float(fit.pvalue),
        "stderr": float(fit.stderr),
        "log_publications": log_pubs,
        "log_degree": log_degree,
        "predicted_log_degree": predicted,
        "residuals": residuals,
    }


def plot_degree_vs_publications(merged: pd.DataFrame, fit: dict, output_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(7.5, 7))

    ax.scatter(
        fit["log_publications"],
        fit["log_degree"],
        s=70,
        color=COLOR_POINT,
        edgecolors="white",
        linewidths=0.5,
        zorder=2,
    )

    x_line = np.linspace(fit["log_publications"].min(), fit["log_publications"].max(), 50)
    y_line = fit["intercept"] + fit["slope"] * x_line
    ax.plot(
        x_line,
        y_line,
        color=COLOR_FIT,
        linewidth=1.5,
        label=f"OLS fit (R\u00b2={fit['r_squared']:.2f})",
        zorder=1,
    )

    ax.set_xlabel("log(1 + N_Publications)", color=COLOR_SECONDARY_INK)
    ax.set_ylabel("log(1 + PPI_Degree_All)", color=COLOR_SECONDARY_INK)
    ax.set_title("PPI degree vs. research attention (publication count)", color=COLOR_INK, pad=14)
    ax.grid(True, color=COLOR_GRID, linewidth=0.6, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(colors=COLOR_SECONDARY_INK)
    ax.legend(loc="upper left", frameon=False, fontsize=9)

    fig.tight_layout()
    fig.savefig(output_path, dpi=150)
    plt.close(fig)


def run(metrics_csv: Path, publication_counts_path: Path, output_dir: Path) -> dict:
    metrics = pd.read_csv(metrics_csv)
    publication_counts = pd.read_csv(publication_counts_path, sep="\t")
    merged = merge_publication_counts(metrics, publication_counts)

    fit = fit_degree_vs_publications(merged)

    raw_correlation = spearman_with_ci(merged["N_Compounds"], merged["PPI_Degree_All"])
    adjusted_correlation = spearman_with_ci(merged["N_Compounds"], fit["residuals"])
    publications_vs_degree = spearman_with_ci(merged["n_distinct_publications"], merged["PPI_Degree_All"])
    publications_vs_compounds = spearman_with_ci(merged["n_distinct_publications"], merged["N_Compounds"])

    output_dir.mkdir(parents=True, exist_ok=True)
    plot_degree_vs_publications(merged, fit, output_dir / "research_attention.png")

    merged_out = merged.copy()
    merged_out["log_n_publications"] = fit["log_publications"]
    merged_out["log_ppi_degree_all"] = fit["log_degree"]
    merged_out["attention_adjusted_log_degree"] = fit["residuals"]
    merged_out.to_csv(output_dir / "research_attention.csv", index=False)

    summary = {
        "n_proteins": len(merged),
        "degree_vs_publications_fit": {k: v for k, v in fit.items() if k not in {"log_publications", "log_degree", "predicted_log_degree", "residuals"}},
        "publications_vs_ppi_degree": publications_vs_degree,
        "publications_vs_n_compounds": publications_vs_compounds,
        "n_compounds_vs_ppi_degree_raw": raw_correlation,
        "n_compounds_vs_ppi_degree_attention_adjusted": adjusted_correlation,
    }
    (output_dir / "research_attention_summary.json").write_text(json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--metrics", type=Path, default=Path("rq1/results/network_metrics.csv"))
    p.add_argument("--publication-counts", type=Path, default=DEFAULT_PUBLICATION_COUNTS_PATH)
    p.add_argument("--output", type=Path, default=Path("rq1/results"))
    args = p.parse_args()
    print(json.dumps(run(args.metrics, args.publication_counts, args.output), indent=2))
