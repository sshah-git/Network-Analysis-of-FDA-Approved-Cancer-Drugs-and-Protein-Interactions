"""RQ1 - does research attention explain away the PPI-centrality findings?

BioGRID degree is partly a function of how intensively a protein has been
studied, not purely its biological connectivity - a heavily-researched
protein accumulates recorded interactions faster than an understudied one
with similar true connectivity, simply because more labs have run more
experiments on it. Before trusting rq1.investigate_hub_rankings' finding
that compound coverage (N_Compounds) and PPI_Degree_All are nearly
uncorrelated, this checks whether that finding - or PPI_Degree_All itself -
is actually being driven by research attention.

Two publication-count measures, and why both are here:

- N_BioGRID_Curated_Publications (data/biogrid_gene_publication_counts.tsv):
  distinct PubMed IDs cited by BioGRID's own interaction records for that
  gene. This is NOT an independent measure of research attention - it's
  produced by the same curation process that produces PPI_Degree_All, so a
  protein curated into more interaction records will mechanically tend to
  cite more distinct supporting papers. Better characterized as "BioGRID
  curation intensity." Kept here for comparison, not as the primary
  attention proxy.
- N_EuropePMC_Title_Hits (data/europepmc_gene_publication_counts.tsv): how
  many MEDLINE-indexed articles name the gene in their title, from a source
  entirely independent of BioGRID's curation (see cancer_network/europepmc.py
  for the query and its known limitations - symbol ambiguity for AR, KIT,
  and MET in particular). This is the primary attention proxy used below.

Both gene-symbol joins are exact-match against the same column the PPI
edges use (BioGRID) or the literal gene symbol (Europe PMC) - run() verifies
both are complete (0 unmatched target proteins) rather than assuming it.

Degree-vs-publications model: PPI_Degree_All and both publication counts
span several orders of magnitude, so fitting log1p(degree) ~ log1p(pubs)
(OLS) models a proportional relationship rather than being dominated by the
one or two largest proteins - the standard choice for this kind of skewed
count data.

Association test: partial Spearman correlation (cancer_network.stats.
partial_spearman) between N_Compounds and PPI_Degree_All, controlling for
log1p(N_EuropePMC_Title_Hits). This replaces an earlier approach that
regressed degree on publication count and re-correlated N_Compounds against
the OLS residuals - a two-step hybrid without an established significance
test. partial_spearman's t-test (df = n-3) is the standard one used for
partial correlations; see cancer_network/stats.py for how it was validated.
The same test is also run controlling for the non-independent BioGRID count
instead, for comparison, and with the three symbol-ambiguity-flagged
proteins (AR, KIT, MET) excluded, as a sensitivity check.

At n=29, the t-test's p-value and the Fisher-z CI are large-sample
approximations - the raw correlation and the primary (EuropePMC-controlled)
partial correlation both also report a percentile-bootstrap CI (cancer_
network.stats.bootstrap_spearman_ci/bootstrap_partial_spearman_ci, which
make no distributional assumption) as a cross-check on the asymptotic
numbers. The partial correlation's permutation-test p-value uses a
Freedman-Lane procedure (cancer_network.stats.permutation_pvalue_partial_
spearman) rather than naively permuting N_Compounds: N_Compounds and
N_EuropePMC_Title_Hits are themselves correlated (rho~0.25), and a naive
permutation of N_Compounds would destroy that relationship along with the
one being tested, giving a mis-calibrated null distribution. See
cancer_network/stats.py and tests/test_stats.py for the method and its
validation against simulated data.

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
from cancer_network.stats import (
    bootstrap_partial_spearman_ci,
    bootstrap_spearman_ci,
    partial_spearman,
    permutation_pvalue_partial_spearman,
    permutation_pvalue_spearman,
    spearman_with_ci,
)

DEFAULT_BIOGRID_PUBLICATION_COUNTS_PATH = REPO_ROOT / "data" / "biogrid_gene_publication_counts.tsv"
DEFAULT_EUROPEPMC_PUBLICATION_COUNTS_PATH = REPO_ROOT / "data" / "europepmc_gene_publication_counts.tsv"
COLOR_POINT = "#257de0"
COLOR_FIT = "#f47230"
COLOR_INK = "#191919"
COLOR_SECONDARY_INK = "#666666"
COLOR_GRID = "#e7e7e7"


def merge_publication_counts(
    metrics: pd.DataFrame, biogrid_counts: pd.DataFrame, europepmc_counts: pd.DataFrame
) -> pd.DataFrame:
    merged = metrics.merge(
        biogrid_counts.rename(columns={"n_distinct_publications": "N_BioGRID_Curated_Publications"}),
        left_on="Protein",
        right_on="gene_symbol",
        how="left",
        validate="one_to_one",
    ).drop(columns=["gene_symbol"])
    unmatched = merged.loc[merged["N_BioGRID_Curated_Publications"].isna(), "Protein"].tolist()
    if unmatched:
        raise ValueError(f"{len(unmatched)} target protein(s) had no BioGRID publication-count match: {unmatched}")

    merged = merged.merge(
        europepmc_counts.rename(
            columns={
                "n_europepmc_title_hits": "N_EuropePMC_Title_Hits",
                "is_known_ambiguous": "EuropePMC_Symbol_Ambiguous",
                "ambiguity_note": "EuropePMC_Ambiguity_Note",
            }
        )[["gene_symbol", "N_EuropePMC_Title_Hits", "EuropePMC_Symbol_Ambiguous", "EuropePMC_Ambiguity_Note"]],
        left_on="Protein",
        right_on="gene_symbol",
        how="left",
        validate="one_to_one",
    ).drop(columns=["gene_symbol"])
    unmatched = merged.loc[merged["N_EuropePMC_Title_Hits"].isna(), "Protein"].tolist()
    if unmatched:
        raise ValueError(f"{len(unmatched)} target protein(s) had no Europe PMC publication-count match: {unmatched}")

    return merged


def fit_degree_vs_publications(merged: pd.DataFrame, publication_column: str) -> dict:
    """OLS of log1p(PPI_Degree_All) ~ log1p(publication_column)."""
    log_pubs = np.log1p(merged[publication_column])
    log_degree = np.log1p(merged["PPI_Degree_All"])

    fit = stats.linregress(log_pubs, log_degree)
    predicted = fit.intercept + fit.slope * log_pubs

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
    }


def plot_degree_vs_publications(fits: dict[str, dict], output_path: Path) -> None:
    fig, axes = plt.subplots(1, len(fits), figsize=(7.2 * len(fits), 6.5))
    if len(fits) == 1:
        axes = [axes]

    for ax, (label, fit) in zip(axes, fits.items()):
        ax.scatter(
            fit["log_publications"],
            fit["log_degree"],
            s=65,
            color=COLOR_POINT,
            edgecolors="white",
            linewidths=0.5,
            zorder=2,
        )
        x_line = np.linspace(fit["log_publications"].min(), fit["log_publications"].max(), 50)
        y_line = fit["intercept"] + fit["slope"] * x_line
        ax.plot(
            x_line, y_line, color=COLOR_FIT, linewidth=1.5, label=f"OLS fit (R\u00b2={fit['r_squared']:.2f})", zorder=1
        )
        ax.set_xlabel(f"log(1 + {label})", color=COLOR_SECONDARY_INK)
        ax.set_ylabel("log(1 + PPI_Degree_All)", color=COLOR_SECONDARY_INK)
        ax.grid(True, color=COLOR_GRID, linewidth=0.6, zorder=0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(colors=COLOR_SECONDARY_INK)
        ax.legend(loc="upper left", frameon=False, fontsize=9)

    fig.suptitle("PPI degree vs. publication-count measures", color=COLOR_INK, y=1.02)
    fig.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def run(metrics_csv: Path, biogrid_counts_path: Path, europepmc_counts_path: Path, output_dir: Path) -> dict:
    metrics = pd.read_csv(metrics_csv)
    biogrid_counts = pd.read_csv(biogrid_counts_path, sep="\t")
    europepmc_counts = pd.read_csv(europepmc_counts_path, sep="\t")
    merged = merge_publication_counts(metrics, biogrid_counts, europepmc_counts)

    fits = {
        "N_EuropePMC_Title_Hits": fit_degree_vs_publications(merged, "N_EuropePMC_Title_Hits"),
        "N_BioGRID_Curated_Publications": fit_degree_vs_publications(merged, "N_BioGRID_Curated_Publications"),
    }

    log_europepmc = np.log1p(merged["N_EuropePMC_Title_Hits"])
    log_biogrid = np.log1p(merged["N_BioGRID_Curated_Publications"])

    raw_correlation = spearman_with_ci(merged["N_Compounds"], merged["PPI_Degree_All"])
    raw_correlation["bootstrap_ci"] = bootstrap_spearman_ci(merged["N_Compounds"], merged["PPI_Degree_All"])
    raw_correlation["permutation"] = permutation_pvalue_spearman(merged["N_Compounds"], merged["PPI_Degree_All"])

    partial_vs_europepmc = partial_spearman(merged["N_Compounds"], merged["PPI_Degree_All"], log_europepmc)
    partial_vs_europepmc["bootstrap_ci"] = bootstrap_partial_spearman_ci(
        merged["N_Compounds"], merged["PPI_Degree_All"], log_europepmc
    )
    partial_vs_europepmc["permutation"] = permutation_pvalue_partial_spearman(
        merged["N_Compounds"], merged["PPI_Degree_All"], log_europepmc
    )

    partial_vs_biogrid = partial_spearman(merged["N_Compounds"], merged["PPI_Degree_All"], log_biogrid)

    not_ambiguous = ~merged["EuropePMC_Symbol_Ambiguous"]
    partial_vs_europepmc_excl_ambiguous = partial_spearman(
        merged.loc[not_ambiguous, "N_Compounds"],
        merged.loc[not_ambiguous, "PPI_Degree_All"],
        log_europepmc[not_ambiguous],
    )

    europepmc_vs_degree = spearman_with_ci(merged["N_EuropePMC_Title_Hits"], merged["PPI_Degree_All"])
    europepmc_vs_compounds = spearman_with_ci(merged["N_EuropePMC_Title_Hits"], merged["N_Compounds"])
    europepmc_vs_biogrid_counts = spearman_with_ci(
        merged["N_EuropePMC_Title_Hits"], merged["N_BioGRID_Curated_Publications"]
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    plot_degree_vs_publications(fits, output_dir / "research_attention.png")

    merged_out = merged.copy()
    merged_out["log_n_europepmc_title_hits"] = log_europepmc
    merged_out["log_n_biogrid_curated_publications"] = log_biogrid
    merged_out["log_ppi_degree_all"] = fits["N_EuropePMC_Title_Hits"]["log_degree"]
    merged_out.to_csv(output_dir / "research_attention.csv", index=False)

    summary = {
        "n_proteins": len(merged),
        "n_compounds_vs_ppi_degree_raw": raw_correlation,
        "n_compounds_vs_ppi_degree_partial_controlling_for_europepmc": partial_vs_europepmc,
        "n_compounds_vs_ppi_degree_partial_controlling_for_biogrid_counts": partial_vs_biogrid,
        "sensitivity_excluding_ambiguous_symbols": {
            "excluded": merged.loc[~not_ambiguous, "Protein"].tolist(),
            "n": int(not_ambiguous.sum()),
            "partial_vs_europepmc": partial_vs_europepmc_excl_ambiguous,
        },
        "europepmc_vs_ppi_degree": europepmc_vs_degree,
        "europepmc_vs_n_compounds": europepmc_vs_compounds,
        "europepmc_vs_biogrid_curated_publications": europepmc_vs_biogrid_counts,
        "degree_vs_publications_fit": {
            label: {k: v for k, v in fit.items() if k not in {"log_publications", "log_degree", "predicted_log_degree"}}
            for label, fit in fits.items()
        },
    }
    (output_dir / "research_attention_summary.json").write_text(json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--metrics", type=Path, default=Path("rq1/results/network_metrics.csv"))
    p.add_argument("--biogrid-publication-counts", type=Path, default=DEFAULT_BIOGRID_PUBLICATION_COUNTS_PATH)
    p.add_argument("--europepmc-publication-counts", type=Path, default=DEFAULT_EUROPEPMC_PUBLICATION_COUNTS_PATH)
    p.add_argument("--output", type=Path, default=Path("rq1/results"))
    args = p.parse_args()
    print(
        json.dumps(
            run(args.metrics, args.biogrid_publication_counts, args.europepmc_publication_counts, args.output),
            indent=2,
        )
    )
