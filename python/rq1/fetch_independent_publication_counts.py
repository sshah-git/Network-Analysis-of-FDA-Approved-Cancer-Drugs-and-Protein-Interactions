"""Fetch an independent publication-count proxy for RQ1's 29 target proteins.

See cancer_network/europepmc.py for why this exists (data/biogrid_gene_publication_counts.tsv
isn't an independent measure of research attention) and the query methodology.
This is a one-time data-acquisition step, not part of the regular analysis
pipeline - it hits a live external API, so its output
(data/europepmc_gene_publication_counts.tsv) is committed as a dated snapshot,
the same way data/biogrid_human_ppi.tsv freezes a specific BioGRID release.
Re-run it to refresh the snapshot; MEDLINE grows over time, so counts will
drift upward on a later run.

Symbol ambiguity: three symbols were manually spot-checked by sampling actual
title hits (not all 28 - that would mean eyeballing thousands of titles).
AR and KIT turned out to have substantial contamination from common-word/
abbreviation collisions ("Ar-H oxidative coupling" [argon], "augmented
reality", "tool kit", "evaluation kit" are all real sampled hits); MET had a
smaller but present effect. Flagged below with the evidence; the other 25
symbols are long/specific enough that incidental collision is unlikely, but
weren't individually re-verified, which is itself a limitation - see
rq1/README.md.

Usage (from the python/ directory):

    .venv/bin/python -m rq1.fetch_independent_publication_counts
"""
from __future__ import annotations

import argparse
import time
from datetime import date
from pathlib import Path

import pandas as pd

from cancer_network.europepmc import europepmc_title_hit_count
from cancer_network.paths import REPO_ROOT

DEFAULT_OUTPUT_PATH = REPO_ROOT / "data" / "europepmc_gene_publication_counts.tsv"
REQUEST_DELAY_SECONDS = 0.35  # polite pacing - well under Europe PMC's rate limit

KNOWN_AMBIGUOUS_SYMBOLS = {
    "AR": (
        "Collides with 'Ar' (argon, chemistry titles), 'AR' (augmented reality), and device/"
        "model names. Of 10 sampled title hits, ~4-5 were unrelated to the androgen receptor gene."
    ),
    "KIT": (
        "Collides with the ordinary English word 'kit' (test kit, tool kit, assay kit). Of 8 "
        "sampled title hits, ~3-4 were unrelated to the KIT proto-oncogene."
    ),
    "MET": (
        "Collides with the English word 'met' and the three-letter amino acid code for "
        "methionine. Of 15 sampled title hits, ~2 were unrelated to the MET proto-oncogene - "
        "present but smaller than the AR/KIT effect."
    ),
}


def fetch_counts(gene_symbols: list[str], delay: float = REQUEST_DELAY_SECONDS) -> pd.DataFrame:
    rows = []
    for i, symbol in enumerate(sorted(gene_symbols)):
        if i > 0:
            time.sleep(delay)
        rows.append(
            {
                "gene_symbol": symbol,
                "n_europepmc_title_hits": europepmc_title_hit_count(symbol),
                "is_known_ambiguous": symbol in KNOWN_AMBIGUOUS_SYMBOLS,
                "ambiguity_note": KNOWN_AMBIGUOUS_SYMBOLS.get(symbol, ""),
            }
        )
    return pd.DataFrame(rows)


def run(metrics_csv: Path, output_path: Path) -> pd.DataFrame:
    gene_symbols = pd.read_csv(metrics_csv)["Protein"].tolist()
    counts = fetch_counts(gene_symbols)
    counts["query_template"] = 'TITLE:"<SYMBOL>" AND SRC:MED'
    counts["fetched_date"] = date.today().isoformat()

    output_path.parent.mkdir(parents=True, exist_ok=True)
    counts.to_csv(output_path, sep="\t", index=False)
    return counts


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--metrics", type=Path, default=Path("rq1/results/network_metrics.csv"))
    p.add_argument("--output", type=Path, default=DEFAULT_OUTPUT_PATH)
    args = p.parse_args()
    result = run(args.metrics, args.output)
    print(result.to_string(index=False))
