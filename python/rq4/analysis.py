"""RQ4 - proteins co-targeted by multiple drugs.

Which proteins are co-targeted by multiple drugs? Unlike RQ1, this only needs
the compound-target data - no PPI network involved.

Usage (from the python/ directory):

    .venv/bin/python -m rq4.analysis
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

from cancer_network.data import build_drug_target_edges, load_compound_target, load_target_mapping, \
    map_to_gene_symbols
from cancer_network.paths import DEFAULT_COMPOUND_TARGET_PATH, DEFAULT_MAPPING_PATH


def co_targeted(drug_target_edges: pd.DataFrame) -> pd.DataFrame:
    counts = (
        drug_target_edges.groupby("to")["from"]
        .nunique()
        .rename("Num_Drugs")
        .reset_index()
        .rename(columns={"to": "Protein"})
    )
    return counts[counts["Num_Drugs"] > 1].sort_values("Num_Drugs", ascending=False).reset_index(drop=True)


def load_edges(input_csv: Path, mapping_csv: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Returns (drug_target_edges, merged_compound_target)."""
    compound_target = load_compound_target(input_csv)
    mapping = load_target_mapping(mapping_csv)
    merged = map_to_gene_symbols(compound_target, mapping)
    return build_drug_target_edges(merged), merged


def run(input_csv: Path, mapping_csv: Path, output_dir: Path) -> dict:
    drug_target_edges, merged = load_edges(input_csv, mapping_csv)
    co_targeted_df = co_targeted(drug_target_edges)

    output_dir.mkdir(parents=True, exist_ok=True)
    co_targeted_df.to_csv(output_dir / "co_targeted.csv", index=False)

    summary = {
        "n_targets_total": int(drug_target_edges["to"].nunique()),
        "n_targets_co_targeted": int(len(co_targeted_df)),
        "n_unmapped_targets_dropped": int(merged["gene_symbol"].isna().sum()),
    }
    (output_dir / "run_summary.json").write_text(json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--input", type=Path, default=DEFAULT_COMPOUND_TARGET_PATH)
    p.add_argument("--mapping", type=Path, default=DEFAULT_MAPPING_PATH)
    p.add_argument("--output", type=Path, default=Path("rq4/results"))
    args = p.parse_args()
    print(run(args.input, args.mapping, args.output))
