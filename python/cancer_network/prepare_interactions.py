"""CLI: join the full CandidateDrug4Cancer table to the gene-symbol mapping.

Writes a compound-target table with gene symbols, a per-target summary, and a
mapping audit report. Usage (from the python/ directory):

    .venv/bin/python -m cancer_network.prepare_interactions --output rq1/results
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from cancer_network.data import load_compound_target, load_target_mapping, map_to_gene_symbols, \
    mapping_audit, target_summary
from cancer_network.paths import DEFAULT_COMPOUND_TARGET_PATH, DEFAULT_MAPPING_PATH


def prepare(input_csv: Path, mapping_csv: Path, output_dir: Path) -> dict:
    compound_target = load_compound_target(input_csv)
    mapping = load_target_mapping(mapping_csv)
    merged = map_to_gene_symbols(compound_target, mapping)

    output_dir.mkdir(parents=True, exist_ok=True)
    merged.to_csv(output_dir / "compound_target_with_gene_symbols.csv", index=False)
    target_summary(merged).to_csv(output_dir / "target_summary.csv", index=False)

    report = mapping_audit(compound_target, merged, mapping)
    (output_dir / "mapping_audit.json").write_text(json.dumps(report, indent=2))
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--input", type=Path, default=DEFAULT_COMPOUND_TARGET_PATH)
    p.add_argument("--mapping", type=Path, default=DEFAULT_MAPPING_PATH)
    p.add_argument("--output", type=Path, default=Path("results/prepared"))
    a = p.parse_args()
    print(prepare(a.input, a.mapping, a.output))
