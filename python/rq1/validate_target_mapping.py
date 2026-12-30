"""Validate python/data/target_mapping.csv's ChEMBL-target-ID -> gene-symbol
mapping against ChEMBL's own target records.

python/data/target_mapping.csv was inherited from an earlier starter kit
(itself derived from RQ3/data/target_name_clean.csv) and flagged in
python/docs/data_notes.md as needing independent re-verification - this
does that, programmatically, against the ChEMBL REST API
(https://www.ebi.ac.uk/chembl/api/data/target/<id>.json) rather than by hand.

For each ChEMBL target ID, checks:
- target_type: "SINGLE PROTEIN" is the simple case a one-gene-symbol mapping
  fits cleanly. Anything else (e.g. "PROTEIN COMPLEX", "PROTEIN FAMILY")
  means the mapping is an approximation - the target may correspond to
  multiple genes, and reducing it to one gene symbol loses information.
- Whether our gene_symbol is ChEMBL's canonical GENE_SYMBOL synonym for the
  target's component(s), only an alternate GENE_SYMBOL_OTHER synonym, or
  doesn't match any gene-symbol synonym ChEMBL records at all (a real
  mismatch, not just a naming variant).
- Number of target_components: more than one is itself a sign the target
  isn't a single gene product, independent of the target_type string.

Usage (from the python/ directory):

    .venv/bin/python -m rq1.validate_target_mapping
"""
from __future__ import annotations

import argparse
import json
import time
import urllib.request
from pathlib import Path

import pandas as pd

from cancer_network.paths import REPO_ROOT

CHEMBL_TARGET_URL = "https://www.ebi.ac.uk/chembl/api/data/target/{}.json"
DEFAULT_MAPPING_PATH = REPO_ROOT / "python" / "data" / "target_mapping.csv"
REQUEST_DELAY_SECONDS = 0.35


def fetch_chembl_target(chembl_id: str, timeout: float = 15.0, retries: int = 3) -> dict:
    url = CHEMBL_TARGET_URL.format(chembl_id)
    last_error: Exception | None = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as resp:
                return json.load(resp)
        except Exception as exc:  # noqa: BLE001 - retry on any transient failure
            last_error = exc
            if attempt < retries - 1:
                time.sleep(2**attempt)
    raise RuntimeError(f"ChEMBL lookup failed for {chembl_id!r} after {retries} attempts") from last_error


def validate_one(chembl_id: str, expected_gene_symbol: str) -> dict:
    data = fetch_chembl_target(chembl_id)
    components = data.get("target_components", [])

    official_symbols: set[str] = set()
    other_symbols: set[str] = set()
    for component in components:
        for syn in component.get("target_component_synonyms", []):
            if syn["syn_type"] == "GENE_SYMBOL":
                official_symbols.add(syn["component_synonym"])
            elif syn["syn_type"] == "GENE_SYMBOL_OTHER":
                other_symbols.add(syn["component_synonym"])

    if expected_gene_symbol in official_symbols:
        match_status = "matches_official_symbol"
    elif expected_gene_symbol in other_symbols:
        match_status = "matches_alias_only"
    else:
        match_status = "MISMATCH"

    return {
        "chembl_target_id": chembl_id,
        "expected_gene_symbol": expected_gene_symbol,
        "chembl_pref_name": data.get("pref_name"),
        "chembl_target_type": data.get("target_type"),
        "chembl_organism": data.get("organism"),
        "n_target_components": len(components),
        "chembl_official_gene_symbols": sorted(official_symbols),
        "match_status": match_status,
        "is_single_protein": data.get("target_type") == "SINGLE PROTEIN" and len(components) == 1,
    }


def run(mapping_csv: Path, output_dir: Path) -> pd.DataFrame:
    mapping = pd.read_csv(mapping_csv)
    rows = []
    for i, row in mapping.iterrows():
        if i > 0:
            time.sleep(REQUEST_DELAY_SECONDS)
        rows.append(validate_one(row["chembl_target_id"], row["gene_symbol"]))

    audit = pd.DataFrame(rows)
    output_dir.mkdir(parents=True, exist_ok=True)
    audit.to_csv(output_dir / "target_mapping_validation.csv", index=False)

    summary = {
        "n_targets": len(audit),
        "n_matches_official_symbol": int((audit["match_status"] == "matches_official_symbol").sum()),
        "n_matches_alias_only": int((audit["match_status"] == "matches_alias_only").sum()),
        "n_mismatches": int((audit["match_status"] == "MISMATCH").sum()),
        "mismatched_targets": audit.loc[audit["match_status"] == "MISMATCH", "chembl_target_id"].tolist(),
        "non_single_protein_targets": audit.loc[~audit["is_single_protein"], "chembl_target_id"].tolist(),
    }
    (output_dir / "target_mapping_validation_summary.json").write_text(json.dumps(summary, indent=2))
    return audit


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--mapping", type=Path, default=DEFAULT_MAPPING_PATH)
    p.add_argument("--output", type=Path, default=Path("rq1/results"))
    args = p.parse_args()
    result = run(args.mapping, args.output)
    print(result.to_string(index=False))
