"""Load and map the CandidateDrug4Cancer compound-target data.

Ports the logic from the original cancer_network_research starter kit's
prepare_interactions.py into reusable functions shared across RQ1-RQ4.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

REQUIRED_COLUMNS = {"ChEMBL_ID", "Target_ID", "pChEMBL_Value", "smiles", "protein", "label"}


def load_compound_target(csv_path: Path) -> pd.DataFrame:
    """Load the raw CandidateDrug4Cancer compound-target table (e.g. cancer_all.csv)."""
    df = pd.read_csv(csv_path)
    missing = REQUIRED_COLUMNS - set(df.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")
    return df


def load_target_mapping(csv_path: Path) -> pd.DataFrame:
    """Load the ChEMBL target ID -> gene symbol mapping (python/data/target_mapping.csv)."""
    mapping = pd.read_csv(csv_path)
    mapping["chembl_target_id"] = mapping["chembl_target_id"].str.upper()
    return mapping


def map_to_gene_symbols(compound_target: pd.DataFrame, mapping: pd.DataFrame) -> pd.DataFrame:
    """Join compound-target rows to gene symbols.

    BioGRID identifies proteins by gene symbol (e.g. "EGFR"), while
    CandidateDrug4Cancer's Target_ID is a ChEMBL target ID with a full descriptive
    name (e.g. "Epidermal growth factor receptor erbB1"). Mapping to a gene symbol
    first - via the same curated mapping RQ3 already uses - is what lets the
    compound-target and PPI layers join on a common identifier.
    """
    out = compound_target.copy()
    out["Target_ID"] = out["Target_ID"].str.upper()
    merged = out.merge(
        mapping, left_on="Target_ID", right_on="chembl_target_id", how="left", validate="many_to_one"
    )
    merged["mapping_status"] = merged["mapping_status"].fillna("unmapped")
    return merged


def build_drug_target_edges(merged: pd.DataFrame) -> pd.DataFrame:
    """Deduplicated drug -> gene-symbol edges ("from"/"to") from a mapped compound-target table.

    Drops rows where the target didn't map to a gene symbol. Shared by RQ1
    (combined with PPI edges into one graph) and RQ4 (used directly - RQ4
    doesn't need PPI data at all, just how many distinct drugs hit each target).
    """
    return (
        merged.dropna(subset=["gene_symbol"])[["ChEMBL_ID", "gene_symbol"]]
        .drop_duplicates()
        .rename(columns={"ChEMBL_ID": "from", "gene_symbol": "to"})
    )


def target_summary(merged: pd.DataFrame) -> pd.DataFrame:
    """Per-target compound counts and bioactivity summary, matching the starter kit's output."""
    return (
        merged.groupby(["Target_ID", "target_name", "gene_symbol", "mapping_status"], dropna=False)
        .agg(
            n_compounds=("ChEMBL_ID", "nunique"),
            n_pairs=("ChEMBL_ID", "size"),
            median_pchembl=("pChEMBL_Value", "median"),
            positive_label_fraction=("label", "mean"),
        )
        .reset_index()
    )


def mapping_audit(compound_target: pd.DataFrame, merged: pd.DataFrame, mapping: pd.DataFrame) -> dict:
    """Summary of how completely the mapping covered the input, for transparency."""
    duplicate_gene_mappings = (
        mapping.groupby("gene_symbol").chembl_target_id.nunique().loc[lambda s: s > 1].to_dict()
    )
    return {
        "input_rows": int(len(compound_target)),
        "unique_compounds": int(compound_target.ChEMBL_ID.nunique()),
        "unique_chembl_targets": int(compound_target.Target_ID.nunique()),
        "mapped_rows": int(merged.gene_symbol.notna().sum()),
        "unmapped_rows": int(merged.gene_symbol.isna().sum()),
        "unique_gene_symbols": int(merged.gene_symbol.nunique()),
        "duplicate_gene_mappings": duplicate_gene_mappings,
        "label_definition_warning": (
            "label is a pChEMBL bioactivity-threshold label, not regulatory FDA approval "
            "status; verify the exact threshold from the source paper before interpretation."
        ),
        "mapping_warning": (
            "Gene symbols were originally inherited from the original project's manually "
            "curated target_name_clean.csv; all 29 have since been validated against current "
            "ChEMBL target records (rq1/validate_target_mapping.py - see "
            "rq1/results/target_mapping_validation.csv), which caught and corrected one real "
            "error (CHEMBL267 was mapped to GSK3B, duplicating CHEMBL262; ChEMBL's own record "
            "for CHEMBL267 is SRC)."
        ),
    }
