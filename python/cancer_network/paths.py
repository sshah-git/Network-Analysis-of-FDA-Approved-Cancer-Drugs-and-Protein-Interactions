"""Shared path constants pointing back to the repo-root data the R analysis also uses."""
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_COMPOUND_TARGET_PATH = REPO_ROOT / "data" / "CandidateDrug4Cancer" / "cancer_all.csv"
DEFAULT_MAPPING_PATH = Path(__file__).resolve().parent.parent / "data" / "target_mapping.csv"
