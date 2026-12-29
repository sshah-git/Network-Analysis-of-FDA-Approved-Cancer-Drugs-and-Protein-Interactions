"""Load the human protein-protein interaction edge list (used by RQ1; RQ4 doesn't need it)."""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from cancer_network.paths import REPO_ROOT

DEFAULT_PPI_PATH = REPO_ROOT / "data" / "biogrid_human_ppi.tsv"


def load_human_ppi(path: Path = DEFAULT_PPI_PATH) -> pd.DataFrame:
    """Load the deduplicated, self-loop-free human (taxon 9606) BioGRID edge list.

    See data/README.md at the repo root for how this file was derived from the
    raw BioGRID release.
    """
    return pd.read_csv(path, sep="\t")


def restrict_to_targets(ppi: pd.DataFrame, targets: set[str]) -> pd.DataFrame:
    """Keep only PPI edges between two proteins that are both drug targets.

    This mirrors the original RQ1/RQ4 R code's `ppi_edges <- biogrid_human %>%
    filter(from %in% proteins & to %in% proteins)` step.
    """
    return ppi[ppi["from"].isin(targets) & ppi["to"].isin(targets)]
