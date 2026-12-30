"""Load the human protein-protein interaction edge list (used by RQ1; RQ4 doesn't need it).

Two variants: the full edge list (`DEFAULT_PPI_PATH`, every BioGRID experimental
system type - physical and genetic) and a physical-interactions-only edge list
(`DEFAULT_PHYSICAL_PPI_PATH`). Genetic interactions (e.g. synthetic lethality)
describe a functional relationship, not necessarily direct protein binding, so
they're a different thing to be centralized in. Both are loaded with the same
`load_human_ppi` - pass whichever path is relevant.
"""
from __future__ import annotations

from pathlib import Path

import igraph as ig
import pandas as pd

from cancer_network.paths import REPO_ROOT

DEFAULT_PPI_PATH = REPO_ROOT / "data" / "biogrid_human_ppi.tsv"
DEFAULT_PHYSICAL_PPI_PATH = REPO_ROOT / "data" / "biogrid_human_ppi_physical.tsv"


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


def build_full_ppi_graph(ppi: pd.DataFrame) -> ig.Graph:
    """The complete human PPI network (~21,000 proteins), not restricted to drug targets.

    Degree/betweenness computed on this graph reflect a protein's standing in
    the real interactome - restricting to just the ~29 drug-target proteins
    first (as rq1.analysis's combined graph does) leaves almost no edges to
    measure centrality from, since most of a protein's real interaction
    partners aren't themselves drug targets.
    """
    nodes = sorted(set(ppi["from"]) | set(ppi["to"]))
    g = ig.Graph()
    g.add_vertices(nodes)
    g.add_edges(list(zip(ppi["from"], ppi["to"])))
    g.simplify(multiple=True, loops=True)
    return g
