"""HGNC-based gene-symbol identity resolution.

Maps an arbitrary gene symbol - possibly an outdated alias or a gene's
previous official symbol - to a stable HGNC ID and its current approved
symbol, using the official HGNC complete gene set as the sole authority.
This exists because two datasets that both use "gene symbols" as their join
key (e.g. NCG's driver-gene tables and BioGRID's interaction network) are not
safely joinable by literal string equality alone: gene symbols get renamed
(HGNC re-approves a new symbol and moves the old one to `prev_symbol`), and
some symbols are recorded only as an `alias_symbol` of the gene's current
approved name. A literal-string join silently treats a renamed gene as
"absent," which is wrong, not just imprecise.

Design constraints (deliberate, not omissions):
- No fuzzy/approximate string matching anywhere. A symbol either resolves
  through an exact, recorded HGNC field (approved symbol, alias_symbol, or
  prev_symbol) or it doesn't resolve at all.
- Ambiguous symbols (a string that HGNC's alias/previous-symbol fields
  associate with more than one distinct, currently-approved gene) are never
  auto-resolved to "the most likely one" - they are returned as their own
  explicit category (`match_type == "ambiguous"`) with every candidate HGNC
  ID listed, so a caller can see exactly why a symbol wasn't resolved rather
  than have the ambiguity silently guessed away.
- `resolve_symbol` never invents a match type: every input symbol gets
  exactly one of "direct", "alias", "previous", "alias_and_previous",
  "ambiguous", or "unresolved".
"""
from __future__ import annotations

import csv
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

from cancer_network.paths import REPO_ROOT

DEFAULT_HGNC_PATH = REPO_ROOT / "data" / "hgnc_complete_set.txt"


def _split_multi(value: str) -> list[str]:
    """HGNC's complete-set download pipe-delimits multi-value fields
    (alias_symbol, prev_symbol) within one TSV cell."""
    return [v.strip() for v in value.split("|") if v.strip()] if value else []


@dataclass(frozen=True)
class HgncTables:
    """Everything resolve_symbol needs, built once from the raw HGNC file."""

    symbol_to_id: dict[str, str]
    id_to_symbol: dict[str, str]
    alias_to_ids: dict[str, frozenset[str]]
    prev_to_ids: dict[str, frozenset[str]]
    id_to_entrez: dict[str, str]
    id_to_ensembl: dict[str, str]
    n_approved_genes: int


def load_hgnc_tables(path: Path = DEFAULT_HGNC_PATH) -> HgncTables:
    """Parses the official HGNC "complete set" TSV (every row here has
    status == 'Approved' in the file as currently published by HGNC; this is
    not filtered further here, but is not assumed either - see tests)."""
    symbol_to_id: dict[str, str] = {}
    id_to_symbol: dict[str, str] = {}
    id_to_entrez: dict[str, str] = {}
    id_to_ensembl: dict[str, str] = {}
    alias_to_ids: dict[str, set[str]] = defaultdict(set)
    prev_to_ids: dict[str, set[str]] = defaultdict(set)

    with path.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        rows = [r for r in reader if r.get("status") == "Approved"]

    for r in rows:
        hgnc_id = r["hgnc_id"]
        symbol = r["symbol"]
        symbol_to_id[symbol] = hgnc_id
        id_to_symbol[hgnc_id] = symbol
        if r.get("entrez_id"):
            id_to_entrez[hgnc_id] = r["entrez_id"]
        if r.get("ensembl_gene_id"):
            id_to_ensembl[hgnc_id] = r["ensembl_gene_id"]
        for alias in _split_multi(r.get("alias_symbol", "")):
            alias_to_ids[alias].add(hgnc_id)
        for prev in _split_multi(r.get("prev_symbol", "")):
            prev_to_ids[prev].add(hgnc_id)

    return HgncTables(
        symbol_to_id=symbol_to_id,
        id_to_symbol=id_to_symbol,
        alias_to_ids={k: frozenset(v) for k, v in alias_to_ids.items()},
        prev_to_ids={k: frozenset(v) for k, v in prev_to_ids.items()},
        id_to_entrez=id_to_entrez,
        id_to_ensembl=id_to_ensembl,
        n_approved_genes=len(rows),
    )


@dataclass(frozen=True)
class ResolvedSymbol:
    query_symbol: str
    match_type: str  # direct | alias | previous | alias_and_previous | ambiguous | unresolved
    hgnc_id: str | None = None
    approved_symbol: str | None = None
    candidate_hgnc_ids: frozenset[str] = field(default_factory=frozenset)


def resolve_symbol(symbol: str, tables: HgncTables) -> ResolvedSymbol:
    """Resolves one symbol against the HGNC tables. A currently-approved
    symbol always wins outright (match_type="direct"), even if the same
    literal string also happens to appear in some other gene's alias/prev
    list - an approved symbol is never ambiguous by definition. Otherwise,
    alias and previous-symbol candidates are pooled before checking for
    ambiguity, since a symbol that is simultaneously an alias of gene A and
    a previous symbol of gene B is exactly as unresolvable as one that's an
    alias of both A and B - the source table it came from doesn't change
    that it points to two different current identities."""
    if symbol in tables.symbol_to_id:
        hgnc_id = tables.symbol_to_id[symbol]
        return ResolvedSymbol(symbol, "direct", hgnc_id, tables.id_to_symbol[hgnc_id])

    alias_ids = tables.alias_to_ids.get(symbol, frozenset())
    prev_ids = tables.prev_to_ids.get(symbol, frozenset())
    candidates = alias_ids | prev_ids

    if len(candidates) == 1:
        hgnc_id = next(iter(candidates))
        if alias_ids and prev_ids:
            match_type = "alias_and_previous"
        elif alias_ids:
            match_type = "alias"
        else:
            match_type = "previous"
        return ResolvedSymbol(symbol, match_type, hgnc_id, tables.id_to_symbol[hgnc_id])

    if len(candidates) > 1:
        return ResolvedSymbol(symbol, "ambiguous", candidate_hgnc_ids=frozenset(candidates))

    return ResolvedSymbol(symbol, "unresolved")


def resolve_symbols(symbols: list[str], tables: HgncTables) -> dict[str, ResolvedSymbol]:
    """Resolves every symbol in `symbols` (deduplicated internally); returns
    a dict keyed by the ORIGINAL input symbol so a caller can always map
    back to exactly what they asked about, regardless of resolution."""
    return {s: resolve_symbol(s, tables) for s in dict.fromkeys(symbols)}
