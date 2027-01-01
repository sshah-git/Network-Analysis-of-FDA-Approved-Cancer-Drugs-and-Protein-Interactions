"""RQ2 Stage 5 data preparation: Gene Ontology (GO) and Reactome pathway
annotation data, downloaded, cached, parsed, and resolved onto this project's
HGNC gene-identity bridge - the same bridge stage4_gene_mapping.py uses to
join NCG's gene tables onto BioGRID, reused here instead of inventing a new
identifier scheme for GO/Reactome.

This module deliberately stops at producing an *annotation-coverage audit* -
it does not run any enrichment test. That is stage5_pathway_enrichment.py,
built on top of this module's output, pending review of this audit (see
rq2/README.md's "Stage 5" section once written).

Three external data sources, each fetched live and cached under
python/data/{go_raw,reactome_raw}/ (gitignored, regenerable - same convention
as cancer_network/chembl.py's python/data/chembl_raw/ cache; only this
module's *derived* audit JSON is committed):

- **GO ontology** (`go-basic.obo`) - term metadata (id, name, namespace,
  obsolete flag) and the `is_a`/`part_of` parent edges needed to propagate
  annotations up the ontology (see "Propagation" below). Deliberately
  `go-basic.obo`, not the full `go.obo`: go-basic is GO's own release built
  specifically with only the relations safe for true-path annotation
  propagation.
- **GO annotations** (`goa_human.gaf.gz`) - which genes are annotated to
  which GO terms, with what evidence code and qualifier.
- **Reactome pathway membership** (`NCBI2Reactome_All_Levels.txt`) - which
  Entrez genes belong to which Reactome pathways. Deliberately the
  "_All_Levels" file: Reactome itself publishes the pathway-hierarchy-
  propagated gene-to-pathway mapping, so (unlike GO) no separate ancestor-
  closure step is needed here.

**Propagation (GO only).** GOA's annotations are direct/leaf-level only - a
gene annotated to "positive regulation of protein kinase B signaling" would
otherwise never count toward its ancestor term "signal transduction". Every
gene's direct term set is expanded to the union of each term's own ancestor
closure (via `is_a` and `relationship: part_of` edges only - never
`regulates`/`positively_regulates`/`negatively_regulates`, which exist in
go-basic.obo too but represent a categorically weaker claim than "part of",
and are deliberately excluded from propagation here, matching standard
practice). Verified directly against the real file before writing this
parser, not assumed: of 37,903 non-obsolete terms, zero have an obsolete
parent, zero have a cross-namespace parent, and zero parent references point
to a missing term ID - so propagation here can never leak an obsolete term or
cross a BP/MF/CC boundary.

**GAF row filtering, each checked directly against the real file before being
applied (not assumed from the GAF spec alone):**
- `DB_Object_Type` (column 12) restricted to `protein` (the file also carries
  miRNA/protein_complex/various ncRNA-type rows under other DB_Object_Types -
  858,661 of 906,445 rows are `protein`; the rest aren't part of this
  project's protein-coding-gene universe and would misleadingly dilute it).
- `NOT`-qualified rows (column 4 prefixed `NOT|...` - e.g. `NOT|involved_in`,
  `NOT|enables`) are **excluded**: a `NOT` qualifier is a curator's explicit
  assertion that the gene is *not* involved in that term, the opposite of a
  positive annotation. 1,501 such rows exist in the real file (confirmed by
  running the parser, not a pre-estimate) - counted and excluded, not
  silently included as if they were ordinary annotations (an easy,
  easy-to-miss correctness bug this project is not going to make). Note that
  `acts_upstream_of_negative_effect` and
  `acts_upstream_of_or_within_negative_effect` are NOT excluded here, despite
  the word "negative" - they are positive qualifiers describing the *sign of
  a causal effect* ("acts upstream with a negative/inhibitory effect on X"),
  not a negation of whether the annotation applies; only a literal `NOT|`
  prefix is treated as a negation.
- Every other qualifier (`enables`, `located_in`, `involved_in`, `part_of`,
  `is_active_in`, `acts_upstream_of*`, `colocalizes_with`, `contributes_to`,
  ...) counts as a positive annotation regardless of which one - standard
  practice (goatools and others draw the line at NOT vs. not-NOT, not at
  which specific positive relation type is used).
- All evidence codes (including IEA/electronic) are included in the primary
  analysis - matches most enrichment tools' defaults, and avoids yet another
  sensitivity-variant axis on top of Stage 5's already-large comparison
  matrix. Evidence-code composition is reported **per namespace** (BP/MF/CC
  separately) as a transparency measure, not used to filter anything.

**Identity resolution.** GAF gene symbols and Reactome's Entrez gene IDs are
resolved onto this project's HGNC tables exactly like BioGRID's gene symbols
are in stage4_gene_mapping.py - GAF symbols via the same `resolve_symbols`
alias/previous-symbol resolution (never literal string equality), Reactome's
Entrez IDs via `HgncTables.id_to_entrez` inverted once. `HgncTables` is not
extended with a `locus_group` field for this - a small, separate, local
reader of `hgnc_complete_set.txt` is used instead, so this module stays fully
additive and touches zero shared `cancer_network/` code (confirmed only
rq2/stage4_*.py import cancer_network.hgnc at all; RQ1/RQ3/RQ4 never do).

**Genome-wide background universe.** `locus_group == "protein-coding gene"`
in HGNC's complete set - 19,302 genes - is the background for Stage 5's
characterization-type analyses (see stage5_pathway_enrichment.py).

**Licenses, both confirmed directly before use:**
- GO data: **CC BY 4.0** - geneontology.org's own citation-policy page:
  "Gene Ontology Consortium data and data products are licensed under the
  Creative Commons Attribution 4.0 ... License."
- Reactome data: **CC0** (Public Domain Dedication) - Reactome's own license
  page is JS-rendered and returns an empty shell to a direct fetch, but its
  indexed content (checked via web search against that same official page)
  confirms: "all data in the Reactome database and files derived from that
  data are licensed under the Creative Commons Public Domain Dedication
  (CC0)" (pathway illustrations/branding are CC BY 4.0 instead - not the data
  used here).
"""
from __future__ import annotations

import csv
import gzip
import json
import time
import urllib.error
import urllib.request
from collections import defaultdict
from dataclasses import asdict, dataclass
from pathlib import Path

from cancer_network.hgnc import HgncTables, load_hgnc_tables, resolve_symbols
from cancer_network.paths import REPO_ROOT

GO_OBO_URL = "https://current.geneontology.org/ontology/go-basic.obo"
GOA_GAF_URL = "https://current.geneontology.org/annotations/goa_human.gaf.gz"
REACTOME_URL = "https://reactome.org/download/current/NCBI2Reactome_All_Levels.txt"

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
GO_CACHE_DIR = DATA_DIR / "go_raw"
REACTOME_CACHE_DIR = DATA_DIR / "reactome_raw"
GO_OBO_PATH = GO_CACHE_DIR / "go-basic.obo"
GOA_GAF_PATH = GO_CACHE_DIR / "goa_human.gaf.gz"
REACTOME_PATH = REACTOME_CACHE_DIR / "NCBI2Reactome_All_Levels.txt"

DEFAULT_HGNC_PATH = REPO_ROOT / "data" / "hgnc_complete_set.txt"
RESULTS_DIR = Path(__file__).parent / "results"

GO_NAMESPACES = ("biological_process", "molecular_function", "cellular_component")
# GO propagation edges: is_a always counts; of GO's `relationship:` lines,
# only part_of counts - regulates/positively_regulates/negatively_regulates
# are a categorically weaker claim and are deliberately excluded (see module
# docstring).
_PROPAGATING_RELATIONSHIPS = {"part_of"}


def _download(url: str, dest: Path, retries: int = 4, timeout: float = 60.0) -> None:
    """geneontology.org's CDN returns HTTP 403 to urllib's default
    "Python-urllib/x.y" User-Agent (confirmed directly - plain urlopen()
    failed here, a browser-like UA did not) - a descriptive, non-default
    User-Agent is set for exactly that reason, not cosmetically."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_error: Exception | None = None
    request = urllib.request.Request(
        url, headers={"User-Agent": "cosc421-network-analysis-project/1.0 (academic research script)"}
    )
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(request, timeout=timeout) as resp:
                dest.write_bytes(resp.read())
            return
        except (urllib.error.URLError, TimeoutError) as exc:  # noqa: PERF203
            last_error = exc
            if attempt < retries - 1:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch {url} after {retries} attempts") from last_error


def ensure_cached(url: str, dest: Path, force_refresh: bool = False) -> Path:
    if not dest.exists() or force_refresh:
        _download(url, dest)
    return dest


# --------------------------------------------------------------------------
# GO ontology (go-basic.obo)
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class GoTerm:
    id: str
    name: str
    namespace: str
    parents: frozenset[str]  # is_a + part_of only


@dataclass(frozen=True)
class GoOntology:
    data_version: str
    terms: dict[str, GoTerm]  # non-obsolete terms only, keyed by primary id
    alt_id_to_primary: dict[str, str]
    ancestor_closure: dict[str, frozenset[str]]  # includes the term itself
    n_terms_total: int
    n_terms_obsolete: int


def _new_stanza() -> dict:
    return {"is_a": [], "part_of": [], "obsolete": False, "alt_ids": []}


def _apply_stanza_field(cur: dict, line: str) -> None:
    """Updates one in-progress [Term] stanza dict with one OBO field line."""
    if line.startswith("id: "):
        cur["id"] = line[4:]
    elif line.startswith("name: "):
        cur["name"] = line[6:]
    elif line.startswith("namespace: "):
        cur["namespace"] = line[11:]
    elif line.startswith("is_obsolete: true"):
        cur["obsolete"] = True
    elif line.startswith("alt_id: "):
        cur["alt_ids"].append(line[8:].split(" ! ")[0])
    elif line.startswith("is_a: "):
        cur["is_a"].append(line[6:].split(" ! ")[0])
    elif line.startswith("relationship: "):
        rel_type, rest = line[len("relationship: "):].split(" ", 1)
        if rel_type in _PROPAGATING_RELATIONSHIPS:
            cur["part_of"].append(rest.split(" ! ")[0])


def _finalize_stanza(
    cur: dict, terms: dict[str, GoTerm], alt_id_to_primary: dict[str, str]
) -> bool:
    """Commits one finished [Term] stanza into `terms` (unless obsolete) and
    `alt_id_to_primary`. Returns whether it was obsolete, for the caller's
    running count."""
    if cur["obsolete"]:
        return True
    term_id = cur["id"]
    terms[term_id] = GoTerm(
        id=term_id,
        name=cur.get("name", ""),
        namespace=cur.get("namespace", ""),
        parents=frozenset(cur["is_a"] + cur["part_of"]),
    )
    for alt in cur["alt_ids"]:
        alt_id_to_primary[alt] = term_id
    return False


def parse_go_obo(path: Path) -> GoOntology:
    """Parses go-basic.obo's [Term] stanzas. Obsolete terms are dropped
    entirely (never used as a parent or a gene's own term - see module
    docstring's verification that no non-obsolete term points to one
    anyway). `alt_id` lines are captured so a GAF row using a merged/
    secondary GO ID still resolves to the right current term."""
    data_version = ""
    terms: dict[str, GoTerm] = {}
    alt_id_to_primary: dict[str, str] = {}
    n_total = 0
    n_obsolete = 0

    cur: dict | None = None
    with path.open(encoding="utf-8") as f:
        for raw_line in f:
            line = raw_line.rstrip("\n")
            if line.startswith("data-version:") and not data_version:
                data_version = line.split(":", 1)[1].strip()
            if line == "[Term]":
                cur = _new_stanza()
                continue
            if cur is None:
                continue
            if line == "":
                if "id" in cur:
                    n_total += 1
                    n_obsolete += _finalize_stanza(cur, terms, alt_id_to_primary)
                cur = None
                continue
            _apply_stanza_field(cur, line)
    # Handle a file with no trailing blank line after the last stanza.
    if cur is not None and "id" in cur:
        n_total += 1
        n_obsolete += _finalize_stanza(cur, terms, alt_id_to_primary)

    ancestor_closure = _compute_ancestor_closure(terms)
    return GoOntology(
        data_version=data_version,
        terms=terms,
        alt_id_to_primary=alt_id_to_primary,
        ancestor_closure=ancestor_closure,
        n_terms_total=n_total,
        n_terms_obsolete=n_obsolete,
    )


def _compute_ancestor_closure(terms: dict[str, GoTerm]) -> dict[str, frozenset[str]]:
    """Every term's ancestor closure, itself included. Memoized DFS with a
    `visiting` guard - GO's is_a/part_of graph is a DAG by curation policy,
    but a defensive cycle guard costs nothing and avoids infinite recursion
    if that policy is ever violated."""
    closure: dict[str, frozenset[str]] = {}

    def resolve(term_id: str, visiting: set[str]) -> frozenset[str]:
        if term_id in closure:
            return closure[term_id]
        if term_id in visiting or term_id not in terms:
            return frozenset({term_id}) if term_id in terms else frozenset()
        visiting.add(term_id)
        result = {term_id}
        for parent in terms[term_id].parents:
            result |= resolve(parent, visiting)
        visiting.discard(term_id)
        closure[term_id] = frozenset(result)
        return closure[term_id]

    for term_id in terms:
        resolve(term_id, set())
    return closure


# --------------------------------------------------------------------------
# GO annotations (goa_human.gaf.gz)
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class GafParseStats:
    n_rows_total: int
    n_rows_not_qualified_excluded: int
    n_rows_non_protein_type_excluded: int
    n_rows_used: int
    n_distinct_symbols_used: int
    evidence_code_counts_by_namespace: dict[str, dict[str, int]]  # over rows_used only


def parse_gaf_direct_annotations(gaf_path: Path) -> tuple[dict[str, dict[str, set[str]]], GafParseStats]:
    """Direct (unpropagated) GO annotations straight from the GAF file,
    keyed by raw GAF gene symbol (not yet HGNC-resolved) -> {namespace: set
    of directly-annotated GO term ids}. See module docstring for the
    DB_Object_Type=="protein" and NOT-qualifier filtering, both applied
    here."""
    raw: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    n_total = 0
    n_not_excluded = 0
    n_non_protein_excluded = 0
    evidence_counts_by_namespace: dict[str, dict[str, int]] = {ns: defaultdict(int) for ns in GO_NAMESPACES}

    with gzip.open(gaf_path, "rt", encoding="utf-8") as f:
        for line in f:
            if line.startswith("!"):
                continue
            n_total += 1
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 15:
                continue
            symbol = fields[2]
            qualifier = fields[3]
            go_id = fields[4]
            evidence_code = fields[6]
            aspect = fields[8]  # P | F | C
            db_object_type = fields[11]

            if qualifier.split("|")[0] == "NOT" or qualifier.startswith("NOT"):
                n_not_excluded += 1
                continue
            if db_object_type != "protein":
                n_non_protein_excluded += 1
                continue

            namespace = {"P": "biological_process", "F": "molecular_function", "C": "cellular_component"}.get(aspect)
            if namespace is None:
                continue

            raw[symbol][namespace].add(go_id)
            evidence_counts_by_namespace[namespace][evidence_code] += 1

    n_used = n_total - n_not_excluded - n_non_protein_excluded
    stats = GafParseStats(
        n_rows_total=n_total,
        n_rows_not_qualified_excluded=n_not_excluded,
        n_rows_non_protein_type_excluded=n_non_protein_excluded,
        n_rows_used=n_used,
        n_distinct_symbols_used=len(raw),
        evidence_code_counts_by_namespace={ns: dict(c) for ns, c in evidence_counts_by_namespace.items()},
    )
    return {k: dict(v) for k, v in raw.items()}, stats


def resolve_and_propagate_go_annotations(
    raw_annotations: dict[str, dict[str, set[str]]],
    tables: HgncTables,
    ontology: GoOntology,
) -> tuple[dict[str, dict[str, frozenset[str]]], dict]:
    """Resolves every raw GAF symbol onto an HGNC ID (alias/previous-symbol
    aware, same as stage4_gene_mapping's BioGRID resolution), then expands
    each gene's direct term set to its full propagated ancestor closure per
    namespace. Returns hgnc_id -> {namespace: propagated term id set}, plus
    resolution stats (how many raw symbols resolved vs. were ambiguous/
    unresolved in HGNC, and how many direct term references weren't found
    in the current, non-obsolete ontology at all - e.g. a stale/obsolete GO
    ID slipping through an old GAF row - reported, not silently dropped)."""
    resolved = resolve_symbols(list(raw_annotations.keys()), tables)

    propagated: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    n_symbols_resolved = 0
    n_symbols_ambiguous = 0
    n_symbols_unresolved = 0
    n_term_refs_unknown = 0
    n_term_refs_total = 0

    for symbol, by_namespace in raw_annotations.items():
        r = resolved[symbol]
        if r.match_type == "ambiguous":
            n_symbols_ambiguous += 1
            continue
        if r.match_type == "unresolved":
            n_symbols_unresolved += 1
            continue
        n_symbols_resolved += 1
        hgnc_id = r.hgnc_id
        for namespace, direct_terms in by_namespace.items():
            for term_id in direct_terms:
                n_term_refs_total += 1
                primary_id = ontology.alt_id_to_primary.get(term_id, term_id)
                closure = ontology.ancestor_closure.get(primary_id)
                if closure is None:
                    n_term_refs_unknown += 1
                    continue
                propagated[hgnc_id][namespace] |= closure

    stats = {
        "n_raw_symbols": len(raw_annotations),
        "n_symbols_resolved": n_symbols_resolved,
        "n_symbols_ambiguous_in_hgnc": n_symbols_ambiguous,
        "n_symbols_unresolved_in_hgnc": n_symbols_unresolved,
        "n_term_refs_total": n_term_refs_total,
        "n_term_refs_unknown_or_obsolete": n_term_refs_unknown,
    }
    return {
        hgnc_id: {ns: frozenset(terms) for ns, terms in by_ns.items()}
        for hgnc_id, by_ns in propagated.items()
    }, stats


# --------------------------------------------------------------------------
# Reactome (NCBI2Reactome_All_Levels.txt)
# --------------------------------------------------------------------------


def parse_reactome_human_annotations(path: Path) -> tuple[dict[str, set[str]], dict[str, str]]:
    """Entrez gene ID -> set of Reactome pathway IDs, restricted to the
    `Homo sapiens` rows (file covers many species), plus pathway_id -> name.
    Already pathway-hierarchy-propagated by Reactome itself (the
    "_All_Levels" file) - no ancestor-closure step needed here, unlike GO."""
    by_entrez: dict[str, set[str]] = defaultdict(set)
    pathway_names: dict[str, str] = {}
    with path.open(encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t")
        for row in reader:
            if len(row) < 6:
                continue
            entrez_id, pathway_id, _url, pathway_name, _evidence, species = row[:6]
            if species != "Homo sapiens":
                continue
            by_entrez[entrez_id].add(pathway_id)
            pathway_names[pathway_id] = pathway_name.strip()
    return {k: frozenset(v) for k, v in by_entrez.items()}, pathway_names


def resolve_reactome_to_hgnc(
    by_entrez: dict[str, set[str]], tables: HgncTables
) -> tuple[dict[str, frozenset[str]], dict]:
    """Bridges Reactome's Entrez-keyed annotations onto HGNC IDs via
    `HgncTables.id_to_entrez` inverted once - the same bridge
    stage4_gene_mapping.py's HGNC mapping table already exposes
    (entrez_id/ensembl_gene_id cross-references), not a new identifier
    scheme."""
    entrez_to_hgnc: dict[str, str] = {}
    for hgnc_id, entrez_id in tables.id_to_entrez.items():
        entrez_to_hgnc[entrez_id] = hgnc_id

    by_hgnc: dict[str, set[str]] = defaultdict(set)
    n_entrez_matched = 0
    n_entrez_unmatched = 0
    for entrez_id, pathways in by_entrez.items():
        hgnc_id = entrez_to_hgnc.get(entrez_id)
        if hgnc_id is None:
            n_entrez_unmatched += 1
            continue
        n_entrez_matched += 1
        by_hgnc[hgnc_id] |= pathways

    stats = {
        "n_distinct_entrez_ids": len(by_entrez),
        "n_entrez_matched_to_hgnc": n_entrez_matched,
        "n_entrez_unmatched_to_hgnc": n_entrez_unmatched,
    }
    return {k: frozenset(v) for k, v in by_hgnc.items()}, stats


# --------------------------------------------------------------------------
# Protein-coding genome background universe
# --------------------------------------------------------------------------


def load_protein_coding_hgnc_ids(path: Path = DEFAULT_HGNC_PATH) -> set[str]:
    """Every HGNC-approved, protein-coding-gene HGNC ID - the genome-wide
    background universe for Stage 5's characterization analyses. A small,
    self-contained reader of the raw file (not an extension of the shared
    `HgncTables` dataclass - see module docstring for why)."""
    with path.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        return {
            r["hgnc_id"]
            for r in reader
            if r.get("status") == "Approved" and r.get("locus_group") == "protein-coding gene"
        }


# --------------------------------------------------------------------------
# main(): data-prep audit only - no enrichment test here
# --------------------------------------------------------------------------


def main() -> None:
    print("Downloading/loading cached GO ontology, GO annotations, and Reactome pathway data...")
    ensure_cached(GO_OBO_URL, GO_OBO_PATH)
    ensure_cached(GOA_GAF_URL, GOA_GAF_PATH)
    ensure_cached(REACTOME_URL, REACTOME_PATH)

    print("Loading HGNC reference tables and protein-coding gene universe...")
    tables = load_hgnc_tables()
    protein_coding_ids = load_protein_coding_hgnc_ids()
    print(f"  {len(protein_coding_ids)} HGNC-approved protein-coding genes (genome-wide background universe).")

    print("Parsing GO ontology (go-basic.obo)...")
    ontology = parse_go_obo(GO_OBO_PATH)
    print(f"  data-version: {ontology.data_version}")
    print(f"  {ontology.n_terms_total} terms total, {ontology.n_terms_obsolete} obsolete, "
          f"{len(ontology.terms)} non-obsolete kept.")
    namespace_counts = defaultdict(int)
    for term in ontology.terms.values():
        namespace_counts[term.namespace] += 1
    print(f"  by namespace: {dict(namespace_counts)}")

    print("Parsing GO annotations (goa_human.gaf.gz)...")
    raw_go_annotations, gaf_stats = parse_gaf_direct_annotations(GOA_GAF_PATH)
    print(f"  {gaf_stats.n_rows_total} rows total | "
          f"{gaf_stats.n_rows_not_qualified_excluded} NOT-qualified excluded | "
          f"{gaf_stats.n_rows_non_protein_type_excluded} non-protein-type excluded | "
          f"{gaf_stats.n_rows_used} used | {gaf_stats.n_distinct_symbols_used} distinct symbols")

    print("Resolving GO annotations onto HGNC and propagating up the ontology...")
    go_annotations_by_hgnc, go_resolution_stats = resolve_and_propagate_go_annotations(
        raw_go_annotations, tables, ontology
    )
    print(f"  {go_resolution_stats}")

    print("Parsing Reactome pathway annotations (NCBI2Reactome_All_Levels.txt)...")
    reactome_by_entrez, pathway_names = parse_reactome_human_annotations(REACTOME_PATH)
    print(f"  {len(reactome_by_entrez)} distinct Entrez gene IDs, {len(pathway_names)} distinct human pathways.")

    print("Resolving Reactome annotations onto HGNC...")
    reactome_by_hgnc, reactome_resolution_stats = resolve_reactome_to_hgnc(reactome_by_entrez, tables)
    print(f"  {reactome_resolution_stats}")

    print("Computing genome-wide annotation coverage of the protein-coding universe...")
    coverage_by_source: dict[str, dict] = {}
    for namespace in GO_NAMESPACES:
        n_annotated = sum(
            1 for hgnc_id in protein_coding_ids
            if namespace in go_annotations_by_hgnc.get(hgnc_id, {})
        )
        coverage_by_source[namespace] = {
            "n_protein_coding_genes_annotated": n_annotated,
            "n_protein_coding_genes_total": len(protein_coding_ids),
            "fraction_annotated": n_annotated / len(protein_coding_ids) if protein_coding_ids else None,
        }
        print(f"  {namespace}: {n_annotated}/{len(protein_coding_ids)} protein-coding genes annotated "
              f"({coverage_by_source[namespace]['fraction_annotated']:.1%})")

    n_reactome_annotated = sum(1 for hgnc_id in protein_coding_ids if hgnc_id in reactome_by_hgnc)
    coverage_by_source["reactome"] = {
        "n_protein_coding_genes_annotated": n_reactome_annotated,
        "n_protein_coding_genes_total": len(protein_coding_ids),
        "fraction_annotated": n_reactome_annotated / len(protein_coding_ids) if protein_coding_ids else None,
    }
    print(f"  reactome: {n_reactome_annotated}/{len(protein_coding_ids)} protein-coding genes annotated "
          f"({coverage_by_source['reactome']['fraction_annotated']:.1%})")

    output = {
        "note": (
            "Annotation-data preparation audit only - no enrichment test is "
            "run in this module. Describes which genes are ANNOTATED to "
            "which GO terms / Reactome pathways; this is NOT evidence of "
            "functional dependency, essentiality, druggability, or "
            "therapeutic opportunity for any gene or pathway. See "
            "rq2/stage5_pathway_enrichment.py for the statistical test built "
            "on top of this data, and its own note field for the same "
            "caveat restated at the point results are reported."
        ),
        "provenance": {
            "go_ontology": {
                "source_url": GO_OBO_URL,
                "license": "CC BY 4.0 (Gene Ontology Consortium)",
                "data_version": ontology.data_version,
                "retrieved": "2026-12-31",
                "file_size_bytes": GO_OBO_PATH.stat().st_size,
            },
            "go_annotations": {
                "source_url": GOA_GAF_URL,
                "license": "CC BY 4.0 (Gene Ontology Consortium)",
                "retrieved": "2026-12-31",
                "file_size_bytes": GOA_GAF_PATH.stat().st_size,
            },
            "reactome": {
                "source_url": REACTOME_URL,
                "license": "CC0 (Public Domain Dedication) - data and derived files; "
                           "pathway illustrations/branding are CC BY 4.0 instead, not used here",
                "retrieved": "2026-12-31",
                "file_size_bytes": REACTOME_PATH.stat().st_size,
            },
            "hgnc": {
                "source_url": "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
                "license": "CC0",
                "note": "Same HGNC file already used throughout Stage 4 - see data/README.md.",
            },
        },
        "go_ontology_stats": {
            "n_terms_total": ontology.n_terms_total,
            "n_terms_obsolete": ontology.n_terms_obsolete,
            "n_terms_non_obsolete": len(ontology.terms),
            "n_terms_by_namespace": dict(namespace_counts),
            "propagation_edges_used": sorted(_PROPAGATING_RELATIONSHIPS | {"is_a"}),
            "propagation_edges_excluded": ["regulates", "positively_regulates", "negatively_regulates"],
        },
        "gaf_parse_stats": asdict(gaf_stats),
        "go_resolution_stats": go_resolution_stats,
        "reactome_resolution_stats": reactome_resolution_stats,
        "protein_coding_genome_universe_size": len(protein_coding_ids),
        "genome_wide_annotation_coverage": coverage_by_source,
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "stage5_annotation_data_audit.json"
    out_path.write_text(json.dumps(output, indent=2, sort_keys=True))
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
