"""RQ2 Stage 5: biological-process and pathway over-representation analysis
(ORA) of NCG cancer-driver genes, built on stage5_annotation_data.py's
GO/Reactome annotation data.

**What this module answers, and what it does not.** This tests whether
genes in a given list are *annotated* to particular GO terms / Reactome
pathways more often than chance, against an explicitly-defined background.
A significant result is evidence of **shared biological annotation** among
the genes in that list - nothing here is evidence that a pathway is
functionally dependent on those genes, that it is "therapeutically
underserved," "actionable," or a "drug opportunity." Every output artifact
(this docstring, the audit JSON `note` field, CSV column names, and
rq2/README.md's Stage 5 section) deliberately avoids that language. A
nonsignificant result is not evidence that a process is *absent* from a gene
list either - only that this particular test, against this particular
background, did not detect over-representation.

**Two kinds of analysis, two different backgrounds (see
stage5_annotation_data.py's docstring and the approved Stage 5 plan for the
full rationale):**
- **Characterization** ("what processes are genes in set X annotated to?") -
  background = all HGNC protein-coding genes (19,302) that have >=1
  annotation in that specific source, restricted no further.
- **Contrast** ("do directly-targeted and non-targeted genes within
  population P differ?") - background = population P itself (its
  targeted | untargeted genes, excluding genes ambiguous/unresolved in HGNC -
  `stage4_therapeutic_coverage.compute_coverage`'s own
  `undetermined_coverage_genes` bucket - never the genome).

Every single battery (one population/contrast x one direction x one
annotation source) additionally drops any gene with zero annotations in that
specific source, from both its foreground and its background, before
testing - a gene that was never eligible to appear in any term carries no
information either way (see `n_excluded_no_annotation_in_source` in the
audit JSON, reported for every battery, never silently folded into
"untargeted" or any other category).

**Statistical test.** One-sided hypergeometric ORA
(`scipy.stats.hypergeom.sf(k-1, N, K, n)`), term-size-filtered to
`MIN_TERM_SIZE`-`MAX_TERM_SIZE` background-restricted genes per term
(defaults 5-500: below 5 the test has essentially no resolving power; above
500 a term is near-root-generic and mostly adds multiple-testing burden
without saying anything specific about the gene list). The same absolute
thresholds are used against every background, even though an absolute count
means something different against a 591-gene population background than
against the 19,302-gene genome background - stated explicitly here and in
the README, not silently normalized away.

**Two distinct, explicitly-labeled multiple-testing corrections, never
blended into one number** (final request #1 from plan review):
- `q_value_within_battery` - BH-FDR within one single (analysis, direction,
  annotation-source) battery. This is the primary inferential result every
  headline claim in the README is based on.
- `q_value_primary_family_supplementary` - a second, more conservative BH-FDR
  pass that pools every term p-value from every **primary-tier** analysis
  (C1-C5, X1, X2 - never the secondary/sensitivity analyses X3-X10, which
  stay in their own already-separate family) within one annotation source.
  The primary analyses are not fully independent hypotheses (C3/C4/C5 are
  subsets of C1; X1/X2's "untargeted" side overlaps C2), so this is a
  stricter, supplementary robustness view on top of - never instead of -
  the per-battery primary result. Present only on primary-tier rows.

**Small-group flagging, never suppression** (final request #2): a
foreground group with fewer than `SMALL_GROUP_THRESHOLD` (10) genes still
gets a fully computed p/q value (the formula is well-defined regardless of
n, and omitting a number looks like hiding an awkward result) but is tagged
`inferential_reliability="low_n_descriptive_only"` in every row and called
out explicitly in the README next to that group's results.

**The four-category mutually-exclusive coverage breakdown** (refinement #2):
`approved_only` / `investigational_only` / `both` / `neither`, built by pure
set logic directly from `stage4_therapeutic_coverage.compute_coverage`'s own
existing `targeted_genes`/`untargeted_genes` lists (never new targeting
logic) - see `build_four_category_breakdown`. `neither` is exactly analysis
C2's foreground; `approved_only`/`investigational_only`/`both` are C3/C4/C5.
This is reported, and its sizes logged, **before** any ORA battery runs
(final request #2).

**Annotation-density bias check** (refinement #3): `annotation_coverage_by_group`
reports, for each coverage group and each annotation source, what fraction
of that group has >=1 annotation at all - surfaced as its own diagnostic
table, independent of any ORA battery, so an apparent "enrichment
difference" between groups can be checked against whether one group is
simply less-annotated (a curation artifact) before it is read biologically.

**The 15-analysis x 4-source (GO-BP/MF/CC, Reactome) = 60-battery comparison
matrix** is enumerated in `CHARACTERIZATION_ANALYSES` and `CONTRAST_ANALYSES`
below, exactly matching the approved plan's table (C1-C5, X1-X2 primary;
X3-X10 secondary/sensitivity).
"""
from __future__ import annotations

import csv
import json
from collections import defaultdict
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import matplotlib
import numpy as np
from scipy.stats import false_discovery_control, hypergeom

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from cancer_network.hgnc import HgncTables, load_hgnc_tables, resolve_symbols
from cancer_network.ppi import build_full_ppi_graph, load_human_ppi
from rq2.stage4_gene_mapping import build_biogrid_hgnc_index, build_ncg_gene_sets
from rq2.stage4_therapeutic_coverage import (
    TARGET_EDGE_FILES,
    CoverageResult,
    compute_coverage,
    load_target_gene_symbols,
)
from rq2.stage5_annotation_data import (
    GO_NAMESPACES,
    GO_OBO_PATH,
    GO_OBO_URL,
    GOA_GAF_PATH,
    GOA_GAF_URL,
    REACTOME_PATH,
    REACTOME_URL,
    ensure_cached,
    load_protein_coding_hgnc_ids,
    parse_gaf_direct_annotations,
    parse_go_obo,
    parse_reactome_human_annotations,
    resolve_and_propagate_go_annotations,
    resolve_reactome_to_hgnc,
)

RESULTS_DIR = Path(__file__).parent / "results"
FIGURES_DIR = RESULTS_DIR / "figures"

MIN_TERM_SIZE = 5
MAX_TERM_SIZE = 500
SMALL_GROUP_THRESHOLD = 10
SIGNIFICANCE_THRESHOLD = 0.05

SOURCE_LABELS = {
    "go_bp": "GO Biological Process",
    "go_mf": "GO Molecular Function",
    "go_cc": "GO Cellular Component",
    "reactome": "Reactome",
}

# One figure per primary-tier analysis x source; one hue for single-direction
# (characterization) charts, a validated two-color categorical pair for
# two-direction (contrast) charts (validated via this skill's
# scripts/validate_palette.js - both checks PASS, one WARN on contrast vs.
# surface for the orange, addressed by the direct q-value bar-end labels
# already required by mark spec).
CHARACTERIZATION_COLOR = "#0072B2"
CONTRAST_COLORS = {"targeted": "#0072B2", "untargeted": "#E69F00"}

# The 15-analysis comparison matrix (see module docstring / approved plan).
# Characterizations: (analysis_name, tier, foreground_group_key)
CHARACTERIZATION_ANALYSES = [
    ("C1_primary_canonical_all", "primary", "primary_canonical_all"),
    ("C2_primary_canonical_neither", "primary", "neither"),
    ("C3_primary_canonical_approved_only", "primary", "approved_only"),
    ("C4_primary_canonical_investigational_only", "primary", "investigational_only"),
    ("C5_primary_canonical_both", "primary", "both"),
]
# Contrasts: (analysis_name, tier, population_name, target_variant)
CONTRAST_ANALYSES = [
    ("X1_primary_canonical_approved_primary", "primary", "primary_canonical", "approved_primary"),
    ("X2_primary_canonical_investigational_primary", "primary", "primary_canonical", "investigational_primary"),
    ("X3_sensitivity_all_approved_primary", "secondary", "sensitivity_all", "approved_primary"),
    ("X4_sensitivity_all_investigational_primary", "secondary", "sensitivity_all", "investigational_primary"),
    ("X5_sensitivity_canonical_only_approved_primary", "secondary", "sensitivity_canonical_only", "approved_primary"),
    (
        "X6_sensitivity_canonical_only_investigational_primary",
        "secondary",
        "sensitivity_canonical_only",
        "investigational_primary",
    ),
    ("X7_sensitivity_candidate_only_approved_primary", "secondary", "sensitivity_candidate_only", "approved_primary"),
    (
        "X8_sensitivity_candidate_only_investigational_primary",
        "secondary",
        "sensitivity_candidate_only",
        "investigational_primary",
    ),
    (
        "X9_primary_canonical_approved_multiprotein",
        "secondary",
        "primary_canonical",
        "approved_sensitivity_multiprotein",
    ),
    (
        "X10_primary_canonical_investigational_multiprotein",
        "secondary",
        "primary_canonical",
        "investigational_sensitivity_multiprotein",
    ),
]


# --------------------------------------------------------------------------
# Pure ORA engine
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class OraTermResult:
    term_id: str
    term_name: str
    N: int
    K: int
    n: int
    k: int
    p_value: float
    enrichment_ratio: float
    genes: tuple[str, ...]  # foreground HGNC IDs annotated to this term
    q_value_within_battery: float | None = None
    q_value_primary_family_supplementary: float | None = None


def hypergeometric_ora(
    foreground_ids: frozenset[str],
    background_ids: frozenset[str],
    term_to_genes: dict[str, frozenset[str]],
    term_names: dict[str, str],
    min_term_size: int = MIN_TERM_SIZE,
    max_term_size: int = MAX_TERM_SIZE,
) -> list[OraTermResult]:
    """One-sided hypergeometric ORA of `foreground_ids` against
    `background_ids`, over every term in `term_to_genes` whose
    background-restricted gene count falls in [min_term_size,
    max_term_size]. `foreground_ids` must already be a subset of
    `background_ids` - this is asserted, never silently intersected, so a
    caller bug (a background built without its matching foreground already
    excluded) is caught immediately rather than producing a quietly-wrong
    N/K/n/k."""
    if not foreground_ids <= background_ids:
        raise ValueError(
            f"foreground_ids must be a subset of background_ids - "
            f"{len(foreground_ids - background_ids)} foreground gene(s) are not in the background. "
            "Build the background to already include every eligible foreground gene before calling this."
        )
    N = len(background_ids)
    n = len(foreground_ids)
    if n == 0:
        return []

    results: list[OraTermResult] = []
    for term_id, term_genes in term_to_genes.items():
        bg_genes = term_genes & background_ids
        K = len(bg_genes)
        if K < min_term_size or K > max_term_size:
            continue
        fg_genes = term_genes & foreground_ids
        k = len(fg_genes)
        p = float(hypergeom.sf(k - 1, N, K, n)) if k > 0 else 1.0
        ratio = (k / n) / (K / N) if K > 0 else 0.0
        results.append(
            OraTermResult(
                term_id=term_id,
                term_name=term_names.get(term_id, term_id),
                N=N,
                K=K,
                n=n,
                k=k,
                p_value=p,
                enrichment_ratio=ratio,
                genes=tuple(sorted(fg_genes)),
            )
        )
    return results


def apply_bh_fdr_within_battery(results: list[OraTermResult]) -> list[OraTermResult]:
    """Fills q_value_within_battery - BH-FDR scoped to exactly this one
    battery's tested terms, matching Stage 3/4's `false_discovery_control`
    convention."""
    if not results:
        return results
    q_values = false_discovery_control(np.array([r.p_value for r in results]))
    return [replace(r, q_value_within_battery=float(q)) for r, q in zip(results, q_values)]


def apply_supplementary_family_fdr(
    primary_battery_results: dict[str, list[OraTermResult]],
) -> dict[str, list[OraTermResult]]:
    """Final request #1's supplementary cross-analysis correction: pools
    every term p-value across every key in `primary_battery_results`
    (expected to be exactly the primary-tier batteries for one annotation
    source - never secondary/sensitivity batteries) and BH-FDR-corrects them
    together, filling q_value_primary_family_supplementary. Returns new
    lists; does not mutate the input."""
    flat_index: list[tuple[str, int]] = []
    flat_p: list[float] = []
    for battery_key, results in primary_battery_results.items():
        for i, r in enumerate(results):
            flat_index.append((battery_key, i))
            flat_p.append(r.p_value)
    if not flat_p:
        return {k: list(v) for k, v in primary_battery_results.items()}

    q_values = false_discovery_control(np.array(flat_p))
    updated: dict[str, list[OraTermResult]] = {k: list(v) for k, v in primary_battery_results.items()}
    for (battery_key, i), q in zip(flat_index, q_values):
        updated[battery_key][i] = replace(updated[battery_key][i], q_value_primary_family_supplementary=float(q))
    return updated


def build_term_to_genes_index(gene_to_terms: dict[str, frozenset[str]]) -> dict[str, frozenset[str]]:
    """Inverts a gene -> terms annotation map into term -> genes, once per
    annotation source (genome-wide) - every battery then intersects a
    term's full gene set with whatever background that battery uses,
    rather than rebuilding this index 60 times."""
    index: dict[str, set[str]] = defaultdict(set)
    for gene, terms in gene_to_terms.items():
        for term in terms:
            index[term].add(gene)
    return {term: frozenset(genes) for term, genes in index.items()}


# --------------------------------------------------------------------------
# Population / coverage-group builders (reusing Stage 4's definitions)
# --------------------------------------------------------------------------


def to_hgnc_ids(gene_symbols, tables: HgncTables) -> set[str]:
    """Resolves a collection of raw gene symbols (e.g. a CoverageResult's
    targeted_genes/untargeted_genes) onto HGNC IDs - the join key Stage 5's
    annotation indices are keyed by. Ambiguous/unresolved symbols are
    dropped defensively (none are expected here: compute_coverage already
    routes those into its own undetermined_coverage_genes bucket and never
    into targeted_genes/untargeted_genes)."""
    resolved = resolve_symbols(list(gene_symbols), tables)
    return {r.hgnc_id for r in resolved.values() if r.hgnc_id is not None}


def build_four_category_breakdown(
    approved_coverage: CoverageResult,
    investigational_coverage: CoverageResult,
    tables: HgncTables,
) -> dict[str, set[str]]:
    """The refinement-#2 mutually-exclusive four-category breakdown of the
    primary_canonical (591-gene) population, built by pure set logic over
    compute_coverage's own targeted/untargeted lists - no new targeting
    logic. `both_resolved` requires a definite (targeted-or-untargeted) call
    in BOTH batteries, so a gene ambiguous/unresolved in either one is
    excluded from all four categories rather than silently miscounted. The
    four resulting sets partition `both_resolved` exactly (asserted by the
    caller in main(), not just assumed here)."""
    appr_t = to_hgnc_ids(approved_coverage.targeted_genes, tables)
    appr_u = to_hgnc_ids(approved_coverage.untargeted_genes, tables)
    inv_t = to_hgnc_ids(investigational_coverage.targeted_genes, tables)
    inv_u = to_hgnc_ids(investigational_coverage.untargeted_genes, tables)
    both_resolved = (appr_t | appr_u) & (inv_t | inv_u)
    return {
        "approved_only": (appr_t & both_resolved) - inv_t,
        "investigational_only": (inv_t & both_resolved) - appr_t,
        "both": appr_t & inv_t & both_resolved,
        "neither": appr_u & inv_u & both_resolved,
    }


def annotation_coverage_by_group(
    groups: dict[str, set[str]], annotated_gene_sets: dict[str, set[str]]
) -> dict[str, dict]:
    """Refinement #3's bias-check diagnostic: for each named group of HGNC
    IDs, what fraction has >=1 annotation in each annotation source -
    independent of any specific ORA battery, so annotation-density bias
    (e.g. untargeted genes being systematically less-annotated than
    targeted ones) is visible before any enrichment result is read
    biologically."""
    out: dict[str, dict] = {}
    for group_name, gene_ids in groups.items():
        row: dict = {"n_genes": len(gene_ids)}
        for source_name, annotated in annotated_gene_sets.items():
            n_annotated = len(gene_ids & annotated)
            row[f"n_annotated_{source_name}"] = n_annotated
            row[f"fraction_annotated_{source_name}"] = n_annotated / len(gene_ids) if gene_ids else None
        out[group_name] = row
    return out


# --------------------------------------------------------------------------
# Annotation-source loading (reuses stage5_annotation_data's parsers)
# --------------------------------------------------------------------------


def load_annotation_sources(tables: HgncTables) -> dict[str, tuple[dict[str, frozenset[str]], dict[str, str]]]:
    """Downloads/caches and parses GO + Reactome exactly as
    stage5_annotation_data.main() does, but returns the gene->terms maps and
    term-name lookups themselves (that module's own main() only writes an
    audit JSON, it returns nothing) - keyed `go_bp`/`go_mf`/`go_cc`/
    `reactome`, each (gene_to_terms, term_names)."""
    ensure_cached(GO_OBO_URL, GO_OBO_PATH)
    ensure_cached(GOA_GAF_URL, GOA_GAF_PATH)
    ensure_cached(REACTOME_URL, REACTOME_PATH)

    ontology = parse_go_obo(GO_OBO_PATH)
    raw_go_annotations, _gaf_stats = parse_gaf_direct_annotations(GOA_GAF_PATH)
    go_annotations_by_hgnc, _go_resolution_stats = resolve_and_propagate_go_annotations(
        raw_go_annotations, tables, ontology
    )
    go_term_names = {term_id: term.name for term_id, term in ontology.terms.items()}

    reactome_by_entrez, reactome_pathway_names = parse_reactome_human_annotations(REACTOME_PATH)
    reactome_by_hgnc, _reactome_resolution_stats = resolve_reactome_to_hgnc(reactome_by_entrez, tables)

    namespace_to_source = {
        "biological_process": "go_bp",
        "molecular_function": "go_mf",
        "cellular_component": "go_cc",
    }
    sources: dict[str, tuple[dict[str, frozenset[str]], dict[str, str]]] = {}
    for namespace, source_key in namespace_to_source.items():
        gene_to_terms = {
            hgnc_id: by_ns[namespace] for hgnc_id, by_ns in go_annotations_by_hgnc.items() if namespace in by_ns
        }
        sources[source_key] = (gene_to_terms, go_term_names)
    sources["reactome"] = (dict(reactome_by_hgnc), reactome_pathway_names)
    return sources


# --------------------------------------------------------------------------
# Figures
# --------------------------------------------------------------------------


def _wrap_label(text: str, width: int = 55) -> str:
    words = text.split()
    lines, current = [], ""
    for word in words:
        if len(current) + len(word) + 1 > width:
            lines.append(current)
            current = word
        else:
            current = f"{current} {word}".strip()
    if current:
        lines.append(current)
    return "\n".join(lines)


def render_characterization_figure(
    analysis_name: str, source_key: str, results: list[OraTermResult], out_path: Path
) -> bool:
    """One horizontal bar chart, top 15 terms by q_value_within_battery,
    single hue (one series - no legend needed). Skipped (returns False) if
    nothing reaches q<0.05, per the agreed visualization scope."""
    significant = sorted(
        (r for r in results if r.q_value_within_battery is not None and r.q_value_within_battery < SIGNIFICANCE_THRESHOLD),
        key=lambda r: r.q_value_within_battery,
    )[:15]
    if not significant:
        return False
    significant = list(reversed(significant))  # smallest q at top of chart

    labels = [_wrap_label(r.term_name) for r in significant]
    values = [-np.log10(r.q_value_within_battery) for r in significant]
    fig, ax = plt.subplots(figsize=(9, max(3, 0.4 * len(significant) + 1)))
    bars = ax.barh(labels, values, color=CHARACTERIZATION_COLOR, height=0.6)
    for bar, r in zip(bars, significant):
        ax.text(
            bar.get_width() + 0.05, bar.get_y() + bar.get_height() / 2,
            f"q={r.q_value_within_battery:.2g}", va="center", fontsize=8, color="#333333",
        )
    ax.set_xlabel("-log10(q-value, within-battery BH-FDR)")
    ax.set_title(f"{analysis_name} | {SOURCE_LABELS[source_key]}", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="y", labelsize=8)
    ax.grid(axis="x", color="#e0e0e0", linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    return True


def render_contrast_figure(
    analysis_name: str,
    source_key: str,
    targeted_results: list[OraTermResult],
    untargeted_results: list[OraTermResult],
    out_path: Path,
) -> bool:
    """One horizontal bar chart per contrast analysis x source, combining
    both directions: top 15 terms overall by q_value_within_battery, bars
    colored by which direction (targeted-enriched vs. untargeted-enriched) -
    a genuine two-series categorical chart, colors validated via this
    skill's validate_palette.js (PASS on lightness/chroma/CVD separation;
    the contrast-vs-surface WARN on the orange is addressed by the direct
    q-value labels already on every bar). Skipped if nothing reaches
    q<0.05 in either direction."""
    tagged = [(r, "targeted") for r in targeted_results] + [(r, "untargeted") for r in untargeted_results]
    significant = sorted(
        (
            (r, direction)
            for r, direction in tagged
            if r.q_value_within_battery is not None and r.q_value_within_battery < SIGNIFICANCE_THRESHOLD
        ),
        key=lambda pair: pair[0].q_value_within_battery,
    )[:15]
    if not significant:
        return False
    significant = list(reversed(significant))

    labels = [_wrap_label(r.term_name) for r, _ in significant]
    values = [-np.log10(r.q_value_within_battery) for r, _ in significant]
    colors = [CONTRAST_COLORS[direction] for _, direction in significant]
    fig, ax = plt.subplots(figsize=(9, max(3, 0.4 * len(significant) + 1)))
    bars = ax.barh(labels, values, color=colors, height=0.6)
    for bar, (r, _direction) in zip(bars, significant):
        ax.text(
            bar.get_width() + 0.05, bar.get_y() + bar.get_height() / 2,
            f"q={r.q_value_within_battery:.2g}", va="center", fontsize=8, color="#333333",
        )
    ax.set_xlabel("-log10(q-value, within-battery BH-FDR)")
    ax.set_title(f"{analysis_name} | {SOURCE_LABELS[source_key]}", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="y", labelsize=8)
    ax.grid(axis="x", color="#e0e0e0", linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)
    handles = [
        plt.Rectangle((0, 0), 1, 1, color=CONTRAST_COLORS["targeted"]),
        plt.Rectangle((0, 0), 1, 1, color=CONTRAST_COLORS["untargeted"]),
    ]
    ax.legend(handles, ["enriched in targeted", "enriched in untargeted"], loc="lower right", fontsize=8, frameon=False)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    return True


# --------------------------------------------------------------------------
# Orchestration
# --------------------------------------------------------------------------


def main() -> None:
    print("Loading HGNC reference tables, BioGRID universe, and NCG gene sets...")
    tables = load_hgnc_tables()
    ppi_df = load_human_ppi()
    biogrid_symbols = set(build_full_ppi_graph(ppi_df).vs["name"])
    biogrid_hgnc_index = build_biogrid_hgnc_index(biogrid_symbols, tables)
    gene_sets = build_ncg_gene_sets()

    print("Loading drug-target gene symbols and resolving against HGNC...")
    target_hgnc_indices = {}
    for variant, path in TARGET_EDGE_FILES.items():
        target_symbols = load_target_gene_symbols(path)
        target_hgnc_indices[variant] = build_biogrid_hgnc_index(target_symbols, tables)

    print("Computing Stage 4 therapeutic-coverage splits needed for Stage 5's populations...")
    coverage_cache: dict[tuple[str, str], CoverageResult] = {}
    needed_population_variants = (
        [("primary_canonical", v) for v in TARGET_EDGE_FILES]
        + [
            (pop, variant)
            for pop in ("sensitivity_all", "sensitivity_canonical_only", "sensitivity_candidate_only")
            for variant in ("approved_primary", "investigational_primary")
        ]
    )
    for population_name, target_variant in needed_population_variants:
        coverage_cache[(population_name, target_variant)] = compute_coverage(
            population_name,
            gene_sets[population_name],
            biogrid_symbols,
            biogrid_hgnc_index,
            target_variant,
            target_hgnc_indices[target_variant],
            tables,
        )

    print("Building the four mutually-exclusive canonical coverage categories (refinement #2)...")
    categories = build_four_category_breakdown(
        coverage_cache[("primary_canonical", "approved_primary")],
        coverage_cache[("primary_canonical", "investigational_primary")],
        tables,
    )
    total_partitioned = sum(len(g) for g in categories.values())
    overlap_check = set()
    for g in categories.values():
        overlap_check |= g
    assert sum(len(g) for g in categories.values()) == len(overlap_check), (
        "four-category breakdown must be mutually exclusive - overlap detected"
    )
    print(
        f"  approved_only={len(categories['approved_only'])} "
        f"investigational_only={len(categories['investigational_only'])} "
        f"both={len(categories['both'])} neither={len(categories['neither'])} "
        f"(partitioned total={total_partitioned} of primary_canonical's 591)"
    )
    for name, group in categories.items():
        if len(group) < SMALL_GROUP_THRESHOLD:
            print(f"  NOTE: '{name}' has only {len(group)} genes - below the {SMALL_GROUP_THRESHOLD}-gene "
                  f"threshold. Its ORA results will be tagged low_n_descriptive_only, not suppressed.")

    primary_canonical_ids = to_hgnc_ids(gene_sets["primary_canonical"], tables)
    characterization_groups = {"primary_canonical_all": primary_canonical_ids, **categories}

    print("Loading GO/Reactome annotation sources (downloads cached)...")
    sources = load_annotation_sources(tables)
    term_index_by_source = {key: build_term_to_genes_index(g2t) for key, (g2t, _names) in sources.items()}
    annotated_genes_by_source = {key: set(g2t.keys()) for key, (g2t, _names) in sources.items()}
    term_names_by_source = {key: names for key, (_g2t, names) in sources.items()}

    protein_coding_ids = load_protein_coding_hgnc_ids()

    print("Annotation coverage by targeting-status group (bias-check diagnostic, refinement #3)...")
    bias_check_groups = dict(characterization_groups)
    bias_check_groups["approved_targeted"] = to_hgnc_ids(
        coverage_cache[("primary_canonical", "approved_primary")].targeted_genes, tables
    )
    bias_check_groups["approved_untargeted"] = to_hgnc_ids(
        coverage_cache[("primary_canonical", "approved_primary")].untargeted_genes, tables
    )
    bias_check_groups["investigational_targeted"] = to_hgnc_ids(
        coverage_cache[("primary_canonical", "investigational_primary")].targeted_genes, tables
    )
    bias_check_groups["investigational_untargeted"] = to_hgnc_ids(
        coverage_cache[("primary_canonical", "investigational_primary")].untargeted_genes, tables
    )
    coverage_by_group = annotation_coverage_by_group(bias_check_groups, annotated_genes_by_source)
    for name, row in coverage_by_group.items():
        fracs = ", ".join(f"{k.split('_', 2)[-1]}={v:.0%}" for k, v in row.items() if k.startswith("fraction_") and v is not None)
        print(f"  {name} (n={row['n_genes']}): {fracs}")

    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    rows_by_source: dict[str, list[dict]] = {key: [] for key in sources}
    battery_summaries: list[dict] = []
    primary_results_for_supplementary: dict[str, dict[str, list[OraTermResult]]] = {key: {} for key in sources}
    n_figures_written = 0

    print("\nRunning characterization analyses (C1-C5)...")
    for analysis_name, tier, group_key in CHARACTERIZATION_ANALYSES:
        foreground_raw = characterization_groups[group_key]
        for source_key in sources:
            eligible_background = frozenset(protein_coding_ids & annotated_genes_by_source[source_key])
            foreground = frozenset(foreground_raw & eligible_background)
            n_excluded_no_annotation = len(foreground_raw) - len(foreground)

            results = hypergeometric_ora(
                foreground, eligible_background, term_index_by_source[source_key], term_names_by_source[source_key]
            )
            results = apply_bh_fdr_within_battery(results)
            reliability = "low_n_descriptive_only" if len(foreground) < SMALL_GROUP_THRESHOLD else "standard"

            if tier == "primary":
                primary_results_for_supplementary[source_key][f"{analysis_name}__foreground"] = results

            n_sig = sum(1 for r in results if r.q_value_within_battery is not None and r.q_value_within_battery < SIGNIFICANCE_THRESHOLD)
            battery_summaries.append({
                "analysis_name": analysis_name, "tier": tier, "kind": "characterization", "direction": "foreground",
                "annotation_source": source_key, "N": len(eligible_background), "n": len(foreground),
                "n_excluded_no_annotation_in_source": n_excluded_no_annotation, "n_terms_tested": len(results),
                "n_significant_within_battery_q05": n_sig, "inferential_reliability": reliability,
            })
            for r in results:
                rows_by_source[source_key].append(_result_to_row(analysis_name, tier, "foreground", reliability, r, tables))

            if tier == "primary":
                out_path = FIGURES_DIR / f"stage5_{analysis_name}_{source_key}.png"
                if render_characterization_figure(analysis_name, source_key, results, out_path):
                    n_figures_written += 1
        print(f"  {analysis_name}: n={len(foreground_raw)} across sources (see audit JSON for per-source N/n/k)")

    print("\nRunning contrast analyses (X1-X10)...")
    for analysis_name, tier, population_name, target_variant in CONTRAST_ANALYSES:
        coverage = coverage_cache[(population_name, target_variant)]
        targeted_raw = to_hgnc_ids(coverage.targeted_genes, tables)
        untargeted_raw = to_hgnc_ids(coverage.untargeted_genes, tables)
        population_background_raw = targeted_raw | untargeted_raw

        for source_key in sources:
            eligible_background = frozenset(population_background_raw & annotated_genes_by_source[source_key])
            targeted_fg = frozenset(targeted_raw & eligible_background)
            untargeted_fg = frozenset(untargeted_raw & eligible_background)
            n_excluded_no_annotation = len(population_background_raw) - len(eligible_background)

            direction_results: dict[str, list[OraTermResult]] = {}
            for direction, fg in (("targeted", targeted_fg), ("untargeted", untargeted_fg)):
                results = hypergeometric_ora(
                    fg, eligible_background, term_index_by_source[source_key], term_names_by_source[source_key]
                )
                results = apply_bh_fdr_within_battery(results)
                direction_results[direction] = results
                reliability = "low_n_descriptive_only" if len(fg) < SMALL_GROUP_THRESHOLD else "standard"

                if tier == "primary":
                    primary_results_for_supplementary[source_key][f"{analysis_name}__{direction}"] = results

                n_sig = sum(1 for r in results if r.q_value_within_battery is not None and r.q_value_within_battery < SIGNIFICANCE_THRESHOLD)
                battery_summaries.append({
                    "analysis_name": analysis_name, "tier": tier, "kind": "contrast", "direction": direction,
                    "annotation_source": source_key, "N": len(eligible_background), "n": len(fg),
                    "n_excluded_no_annotation_in_source": n_excluded_no_annotation,
                    "n_excluded_undetermined_in_hgnc": coverage.n_genes_undetermined_coverage,
                    "n_terms_tested": len(results), "n_significant_within_battery_q05": n_sig,
                    "inferential_reliability": reliability,
                })
                for r in results:
                    rows_by_source[source_key].append(_result_to_row(analysis_name, tier, direction, reliability, r, tables))

            if tier == "primary":
                out_path = FIGURES_DIR / f"stage5_{analysis_name}_{source_key}.png"
                if render_contrast_figure(
                    analysis_name, source_key, direction_results["targeted"], direction_results["untargeted"], out_path
                ):
                    n_figures_written += 1
        print(f"  {analysis_name}: targeted n={len(targeted_raw)}, untargeted n={len(untargeted_raw)} "
              f"(population={population_name}, variant={target_variant})")

    print("\nApplying final request #1's supplementary cross-analysis BH-FDR (primary tier, per source)...")
    for source_key, battery_dict in primary_results_for_supplementary.items():
        updated = apply_supplementary_family_fdr(battery_dict)
        for row in rows_by_source[source_key]:
            if row["tier"] != "primary":
                continue
            battery_key = f"{row['analysis_name']}__{row['direction']}"
            for r in updated.get(battery_key, []):
                if r.term_id == row["term_id"]:
                    row["q_value_primary_family_supplementary"] = r.q_value_primary_family_supplementary
                    break

    print(f"\nWriting {n_figures_written} figure(s) to {FIGURES_DIR}...")

    print("Writing enrichment CSVs...")
    for source_key, rows in rows_by_source.items():
        out_path = RESULTS_DIR / f"stage5_enrichment_{source_key}.csv"
        _write_csv(out_path, rows)
        print(f"  {out_path}: {len(rows)} rows")

    print("Writing gene-to-pathway membership CSVs...")
    all_population_ids = primary_canonical_ids | to_hgnc_ids(gene_sets["sensitivity_all"], tables)
    for source_key, (gene_to_terms, term_names) in sources.items():
        out_path = RESULTS_DIR / f"stage5_gene_pathway_membership_{source_key}.csv"
        membership_rows = []
        for gene_id in sorted(all_population_ids):
            for term_id in sorted(gene_to_terms.get(gene_id, frozenset())):
                membership_rows.append({
                    "gene_symbol": tables.id_to_symbol.get(gene_id, gene_id),
                    "hgnc_id": gene_id,
                    "term_id": term_id,
                    "term_name": term_names.get(term_id, term_id),
                })
        _write_csv(out_path, membership_rows)
        print(f"  {out_path}: {len(membership_rows)} rows")

    print("Writing annotation-coverage-by-targeting-status CSV...")
    coverage_csv_rows = [{"group_name": name, **row} for name, row in coverage_by_group.items()]
    _write_csv(RESULTS_DIR / "stage5_annotation_coverage_by_targeting_status.csv", coverage_csv_rows)

    print("Writing enrichment audit JSON...")
    output = {
        "note": (
            "Over-representation analysis (ORA) of GO/Reactome annotation "
            "membership among NCG cancer-driver gene lists. A significant "
            "result means the listed genes are ANNOTATED to a term more "
            "often than the background would predict - it is NOT evidence "
            "of functional dependency, essentiality, druggability, or "
            "therapeutic opportunity for that term or any gene in it. A "
            "nonsignificant result is not evidence that a process is absent "
            "from a gene list. See module docstring for the full "
            "characterization-vs-contrast background policy and the two "
            "separate multiple-testing correction families."
        ),
        "min_term_size": MIN_TERM_SIZE,
        "max_term_size": MAX_TERM_SIZE,
        "small_group_threshold": SMALL_GROUP_THRESHOLD,
        "significance_threshold_q": SIGNIFICANCE_THRESHOLD,
        "four_category_breakdown": {
            name: {"n_genes": len(ids), "genes": sorted(tables.id_to_symbol.get(i, i) for i in ids)}
            for name, ids in categories.items()
        },
        "annotation_coverage_by_group": coverage_by_group,
        "protein_coding_genome_universe_size": len(protein_coding_ids),
        "battery_summaries": battery_summaries,
        "n_figures_written": n_figures_written,
    }
    out_path = RESULTS_DIR / "stage5_enrichment_audit.json"
    out_path.write_text(json.dumps(output, indent=2, sort_keys=True))
    print(f"\nWrote {out_path}")


def _result_to_row(
    analysis_name: str, tier: str, direction: str, reliability: str, r: OraTermResult, tables: HgncTables
) -> dict:
    is_significant = r.q_value_within_battery is not None and r.q_value_within_battery < SIGNIFICANCE_THRESHOLD
    gene_symbols = [tables.id_to_symbol.get(g, g) for g in r.genes] if is_significant else []
    return {
        "analysis_name": analysis_name,
        "tier": tier,
        "direction": direction,
        "term_id": r.term_id,
        "term_name": r.term_name,
        "N": r.N,
        "K": r.K,
        "n": r.n,
        "k": r.k,
        "enrichment_ratio": r.enrichment_ratio,
        "p_value": r.p_value,
        "q_value_within_battery": r.q_value_within_battery,
        "q_value_primary_family_supplementary": r.q_value_primary_family_supplementary,
        "inferential_reliability": reliability,
        "genes": "|".join(gene_symbols),
    }


def _write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("")
        return
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
