"""RQ2 Stage 4: direct therapeutic coverage of NCG cancer-driver genes.

Answers a narrower, more foundational question than "underserved-region
scanning" (which will ask about network *proximity* to drugged genes, using
the canonicalized graph from stage4_graph_identity.py, once this is
reviewed): of the NCG cancer-driver genes, how many are **directly**
targeted by at least one approved drug, and how many by at least one
investigational drug - kept strictly separate, per this project's standing
rule never to pool the approved and investigational populations.

"Directly targeted" means the drug's own recorded ChEMBL mechanism target
gene symbol and the NCG gene symbol resolve to the *same* HGNC ID - not
literal string equality (for the same reason literal string equality isn't
used in stage4_gene_mapping: HGNC-renamed symbols would otherwise misreport
a targeted gene as uncovered). It is not a network-proximity or "this drug's
target is nearby" claim; only an exact identity match counts.

Two denominators are reported side by side for every coverage statistic,
deliberately, per explicit review: the full NCG gene-set size, and the
subset of that set resolvable to a BioGRID vertex at all (from
stage4_gene_mapping's mapping audit). A gene absent from BioGRID cannot
meaningfully participate in this project's later network-based analyses,
but it can still be a genuine, directly-targeted drug target - "not in
BioGRID" and "not covered by a drug" are different facts, and reporting only
one denominator would blur them.

The three NCG populations, and the canonical/candidate tag within the
sensitivity set, are kept separate throughout - never pooled into one
undifferentiated "cancer driver" coverage number, per the project's
standing rule and the explicit caution that candidate drivers have a
categorically weaker evidence base than canonical ones.

Four drug-target variants are checked separately, matching the union of
distinct target gene symbols recorded in each of the existing
`drug_target_edges_*.csv` files (no new target data - this module only
reads what Stage 1 already produced): `approved_primary`,
`approved_sensitivity_multiprotein`, `investigational_primary`,
`investigational_sensitivity_multiprotein`. The multi-protein variants are
never merged into the single-protein "primary" ones (a drug hitting one
component of a multi-protein complex is a categorically weaker claim of
"targeting" that one gene than hitting it as a single protein) - this
mirrors the variant split every earlier stage in this analysis already uses.

A gene that is ambiguous or unresolved in HGNC is never silently counted as
"not targeted" - it is tracked in its own `undetermined_coverage_genes`
bucket and excluded from both the targeted and untargeted lists, so a
future HGNC update that introduces an ambiguity here would be visible
rather than folded into a negative count. (On the current data, zero NCG
genes are ambiguous or unresolved in HGNC - see stage4_gene_mapping's
audit - so this bucket is empty for every set today.)
"""
from __future__ import annotations

import csv
import json
from dataclasses import asdict, dataclass
from pathlib import Path

from cancer_network.hgnc import HgncTables, load_hgnc_tables, resolve_symbols
from cancer_network.ppi import build_full_ppi_graph, load_human_ppi
from rq2.stage4_gene_mapping import (
    audit_gene_set_against_biogrid,
    build_biogrid_hgnc_index,
    derive_healthy_comparison_set,
    derive_sensitivity_set,
    load_ncg_primary_canonical,
    load_ncg_table_s5,
)

RESULTS_DIR = Path(__file__).parent / "results"

TARGET_EDGE_FILES = {
    "approved_primary": RESULTS_DIR / "drug_target_edges_approved.csv",
    "approved_sensitivity_multiprotein": RESULTS_DIR / "drug_target_edges_approved_multiprotein.csv",
    "investigational_primary": RESULTS_DIR / "drug_target_edges_investigational.csv",
    "investigational_sensitivity_multiprotein": RESULTS_DIR / "drug_target_edges_investigational_multiprotein.csv",
}


def load_target_gene_symbols(path: Path) -> set[str]:
    """Distinct `gene_symbol` values from one of Stage 1's drug-target edge
    tables - the raw ChEMBL-recorded symbol, not yet resolved against HGNC."""
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    return {r["gene_symbol"] for r in rows}


@dataclass(frozen=True)
class CoverageResult:
    gene_set_name: str
    target_variant: str
    n_genes_total: int  # full NCG set size, regardless of BioGRID presence
    n_genes_in_biogrid: int  # subset resolvable to a BioGRID vertex (stage4_gene_mapping)
    n_genes_directly_targeted: int
    n_genes_undetermined_coverage: int  # ambiguous or unresolved in HGNC - not counted either way
    coverage_fraction_of_total: float
    coverage_fraction_of_biogrid_represented: float | None  # None if n_genes_in_biogrid == 0
    targeted_genes: list[str]
    untargeted_genes: list[str]
    undetermined_coverage_genes: list[str]


def compute_coverage(
    gene_set_name: str,
    gene_set: set[str],
    n_genes_in_biogrid: int,
    target_variant: str,
    target_hgnc_index: dict[str, set[str]],
    tables: HgncTables,
) -> CoverageResult:
    resolved = resolve_symbols(sorted(gene_set), tables)
    targeted: list[str] = []
    untargeted: list[str] = []
    undetermined: list[str] = []

    for gene in sorted(gene_set):
        r = resolved[gene]
        if r.match_type in ("ambiguous", "unresolved"):
            undetermined.append(gene)
        elif r.hgnc_id in target_hgnc_index:
            targeted.append(gene)
        else:
            untargeted.append(gene)

    n_total = len(gene_set)
    n_targeted = len(targeted)
    return CoverageResult(
        gene_set_name=gene_set_name,
        target_variant=target_variant,
        n_genes_total=n_total,
        n_genes_in_biogrid=n_genes_in_biogrid,
        n_genes_directly_targeted=n_targeted,
        n_genes_undetermined_coverage=len(undetermined),
        coverage_fraction_of_total=n_targeted / n_total if n_total else 0.0,
        coverage_fraction_of_biogrid_represented=(
            n_targeted / n_genes_in_biogrid if n_genes_in_biogrid else None
        ),
        targeted_genes=targeted,
        untargeted_genes=untargeted,
        undetermined_coverage_genes=undetermined,
    )


def main() -> None:
    print("Loading HGNC reference tables and BioGRID gene-symbol universe...")
    tables = load_hgnc_tables()
    ppi_df = load_human_ppi()
    biogrid_symbols = set(build_full_ppi_graph(ppi_df).vs["name"])
    biogrid_hgnc_index = build_biogrid_hgnc_index(biogrid_symbols, tables)

    print("Loading NCG gene sets...")
    primary_genes = set(load_ncg_primary_canonical().keys())
    s5 = load_ncg_table_s5()
    sensitivity_detail = derive_sensitivity_set(s5)
    sensitivity_canonical_genes = {g for g, tag in sensitivity_detail.items() if tag == "canonical"}
    sensitivity_candidate_genes = {g for g, tag in sensitivity_detail.items() if tag == "candidate"}
    sensitivity_all_genes = set(sensitivity_detail.keys())
    healthy_genes = derive_healthy_comparison_set(s5)

    gene_sets = {
        "primary_canonical": primary_genes,
        "sensitivity_all": sensitivity_all_genes,
        "sensitivity_canonical_only": sensitivity_canonical_genes,
        "sensitivity_candidate_only": sensitivity_candidate_genes,
        "healthy_comparison": healthy_genes,
    }

    print("Computing BioGRID-representation denominator per gene set...")
    n_in_biogrid_by_set = {}
    for name, gene_set in gene_sets.items():
        audit = audit_gene_set_against_biogrid(name, gene_set, tables, biogrid_hgnc_index, biogrid_symbols)
        n_in_biogrid_by_set[name] = audit.n_mapped_to_biogrid_total
        print(f"  {name}: {audit.n_mapped_to_biogrid_total}/{len(gene_set)} in BioGRID")

    print("Loading drug-target gene symbols and resolving against HGNC...")
    target_hgnc_indices = {}
    for variant, path in TARGET_EDGE_FILES.items():
        target_symbols = load_target_gene_symbols(path)
        target_hgnc_indices[variant] = build_biogrid_hgnc_index(target_symbols, tables)
        print(f"  {variant}: {len(target_symbols)} distinct target gene symbols, "
              f"{len(target_hgnc_indices[variant])} distinct HGNC IDs")

    print("Computing direct therapeutic coverage...")
    results: list[CoverageResult] = []
    for gene_set_name, gene_set in gene_sets.items():
        for target_variant, target_hgnc_index in target_hgnc_indices.items():
            result = compute_coverage(
                gene_set_name,
                gene_set,
                n_in_biogrid_by_set[gene_set_name],
                target_variant,
                target_hgnc_index,
                tables,
            )
            results.append(result)
            frac_total = f"{result.coverage_fraction_of_total:.1%}"
            frac_biogrid = (
                f"{result.coverage_fraction_of_biogrid_represented:.1%}"
                if result.coverage_fraction_of_biogrid_represented is not None
                else "n/a"
            )
            print(
                f"  {gene_set_name} x {target_variant}: "
                f"{result.n_genes_directly_targeted}/{result.n_genes_total} total ({frac_total}) | "
                f"{result.n_genes_directly_targeted}/{result.n_genes_in_biogrid} of BioGRID-represented ({frac_biogrid})"
            )

    output = {
        "note": (
            "Direct gene-identity-match coverage only (same HGNC ID as a "
            "recorded drug target) - not a network-proximity or gap "
            "analysis. See module docstring for the two-denominator policy "
            "and the canonical/candidate/healthy population split."
        ),
        "gene_set_sizes": {name: len(gs) for name, gs in gene_sets.items()},
        "gene_set_sizes_in_biogrid": n_in_biogrid_by_set,
        "target_variant_sizes": {
            variant: len(load_target_gene_symbols(path)) for variant, path in TARGET_EDGE_FILES.items()
        },
        "results": [asdict(r) for r in results],
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "stage4_therapeutic_coverage_audit.json"
    out_path.write_text(json.dumps(output, indent=2, sort_keys=True))
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
