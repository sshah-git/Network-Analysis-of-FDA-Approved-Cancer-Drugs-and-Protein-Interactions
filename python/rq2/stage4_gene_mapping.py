"""RQ2 Stage 4 data preparation: NCG driver-gene sets and their HGNC-mediated
mapping onto this project's BioGRID gene-symbol universe.

This module deliberately stops at producing a *mapping audit* - it does not
compute any underserved-region coverage or gap statistic. That is the next
step, pending review of this audit (see rq2/README.md's "Stage 4" section).

Three gene sets are extracted from the NCG 2022 published workbooks
(data/ncg_2022_table_s3_canonical_drivers.xlsx,
data/ncg_2022_table_s5_candidate_and_canonical_drivers.xlsx - see
data/README.md for full provenance) and kept separate throughout, per the
project's standing instruction never to pool populations that were
deliberately kept distinct:

- PRIMARY: the 591 canonical cancer drivers in Table S3. These are genes
  with literature/curation support as drivers of cancer - NOT a claim that
  they are experimentally validated drug targets, and NOT all equally
  well-established (role annotation varies: Oncogene/Tumour
  Suppressor/Dual Role/Unclassified/Conflicting, see n_by_mode_of_action).
- SENSITIVITY: the 3,177 candidate-or-canonical cancer drivers in Table S5,
  canonical/candidate annotation kept as a per-gene tag (never collapsed
  into one undifferentiated list) - candidate drivers have a categorically
  weaker evidence base than canonical ones and must not be described as
  equally established.
- HEALTHY-COMPARISON: 95 genes with any "healthy driver" (non-malignant
  clonal expansion) annotation in Table S5 - kept as a separate comparison
  group, never classified as cancer drivers, per the project's reasoning
  that this lets a later analysis ask whether some network property is
  about somatic clonal expansion generally rather than cancer specifically.

Why gene-symbol string equality against BioGRID is not enough: HGNC renames
gene symbols over time (a gene's old symbol moves to `prev_symbol`, and some
symbols are recorded only as an `alias_symbol`). A direct audit (see
rq2/README.md) found BioGRID's own gene-symbol column uses outdated symbols
for a meaningful fraction of genes relevant here - e.g. the entire 2020-era
histone/septin HGNC renaming - while NCG's tables already use current HGNC
symbols. Treating those as "not covered by BioGRID" would be wrong, not just
imprecise. cancer_network.hgnc resolves both NCG's and BioGRID's gene symbols
independently against the official HGNC reference and joins them on the
stable HGNC ID, never on the literal string, and never via fuzzy matching -
see that module's docstring for the exact match-type taxonomy.
"""
from __future__ import annotations

import json
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from pathlib import Path

import openpyxl

from cancer_network.hgnc import HgncTables, ResolvedSymbol, load_hgnc_tables, resolve_symbols
from cancer_network.paths import REPO_ROOT
from cancer_network.ppi import build_full_ppi_graph, load_human_ppi

NCG_TABLE_S3_PATH = REPO_ROOT / "data" / "ncg_2022_table_s3_canonical_drivers.xlsx"
NCG_TABLE_S5_PATH = REPO_ROOT / "data" / "ncg_2022_table_s5_candidate_and_canonical_drivers.xlsx"
RESULTS_DIR = Path(__file__).parent / "results"


def load_ncg_primary_canonical(path=NCG_TABLE_S3_PATH) -> dict[str, dict]:
    """Table S3's 591 canonical cancer drivers. Returns gene_symbol ->
    {"mode_of_action": str, "n_literature_sources": int} - the role
    annotation is carried along specifically so a caller can report it
    rather than treat every canonical driver as interchangeable."""
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    rows = list(wb["Table S3"].iter_rows(values_only=True))
    data_rows = [r for r in rows[5:] if r[0]]
    out = {}
    for r in data_rows:
        symbol, vogelstein, saito, cgc, mode_of_action = r[0], r[1], r[2], r[3], r[4]
        n_sources = sum(1 for v in (vogelstein, saito, cgc) if v == "YES")
        out[symbol] = {"mode_of_action": mode_of_action, "n_literature_sources": n_sources}
    return out


def load_ncg_table_s5(path=NCG_TABLE_S5_PATH) -> dict[str, str]:
    """Table S5's full 3,185 rows. Returns gene_symbol -> raw driver
    annotation string exactly as NCG wrote it (e.g. "candidate cancer",
    "canonical cancer and healthy") - callers should derive the
    sensitivity/healthy subsets from this, not re-parse the workbook."""
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    rows = list(wb["Table S5"].iter_rows(values_only=True))
    data_rows = [r for r in rows[5:] if r[0]]
    return {r[0]: r[1] for r in data_rows}


def derive_sensitivity_set(table_s5: dict[str, str]) -> dict[str, str]:
    """Every gene with a cancer-driver annotation (canonical or candidate),
    tagged by which one - 3,177 genes. Never collapses the two into one
    undifferentiated "cancer driver" list: candidate drivers have
    categorically weaker evidence than canonical ones."""
    out = {}
    for gene, annotation in table_s5.items():
        if "cancer" in annotation:
            out[gene] = "canonical" if annotation.startswith("canonical") else "candidate"
    return out


def derive_healthy_comparison_set(table_s5: dict[str, str]) -> set[str]:
    """Every gene with any 'healthy' component in its annotation - 95 genes,
    including the 87 that are ALSO cancer drivers (kept in this set too;
    callers doing a cancer-vs-healthy comparison should be aware of this
    overlap, not assume the two sets are disjoint - see the mapping audit's
    overlap report)."""
    return {gene for gene, annotation in table_s5.items() if "healthy" in annotation}


def build_ncg_gene_sets() -> dict[str, set[str]]:
    """The 6 NCG gene-set groupings used throughout Stage 4, loaded fresh
    from the workbooks every time (not cached to a file) so every caller
    sees the same, currently-correct split. The healthy-driver set is not
    an independent "no cancer-driver annotation" comparison group - 87 of
    its 95 genes also carry a primary or sensitivity cancer-driver
    annotation, and only 8 are healthy-only - so it is split here into
    `healthy_only` and `healthy_overlap_with_cancer_driver` rather than
    exposed as one combined set (see stage4_therapeutic_coverage's module
    docstring for why this distinction matters)."""
    primary_genes = set(load_ncg_primary_canonical().keys())
    s5 = load_ncg_table_s5()
    sensitivity_detail = derive_sensitivity_set(s5)
    sensitivity_canonical_genes = {g for g, tag in sensitivity_detail.items() if tag == "canonical"}
    sensitivity_candidate_genes = {g for g, tag in sensitivity_detail.items() if tag == "candidate"}
    sensitivity_all_genes = set(sensitivity_detail.keys())
    healthy_genes = derive_healthy_comparison_set(s5)
    cancer_driver_genes = primary_genes | sensitivity_all_genes
    return {
        "primary_canonical": primary_genes,
        "sensitivity_all": sensitivity_all_genes,
        "sensitivity_canonical_only": sensitivity_canonical_genes,
        "sensitivity_candidate_only": sensitivity_candidate_genes,
        "healthy_only": healthy_genes - cancer_driver_genes,
        "healthy_overlap_with_cancer_driver": healthy_genes & cancer_driver_genes,
    }


@dataclass(frozen=True)
class GeneSetMappingAudit:
    set_name: str
    n_genes: int
    n_direct: int
    n_alias_resolved: int  # alias, previous, or alias_and_previous match type
    n_ambiguous: int
    n_unresolved_in_hgnc: int  # not found in HGNC at all
    n_resolved_but_absent_from_biogrid: int  # unique HGNC ID, but no BioGRID symbol shares it
    n_mapped_to_biogrid_total: int  # direct + alias_resolved, i.e. n_genes minus all the above
    ambiguous_genes: list[str]
    unresolved_in_hgnc_genes: list[str]
    resolved_but_absent_from_biogrid_genes: list[str]
    alias_resolved_detail: dict[str, str]  # gene -> the BioGRID symbol it was matched to via HGNC
    identity_collapses: dict[str, list[str]]  # hgnc_id -> list of >=2 input genes resolving there


def build_biogrid_hgnc_index(biogrid_symbols: set[str], tables: HgncTables) -> dict[str, set[str]]:
    """hgnc_id -> set of BioGRID symbols that resolve to it. Usually
    singleton sets; more than one BioGRID symbol resolving to the same HGNC
    ID would mean BioGRID itself carries redundant nodes for one gene under
    different symbols - reported by callers, not assumed away."""
    resolved = resolve_symbols(list(biogrid_symbols), tables)
    index: dict[str, set[str]] = defaultdict(set)
    for symbol, r in resolved.items():
        if r.hgnc_id is not None:
            index[r.hgnc_id].add(symbol)
    return index


def audit_gene_set_against_biogrid(
    set_name: str,
    gene_set: set[str],
    tables: HgncTables,
    biogrid_hgnc_index: dict[str, set[str]],
    biogrid_symbols: set[str],
) -> GeneSetMappingAudit:
    resolved = resolve_symbols(sorted(gene_set), tables)

    n_direct = 0
    n_alias_resolved = 0
    ambiguous_genes: list[str] = []
    unresolved_in_hgnc_genes: list[str] = []
    resolved_but_absent: list[str] = []
    alias_resolved_detail: dict[str, str] = {}
    hgnc_id_to_input_genes: dict[str, list[str]] = defaultdict(list)

    for gene in sorted(gene_set):
        r = resolved[gene]
        if r.match_type == "ambiguous":
            ambiguous_genes.append(gene)
            continue
        if r.match_type == "unresolved":
            unresolved_in_hgnc_genes.append(gene)
            continue

        hgnc_id_to_input_genes[r.hgnc_id].append(gene)
        biogrid_matches = biogrid_hgnc_index.get(r.hgnc_id, set())

        if gene in biogrid_symbols:
            # literal string already present in BioGRID - a "direct" hit
            # regardless of whether HGNC also needed an alias/previous path
            # to confirm it (it always resolves "direct" for an approved
            # symbol already in BioGRID, by construction of symbol_to_id).
            n_direct += 1
        elif biogrid_matches:
            n_alias_resolved += 1
            # record one representative BioGRID symbol this gene now maps to
            alias_resolved_detail[gene] = sorted(biogrid_matches)[0]
        else:
            resolved_but_absent.append(gene)

    identity_collapses = {
        hgnc_id: genes for hgnc_id, genes in hgnc_id_to_input_genes.items() if len(genes) > 1
    }

    n_mapped_total = n_direct + n_alias_resolved
    return GeneSetMappingAudit(
        set_name=set_name,
        n_genes=len(gene_set),
        n_direct=n_direct,
        n_alias_resolved=n_alias_resolved,
        n_ambiguous=len(ambiguous_genes),
        n_unresolved_in_hgnc=len(unresolved_in_hgnc_genes),
        n_resolved_but_absent_from_biogrid=len(resolved_but_absent),
        n_mapped_to_biogrid_total=n_mapped_total,
        ambiguous_genes=ambiguous_genes,
        unresolved_in_hgnc_genes=unresolved_in_hgnc_genes,
        resolved_but_absent_from_biogrid_genes=resolved_but_absent,
        alias_resolved_detail=alias_resolved_detail,
        identity_collapses=identity_collapses,
    )


def build_hgnc_mapping_table(all_genes: set[str], tables: HgncTables) -> dict[str, dict]:
    """The HGNC mapping table deliverable: every distinct gene symbol across
    all three NCG sets, resolved once, with its match type, HGNC ID, current
    approved symbol, and (where available) Entrez/Ensembl cross-references -
    so a reader can see exactly how each symbol was resolved, not just the
    final mapped/unmapped verdict."""
    resolved = resolve_symbols(sorted(all_genes), tables)
    table = {}
    for gene, r in resolved.items():
        table[gene] = {
            "match_type": r.match_type,
            "hgnc_id": r.hgnc_id,
            "approved_symbol": r.approved_symbol,
            "candidate_hgnc_ids": sorted(r.candidate_hgnc_ids) if r.candidate_hgnc_ids else [],
            "entrez_id": tables.id_to_entrez.get(r.hgnc_id) if r.hgnc_id else None,
            "ensembl_gene_id": tables.id_to_ensembl.get(r.hgnc_id) if r.hgnc_id else None,
        }
    return table


def _audit_to_dict(audit: GeneSetMappingAudit) -> dict:
    d = asdict(audit)
    # identity_collapses keys are hgnc_id strings already - fine for JSON as-is
    return d


def main() -> None:
    print("Loading HGNC reference tables...")
    tables = load_hgnc_tables()
    print(f"  {tables.n_approved_genes} approved HGNC gene records loaded.")

    print("Loading BioGRID gene-symbol universe...")
    ppi_df = load_human_ppi()
    ppi_graph = build_full_ppi_graph(ppi_df)
    biogrid_symbols = set(ppi_graph.vs["name"])
    print(f"  {len(biogrid_symbols)} BioGRID gene symbols.")

    print("Building BioGRID -> HGNC ID index...")
    biogrid_hgnc_index = build_biogrid_hgnc_index(biogrid_symbols, tables)
    collapsed_biogrid = {h: s for h, s in biogrid_hgnc_index.items() if len(s) > 1}
    print(f"  {len(biogrid_hgnc_index)} distinct HGNC IDs reached from BioGRID's symbol set.")
    print(f"  BioGRID-side identity collapses (>1 BioGRID symbol -> same HGNC ID): {len(collapsed_biogrid)}")

    print("Loading NCG gene sets...")
    primary_detail = load_ncg_primary_canonical()
    primary_genes = set(primary_detail.keys())
    s5 = load_ncg_table_s5()
    sensitivity_detail = derive_sensitivity_set(s5)
    sensitivity_genes = set(sensitivity_detail.keys())
    healthy_genes = derive_healthy_comparison_set(s5)
    print(f"  primary={len(primary_genes)}, sensitivity={len(sensitivity_genes)}, healthy={len(healthy_genes)}")

    audits = {}
    for name, gene_set in [
        ("primary_canonical", primary_genes),
        ("sensitivity_candidate_and_canonical", sensitivity_genes),
        ("healthy_comparison", healthy_genes),
    ]:
        audit = audit_gene_set_against_biogrid(name, gene_set, tables, biogrid_hgnc_index, biogrid_symbols)
        audits[name] = audit
        print(
            f"\n{name}: {audit.n_genes} genes | direct={audit.n_direct} "
            f"alias_resolved={audit.n_alias_resolved} ambiguous={audit.n_ambiguous} "
            f"unresolved_in_hgnc={audit.n_unresolved_in_hgnc} "
            f"resolved_but_absent_from_biogrid={audit.n_resolved_but_absent_from_biogrid} "
            f"| mapped_before_alias_resolution={audit.n_direct} "
            f"mapped_after_alias_resolution={audit.n_mapped_to_biogrid_total} "
            f"identity_collapses={len(audit.identity_collapses)}"
        )

    all_genes = primary_genes | sensitivity_genes | healthy_genes
    print(f"\nBuilding HGNC mapping table for {len(all_genes)} distinct genes (union of all 3 sets)...")
    mapping_table = build_hgnc_mapping_table(all_genes, tables)

    output = {
        "hgnc_reference": {
            "source": "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
            "n_approved_genes": tables.n_approved_genes,
            "note": "See data/README.md for retrieval date, checksum, and license (CC0).",
        },
        "biogrid_gene_universe_size": len(biogrid_symbols),
        "biogrid_side_identity_collapses": {h: sorted(s) for h, s in collapsed_biogrid.items()},
        "ncg_gene_set_sizes": {
            "primary_canonical": len(primary_genes),
            "sensitivity_candidate_and_canonical": len(sensitivity_genes),
            "healthy_comparison": len(healthy_genes),
        },
        "gene_set_audits": {name: _audit_to_dict(a) for name, a in audits.items()},
        "hgnc_mapping_table": mapping_table,
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "stage4_gene_mapping_audit.json"
    out_path.write_text(json.dumps(output, indent=2, sort_keys=True))
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
