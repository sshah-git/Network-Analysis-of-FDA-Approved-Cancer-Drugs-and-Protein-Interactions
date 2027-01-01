from __future__ import annotations

import gzip

from cancer_network.hgnc import HgncTables
from rq2.stage5_annotation_data import (
    load_protein_coding_hgnc_ids,
    parse_gaf_direct_annotations,
    parse_go_obo,
    parse_reactome_human_annotations,
    resolve_and_propagate_go_annotations,
    resolve_reactome_to_hgnc,
)

# A small synthetic ontology exercising: is_a propagation, part_of
# propagation, regulates-relationship EXCLUSION from propagation, obsolete
# terms (dropped entirely, including as a silently-vanishing parent), a
# cross-namespace parent edge (to confirm the closure computation doesn't
# filter on namespace itself - this is exactly why the real go-basic.obo was
# directly checked to have zero such edges before this code was trusted),
# and an alt_id mapping to a merged/secondary GO ID.
SYNTHETIC_OBO = """format-version: 1.2
data-version: releases/2026-01-01

[Term]
id: GO:0000001
name: root biological process
namespace: biological_process

[Term]
id: GO:0000002
name: child via is_a
namespace: biological_process
alt_id: GO:0000099
is_a: GO:0000001 ! root biological process

[Term]
id: GO:0000003
name: child via part_of
namespace: biological_process
relationship: part_of GO:0000001 ! root biological process

[Term]
id: GO:0000004
name: child via regulates only
namespace: biological_process
relationship: regulates GO:0000001 ! root biological process

[Term]
id: GO:0000005
name: an obsolete term
namespace: biological_process
is_obsolete: true

[Term]
id: GO:0000006
name: root molecular function
namespace: molecular_function

[Term]
id: GO:0000007
name: cross-namespace child
namespace: molecular_function
is_a: GO:0000001 ! root biological process

[Term]
id: GO:0000008
name: child of an obsolete term
namespace: biological_process
is_a: GO:0000005 ! an obsolete term

"""


def test_parse_go_obo_counts_and_namespace_split(tmp_path):
    obo_path = tmp_path / "go-basic.obo"
    obo_path.write_text(SYNTHETIC_OBO)
    ontology = parse_go_obo(obo_path)

    assert ontology.data_version == "releases/2026-01-01"
    assert ontology.n_terms_total == 8
    assert ontology.n_terms_obsolete == 1
    assert len(ontology.terms) == 7
    assert "GO:0000005" not in ontology.terms
    assert ontology.alt_id_to_primary == {"GO:0000099": "GO:0000002"}


def test_is_a_and_part_of_both_propagate_but_regulates_does_not(tmp_path):
    obo_path = tmp_path / "go-basic.obo"
    obo_path.write_text(SYNTHETIC_OBO)
    ontology = parse_go_obo(obo_path)

    assert ontology.ancestor_closure["GO:0000002"] == frozenset({"GO:0000002", "GO:0000001"})
    assert ontology.ancestor_closure["GO:0000003"] == frozenset({"GO:0000003", "GO:0000001"})
    # regulates is deliberately excluded from propagation - this term's
    # closure must NOT include its regulates-only parent.
    assert ontology.ancestor_closure["GO:0000004"] == frozenset({"GO:0000004"})


def test_cross_namespace_parent_edge_is_not_filtered_by_closure_computation(tmp_path):
    # parse_go_obo's ancestor-closure step does not itself check namespace
    # agreement between a term and its parent - it is the real file's own
    # content (verified separately, see module docstring) that makes this
    # safe. This test documents that a synthetic cross-namespace edge WOULD
    # propagate if one existed, so that guarantee is never silently assumed.
    obo_path = tmp_path / "go-basic.obo"
    obo_path.write_text(SYNTHETIC_OBO)
    ontology = parse_go_obo(obo_path)

    assert ontology.terms["GO:0000007"].namespace == "molecular_function"
    assert "GO:0000001" in ontology.ancestor_closure["GO:0000007"]


def test_obsolete_parent_does_not_leak_into_a_childs_closure(tmp_path):
    obo_path = tmp_path / "go-basic.obo"
    obo_path.write_text(SYNTHETIC_OBO)
    ontology = parse_go_obo(obo_path)

    # GO:0000008's only parent (GO:0000005) is obsolete and was dropped
    # entirely from `terms` - it must not appear in the child's closure.
    assert ontology.ancestor_closure["GO:0000008"] == frozenset({"GO:0000008"})


def _gaf_row(symbol, qualifier, go_id, evidence_code, aspect, db_object_type):
    # 15 tab-separated GAF 2.2 columns; only the ones this parser reads are
    # populated meaningfully, the rest are filler.
    fields = ["UniProtKB", "P00000", symbol, qualifier, go_id, "GO_REF:0000001",
              evidence_code, "", aspect, "", "", db_object_type, "taxon:9606", "20260101", "UniProt"]
    return "\t".join(fields)


def _write_gaf_gz(path, rows):
    content = "!gaf-version: 2.2\n" + "\n".join(rows) + "\n"
    with gzip.open(path, "wt", encoding="utf-8") as f:
        f.write(content)


def test_parse_gaf_direct_annotations_filters_and_tracks_evidence_per_namespace(tmp_path):
    gaf_path = tmp_path / "goa_human.gaf.gz"
    rows = [
        _gaf_row("GENE1", "involved_in", "GO:0000002", "IEA", "P", "protein"),
        _gaf_row("GENE1", "NOT|involved_in", "GO:0000002", "IDA", "P", "protein"),
        _gaf_row("GENE2", "involved_in", "GO:0000006", "IEA", "F", "miRNA"),
        _gaf_row("GENE1", "enables", "GO:0000006", "IDA", "F", "protein"),
        _gaf_row("GENE2", "located_in", "GO:0000009", "TAS", "C", "protein"),
    ]
    _write_gaf_gz(gaf_path, rows)

    raw, stats = parse_gaf_direct_annotations(gaf_path)

    assert stats.n_rows_total == 5
    assert stats.n_rows_not_qualified_excluded == 1
    assert stats.n_rows_non_protein_type_excluded == 1
    assert stats.n_rows_used == 3
    assert stats.n_distinct_symbols_used == 2

    assert raw["GENE1"]["biological_process"] == {"GO:0000002"}
    assert raw["GENE1"]["molecular_function"] == {"GO:0000006"}
    assert raw["GENE2"]["cellular_component"] == {"GO:0000009"}
    assert "molecular_function" not in raw.get("GENE2", {})  # the miRNA row was excluded

    assert stats.evidence_code_counts_by_namespace["biological_process"] == {"IEA": 1}
    assert stats.evidence_code_counts_by_namespace["molecular_function"] == {"IDA": 1}
    assert stats.evidence_code_counts_by_namespace["cellular_component"] == {"TAS": 1}


def _tables(**overrides) -> HgncTables:
    base = dict(
        symbol_to_id={}, id_to_symbol={}, alias_to_ids={}, prev_to_ids={},
        id_to_entrez={}, id_to_ensembl={}, n_approved_genes=0,
    )
    base.update(overrides)
    return HgncTables(**base)


def test_resolve_and_propagate_go_annotations_expands_to_ancestor_closure(tmp_path):
    obo_path = tmp_path / "go-basic.obo"
    obo_path.write_text(SYNTHETIC_OBO)
    ontology = parse_go_obo(obo_path)
    tables = _tables(symbol_to_id={"GENE1": "HGNC:1"}, id_to_symbol={"HGNC:1": "GENE1"})

    raw_annotations = {"GENE1": {"biological_process": {"GO:0000002"}}}
    propagated, stats = resolve_and_propagate_go_annotations(raw_annotations, tables, ontology)

    assert propagated["HGNC:1"]["biological_process"] == frozenset({"GO:0000002", "GO:0000001"})
    assert stats["n_symbols_resolved"] == 1
    assert stats["n_symbols_ambiguous_in_hgnc"] == 0
    assert stats["n_symbols_unresolved_in_hgnc"] == 0


def test_resolve_and_propagate_go_annotations_follows_alt_id_to_primary(tmp_path):
    obo_path = tmp_path / "go-basic.obo"
    obo_path.write_text(SYNTHETIC_OBO)
    ontology = parse_go_obo(obo_path)
    tables = _tables(symbol_to_id={"GENE1": "HGNC:1"}, id_to_symbol={"HGNC:1": "GENE1"})

    # A GAF row naming the merged/secondary ID GO:0000099 (alt_id of
    # GO:0000002) must still propagate as if it named GO:0000002 directly.
    raw_annotations = {"GENE1": {"biological_process": {"GO:0000099"}}}
    propagated, _stats = resolve_and_propagate_go_annotations(raw_annotations, tables, ontology)

    assert propagated["HGNC:1"]["biological_process"] == frozenset({"GO:0000002", "GO:0000001"})


def test_resolve_and_propagate_go_annotations_counts_unknown_term_refs_without_crashing(tmp_path):
    obo_path = tmp_path / "go-basic.obo"
    obo_path.write_text(SYNTHETIC_OBO)
    ontology = parse_go_obo(obo_path)
    tables = _tables(symbol_to_id={"GENE1": "HGNC:1"}, id_to_symbol={"HGNC:1": "GENE1"})

    raw_annotations = {"GENE1": {"biological_process": {"GO:9999999"}}}
    propagated, stats = resolve_and_propagate_go_annotations(raw_annotations, tables, ontology)

    assert propagated.get("HGNC:1", {}).get("biological_process", frozenset()) == frozenset()
    assert stats["n_term_refs_unknown_or_obsolete"] == 1
    assert stats["n_term_refs_total"] == 1


def test_resolve_and_propagate_go_annotations_excludes_ambiguous_and_unresolved_symbols(tmp_path):
    obo_path = tmp_path / "go-basic.obo"
    obo_path.write_text(SYNTHETIC_OBO)
    ontology = parse_go_obo(obo_path)
    tables = _tables(
        symbol_to_id={"X": "HGNC:1", "Y": "HGNC:2"},
        id_to_symbol={"HGNC:1": "X", "HGNC:2": "Y"},
        alias_to_ids={"Q": frozenset({"HGNC:1", "HGNC:2"})},
    )
    raw_annotations = {
        "Q": {"biological_process": {"GO:0000001"}},  # ambiguous alias
        "NOT_A_GENE": {"biological_process": {"GO:0000001"}},  # unresolved
    }
    propagated, stats = resolve_and_propagate_go_annotations(raw_annotations, tables, ontology)

    assert propagated == {}
    assert stats["n_symbols_ambiguous_in_hgnc"] == 1
    assert stats["n_symbols_unresolved_in_hgnc"] == 1
    assert stats["n_symbols_resolved"] == 0


def _write_reactome_tsv(path, rows):
    with path.open("w", encoding="utf-8") as f:
        for row in rows:
            f.write("\t".join(row) + "\n")


def test_parse_reactome_human_annotations_filters_to_homo_sapiens(tmp_path):
    path = tmp_path / "NCBI2Reactome_All_Levels.txt"
    _write_reactome_tsv(path, [
        ["1001", "R-HSA-001", "url", "Pathway One", "TAS", "Homo sapiens"],
        ["1001", "R-HSA-002", "url", "Pathway Two", "TAS", "Homo sapiens"],
        ["2002", "R-MMU-001", "url", "Mouse Pathway", "TAS", "Mus musculus"],
    ])
    by_entrez, names = parse_reactome_human_annotations(path)

    assert by_entrez == {"1001": frozenset({"R-HSA-001", "R-HSA-002"})}
    assert "2002" not in by_entrez
    assert names["R-HSA-001"] == "Pathway One"


def test_resolve_reactome_to_hgnc_bridges_via_entrez(tmp_path):
    tables = _tables(id_to_entrez={"HGNC:1": "1001"})
    by_entrez = {"1001": frozenset({"R-HSA-001"}), "9999": frozenset({"R-HSA-002"})}

    by_hgnc, stats = resolve_reactome_to_hgnc(by_entrez, tables)

    assert by_hgnc == {"HGNC:1": frozenset({"R-HSA-001"})}
    assert stats["n_entrez_matched_to_hgnc"] == 1
    assert stats["n_entrez_unmatched_to_hgnc"] == 1


def test_load_protein_coding_hgnc_ids_filters_on_status_and_locus_group(tmp_path):
    path = tmp_path / "hgnc_complete_set.txt"
    path.write_text(
        "hgnc_id\tsymbol\tstatus\tlocus_group\n"
        "HGNC:1\tTP53\tApproved\tprotein-coding gene\n"
        "HGNC:2\tMIR21\tApproved\tnon-coding RNA\n"
        "HGNC:3\tOLDGENE\tEntry Withdrawn\tprotein-coding gene\n"
    )
    result = load_protein_coding_hgnc_ids(path)
    assert result == {"HGNC:1"}
