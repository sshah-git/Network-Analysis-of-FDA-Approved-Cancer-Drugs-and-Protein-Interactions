"""ChEMBL REST API client for RQ2's drug-target population funnel.

RQ2 needs a broader, correctly-filtered drug-target dataset than
CandidateDrug4Cancer (see rq2/README.md for why: that dataset is a 29-target
bioactivity-prediction benchmark, not a general cancer drug-target map, and
RQ1/RQ4's use of it does not filter on the active/inactive `label`, which
would be the wrong convention to inherit here). This module queries ChEMBL's
public REST API (https://www.ebi.ac.uk/chembl/api/data, CC BY-SA 3.0, no key
required) directly, replacing the original R RQ2 pipeline's approach (a
hardcoded local ChEMBL SQLite path, a fragile Excel/regex-based "oncology"
filter that was then never actually applied to the drug-target table it
built - see rq2/README.md's methodology-review section for the full
reconstruction of that bug).

Every fetch function caches its raw JSON response to disk (under
python/data/chembl_raw/) so re-running the RQ2 pipeline doesn't re-hit the
API every time and the exact API responses used are inspectable/versioned.
Delete the cache file to force a live refetch.
"""
from __future__ import annotations

import json
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

CHEMBL_BASE = "https://www.ebi.ac.uk/chembl/api/data"

CACHE_DIR = Path(__file__).resolve().parent.parent / "data" / "chembl_raw"

# A documented keyword list, not a full ontology traversal. ChEMBL's
# drug_indication.mesh_heading is a flat string field, not hierarchy-aware,
# so a single `icontains=Neoplasm` filter (the obvious first attempt)
# silently misses most leukemias, lymphomas, sarcomas, carcinomas named by
# their specific type rather than literally containing "Neoplasm" - checked
# directly: "Neoplasm" alone matches ~12,074 drug_indication rows, while
# "Leukemia" alone matches ~2,046 more, "Lymphoma" ~2,189 more, "Carcinoma"
# ~3,108 more, and so on, essentially all non-overlapping with the
# "Neoplasm" matches. This list is a pragmatic, *documented* compromise for
# that gap, not a provably exhaustive one - rq2/results/mapping_audit.json
# records every distinct mesh_heading actually matched, specifically so a
# missed term is visible and fixable rather than silently wrong.
ONCOLOGY_MESH_TERMS = [
    "Neoplasm",
    "Leukemia",
    "Lymphoma",
    "Sarcoma",
    "Carcinoma",
    "Melanoma",
    "Myeloma",
    "Blastoma",
    "Mesothelioma",
    "Glioma",
    "Teratoma",
    "Thymoma",
    "Chordoma",
    "Carcinoid",
    "Adenoma",
    "Tumor",
    "Tumour",
]


def _get_json(url: str, timeout: float = 30.0, retries: int = 4) -> dict:
    last_error: Exception | None = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as resp:
                return json.loads(resp.read())
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as exc:  # noqa: PERF203
            last_error = exc
            if attempt < retries - 1:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch {url} after {retries} attempts") from last_error


def _cached(cache_name: str, fetch_fn, force_refresh: bool = False):
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cache_path = CACHE_DIR / cache_name
    if cache_path.exists() and not force_refresh:
        return json.loads(cache_path.read_text())
    result = fetch_fn()
    cache_path.write_text(json.dumps(result))
    return result


def fetch_drug_indications_for_term(mesh_term: str, sleep: float = 0.2) -> list[dict]:
    """All drug_indication rows whose mesh_heading contains `mesh_term` (paginated)."""
    rows: list[dict] = []
    offset = 0
    limit = 1000
    while True:
        params = urllib.parse.urlencode(
            {"mesh_heading__icontains": mesh_term, "limit": limit, "offset": offset}
        )
        url = f"{CHEMBL_BASE}/drug_indication.json?{params}"
        data = _get_json(url)
        rows.extend(data["drug_indications"])
        if not data["page_meta"]["next"]:
            break
        offset += limit
        time.sleep(sleep)
    return rows


def fetch_oncology_drug_indications(force_refresh: bool = False) -> list[dict]:
    """Union of drug_indication rows across ONCOLOGY_MESH_TERMS, deduplicated by drugind_id.

    Cached per-term (python/data/chembl_raw/drug_indication_<term>.json) so a
    partial refetch (e.g. ChEMBL adds a new release) only has to redo the
    terms actually requested.
    """
    seen: dict[int, dict] = {}
    for term in ONCOLOGY_MESH_TERMS:
        cache_name = f"drug_indication_{term.lower()}.json"
        rows = _cached(cache_name, lambda t=term: fetch_drug_indications_for_term(t), force_refresh)
        for row in rows:
            seen[row["drugind_id"]] = row
    return list(seen.values())


def fetch_all_drug_indications_for_molecules(
    molecule_ids: list[str], cache_name: str, batch_size: int = 40, sleep: float = 0.2, force_refresh: bool = False
) -> list[dict]:
    """Every drug_indication row (any mesh_heading, not just oncology ones) for a
    list of molecule_chembl_ids.

    This is distinct from fetch_oncology_drug_indications, which is filtered
    to ONCOLOGY_MESH_TERMS. This function gets a molecule's FULL indication
    profile, needed to tell whether a molecule's cancer indication is its
    only recorded use or one of several (see classify_cancer_relevance in
    rq2/build_population.py) - a drug's single ChEMBL mechanism record is not
    necessarily the mechanism responsible for whichever indication happens to
    be the cancer one.
    """

    def _fetch() -> list[dict]:
        all_rows: list[dict] = []
        ids = sorted(set(molecule_ids))
        for i in range(0, len(ids), batch_size):
            batch = ids[i : i + batch_size]
            offset = 0
            limit = 1000
            while True:
                params = urllib.parse.urlencode(
                    {"molecule_chembl_id__in": ",".join(batch), "limit": limit, "offset": offset}
                )
                url = f"{CHEMBL_BASE}/drug_indication.json?{params}"
                data = _get_json(url)
                all_rows.extend(data["drug_indications"])
                if not data["page_meta"]["next"]:
                    break
                offset += limit
                time.sleep(sleep)
            time.sleep(sleep)
        return all_rows

    return _cached(cache_name, _fetch, force_refresh)


# A documented, conservative list of matched mesh_heading values that are NOT
# themselves malignant neoplasms - benign/low-malignant-potential tumors,
# precancerous/precursor conditions, treatment or disease complications, or
# (in one case) a trial-assessment methodology term rather than a disease at
# all. Built by manually reviewing every distinct mesh_heading Stage 1
# actually matched (see rq2/results/mapping_audit.json's
# distinct_mesh_headings_matched), not by a keyword heuristic. This does NOT
# remove these rows from P0/P1/P2 - see rq2/README.md's "Known limitations"
# for why inclusion thresholds are left alone and this is reported instead.
# Anything not listed here defaults to "malignant_neoplasm_or_cancer_related".
NON_MALIGNANT_MESH_HEADINGS: dict[str, str] = {
    "Response Evaluation Criteria in Solid Tumors": "non_disease_methodology_term",
    "Pseudotumor Cerebri": "non_neoplastic_despite_name",
    "Orbital Pseudotumor": "non_neoplastic_despite_name",
    "Tumor Lysis Syndrome": "cancer_treatment_or_disease_complication",
    "Carcinoid Heart Disease": "cancer_treatment_or_disease_complication",
    "Adenomatous Polyposis Coli": "precancerous_or_precursor_condition",
    "Smoldering Multiple Myeloma": "precancerous_or_precursor_condition",
    "Giant Cell Tumor of Tendon Sheath": "benign_or_low_malignant_potential_neoplasm",
    "Giant Cell Tumor of Bone": "benign_or_low_malignant_potential_neoplasm",
    "Giant Cell Tumors": "benign_or_low_malignant_potential_neoplasm",
    "Desmoid Tumors": "benign_or_low_malignant_potential_neoplasm",
    "Solitary Fibrous Tumors": "benign_or_low_malignant_potential_neoplasm",
}


def classify_mesh_heading(heading: str) -> str:
    """malignant_neoplasm_or_cancer_related (default) or one of the
    NON_MALIGNANT_MESH_HEADINGS categories. See that dict's docstring."""
    return NON_MALIGNANT_MESH_HEADINGS.get(heading, "malignant_neoplasm_or_cancer_related")


def fetch_mechanisms_for_molecules(
    molecule_ids: list[str], cache_name: str, batch_size: int = 40, sleep: float = 0.2, force_refresh: bool = False
) -> list[dict]:
    """drug_mechanism rows for a list of molecule_chembl_ids, batched via molecule_chembl_id__in."""

    def _fetch() -> list[dict]:
        all_mechs: list[dict] = []
        ids = sorted(set(molecule_ids))
        for i in range(0, len(ids), batch_size):
            batch = ids[i : i + batch_size]
            params = urllib.parse.urlencode({"molecule_chembl_id__in": ",".join(batch), "limit": 1000})
            url = f"{CHEMBL_BASE}/mechanism.json?{params}"
            data = _get_json(url)
            all_mechs.extend(data["mechanisms"])
            time.sleep(sleep)
        return all_mechs

    return _cached(cache_name, _fetch, force_refresh)


def fetch_targets_for_ids(
    target_ids: list[str], cache_name: str, batch_size: int = 40, sleep: float = 0.2, force_refresh: bool = False
) -> list[dict]:
    """target records (with target_type, organism, components, synonyms) for a list of target_chembl_ids."""

    def _fetch() -> list[dict]:
        all_targets: list[dict] = []
        ids = sorted(set(target_ids))
        for i in range(0, len(ids), batch_size):
            batch = ids[i : i + batch_size]
            params = urllib.parse.urlencode({"target_chembl_id__in": ",".join(batch), "limit": 1000})
            url = f"{CHEMBL_BASE}/target.json?{params}"
            data = _get_json(url)
            all_targets.extend(data["targets"])
            time.sleep(sleep)
        return all_targets

    return _cached(cache_name, _fetch, force_refresh)


def fetch_molecule_names(
    molecule_ids: list[str], cache_name: str, batch_size: int = 40, sleep: float = 0.2, force_refresh: bool = False
) -> dict[str, str | None]:
    """molecule_chembl_id -> pref_name (may be None for molecules ChEMBL hasn't assigned a preferred name to)."""

    def _fetch() -> dict[str, str | None]:
        out: dict[str, str | None] = {}
        ids = sorted(set(molecule_ids))
        for i in range(0, len(ids), batch_size):
            batch = ids[i : i + batch_size]
            params = urllib.parse.urlencode(
                {"molecule_chembl_id__in": ",".join(batch), "limit": 1000, "only": "molecule_chembl_id,pref_name"}
            )
            url = f"{CHEMBL_BASE}/molecule.json?{params}"
            data = _get_json(url)
            for m in data["molecules"]:
                out[m["molecule_chembl_id"]] = m.get("pref_name")
            time.sleep(sleep)
        return out

    return _cached(cache_name, _fetch, force_refresh)


def classify_target(target: dict) -> dict:
    """Bucket a ChEMBL target record for RQ2's population funnel.

    category is one of:
      - "single_human_protein": target_type == "SINGLE PROTEIN", organism ==
        "Homo sapiens", exactly one PROTEIN component with a GENE_SYMBOL
        synonym. The primary-analysis category (refinement #1).
      - "multi_protein_human": target_type in {"PROTEIN FAMILY", "PROTEIN
        COMPLEX", "PROTEIN COMPLEX GROUP", "CHIMERIC PROTEIN"}, organism ==
        "Homo sapiens" (or unset/mixed for complexes). Preserved with every
        resolvable component gene symbol, for sensitivity analysis only -
        never folded into the primary single-protein edge table, since one
        mechanism here maps to several genes at once and would silently
        inflate per-gene drug counts if treated as equivalent to a direct
        single-protein hit.
      - "non_human_or_other": anything else (non-human organism, nucleic
        acid, small molecule, metal, cell-line, etc.) - excluded from both
        the primary and sensitivity drug-target edge tables, counted in the
        audit as an explicit exclusion reason.
    """
    target_type = target.get("target_type")
    organism = target.get("organism")
    components = target.get("target_components") or []
    protein_components = [c for c in components if c.get("component_type") == "PROTEIN"]

    def _gene_symbols(comp: dict) -> list[str]:
        return [
            s["component_synonym"]
            for s in comp.get("target_component_synonyms", [])
            if s.get("syn_type") == "GENE_SYMBOL"
        ]

    if target_type == "SINGLE PROTEIN" and organism == "Homo sapiens" and len(protein_components) == 1:
        symbols = _gene_symbols(protein_components[0])
        if symbols:
            return {"category": "single_human_protein", "gene_symbols": symbols[:1]}
        return {"category": "non_human_or_other", "gene_symbols": [], "exclusion_reason": "no_gene_symbol_synonym"}

    if target_type in {"PROTEIN FAMILY", "PROTEIN COMPLEX", "PROTEIN COMPLEX GROUP", "CHIMERIC PROTEIN"}:
        human_protein_components = [c for c in protein_components if c.get("organism") in (None, "Homo sapiens")]
        if not human_protein_components:
            # No fallback to non-human components here: a complex/family target
            # with zero human protein components is not a human multi-protein
            # mechanism, regardless of what other-species components it has.
            return {
                "category": "non_human_or_other",
                "gene_symbols": [],
                "exclusion_reason": "multi_protein_no_human_component",
            }
        symbols: list[str] = []
        for comp in human_protein_components:
            symbols.extend(_gene_symbols(comp))
        if symbols:
            return {"category": "multi_protein_human", "gene_symbols": sorted(set(symbols))}
        return {
            "category": "non_human_or_other",
            "gene_symbols": [],
            "exclusion_reason": "multi_protein_no_gene_symbols",
        }

    reason = "non_human_organism" if organism != "Homo sapiens" else f"target_type_{target_type}"
    return {"category": "non_human_or_other", "gene_symbols": [], "exclusion_reason": reason}
