"""Independent (non-BioGRID) publication-count lookups via the Europe PMC REST API.

data/biogrid_gene_publication_counts.tsv (built in rq1/network_metrics work) is
NOT an independent measure of how much a gene has been studied - it counts
distinct PubMed IDs cited by BioGRID's own curated interaction records, so it's
mechanically tied to the same curation process that produces PPI_Degree: a
protein curated into more interaction records tends by construction to cite
more distinct supporting papers. It's better characterized as "BioGRID
curation intensity," not overall research attention - see
python/docs/data_notes.md. This module fetches a genuinely independent
proxy instead: how many MEDLINE-indexed articles name the gene in their title.

Query: `TITLE:"<SYMBOL>" AND SRC:MED` (exact phrase match in the title,
restricted to MEDLINE/PubMed-indexed content). Chosen over a bare keyword
search after checking both: searching for "AR" (androgen receptor) anywhere
in the article returns ~930,000 hits, overwhelmingly false positives from
"AR" as an unrelated abbreviation (e.g. augmented reality). Restricting to
the title cuts that to ~9,900 - a plausible figure for a well-studied gene,
traded off against undercounting papers that discuss the gene without naming
it in the title. This precision/recall trade-off, and the fact that counts
only reflect MEDLINE's state as of the fetch date, are real limitations -
see the RQ1 methodology notes.

A further limitation beyond the three flagged ambiguous symbols (AR, KIT,
MET - see rq1/fetch_independent_publication_counts.py): a title match proves
the gene symbol appears in the title, not that the article actually studied
that gene. A gene symbol can also be a protein-family abbreviation, an assay
or technique acronym, or a term that is unambiguous as English but still
gets used for something other than this specific gene in a given title.
This proxy is kept as the first independent publication-count measure here -
it is a meaningful improvement over the BioGRID-internal count precisely
because it doesn't share BioGRID's curation circularity - but a more
rigorous version would query by NCBI Gene ID with gene-specific search
strategies (e.g. PubTator3 or NCBI's gene2pubmed) incorporating known
synonyms/aliases, rather than a bare symbol-in-title match. That is future
work, not something this module currently does.
"""
from __future__ import annotations

import json
import time
import urllib.parse
import urllib.request

EUROPEPMC_SEARCH_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"


def europepmc_title_hit_count(gene_symbol: str, timeout: float = 15.0, retries: int = 3) -> int:
    """Number of MEDLINE-indexed articles with `gene_symbol` in the title (exact phrase)."""
    query = f'TITLE:"{gene_symbol}" AND SRC:MED'
    params = {"query": query, "format": "json", "pageSize": 1}
    url = f"{EUROPEPMC_SEARCH_URL}?{urllib.parse.urlencode(params)}"

    last_error: Exception | None = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as resp:
                data = json.load(resp)
            return int(data["hitCount"])
        except Exception as exc:  # noqa: BLE001 - genuinely want to retry on any transient failure
            last_error = exc
            if attempt < retries - 1:
                time.sleep(2**attempt)
    raise RuntimeError(f"Europe PMC lookup failed for {gene_symbol!r} after {retries} attempts") from last_error
