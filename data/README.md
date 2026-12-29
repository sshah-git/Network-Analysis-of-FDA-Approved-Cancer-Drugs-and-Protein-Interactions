# data/

Small, shared reference data used across multiple research questions. Each `RQ*/data/` folder holds data specific to that question.

- **`biogrid_human_ppi.tsv`** — human-only (taxon 9606) **all-interaction BioGRID network**: protein-protein interaction edges derived from the full BioGRID release, deduplicated and with self-loops removed, **every experimental system type included** (BioGRID records both "physical" interactions - direct protein binding - and "genetic" ones - functional relationships like synthetic lethality that don't imply physical contact). This is not a conventional physical-only PPI network by itself - see `biogrid_human_ppi_physical.tsv` below for that. Two columns, `from` and `to`, each an official gene symbol. This is the exact filtered edge list the RQ1/RQ4 and RQ2 scripts build from the raw BioGRID file:
  ```r
  biogrid_human <- biogrid_df %>%
    filter(Organism.Interactor.A == 9606 & Organism.Interactor.B == 9606) %>%
    select(Official.Symbol.Interactor.A, Official.Symbol.Interactor.B) %>%
    distinct() %>%
    filter(Official.Symbol.Interactor.A != Official.Symbol.Interactor.B)
  ```

- **`biogrid_human_ppi_physical.tsv`** — the same filter, with one more condition: `Experimental System Type == "physical"`. The closer match to a conventional physical PPI network. Two denominators matter here and shouldn't be conflated:
  - **Raw human-only interaction *records*** (rows of the raw file, before the `distinct()`/self-loop filtering above, taxon 9606 on both sides): 1,424,104 total - 1,314,737 (92.3%) physical, 109,367 (7.7%) genetic.
  - **Unique deduplicated *edges*** (after `distinct()` + self-loop removal - what the two `.tsv` files actually contain): 1,159,345 in the all-interaction network, 1,054,536 physical-only - a 9.0% reduction, much smaller than the 7.7%-genetic-records figure above might suggest, because many gene-symbol pairs with a genetic-type record are *also* independently supported by at least one physical-type record and so still appear as an edge in the physical-only network. Record-level and edge-level proportions are genuinely different quantities; neither is "the" physical/genetic split.

  Kept as a separate file alongside `biogrid_human_ppi.tsv` (not a replacement) specifically so `python/rq1/network_metrics.py` can compute PPI centrality against both and check whether hub rankings are robust to the interaction-type definition - see `python/rq1/README.md`.

- **`biogrid_gene_publication_counts.tsv`** — distinct PubMed IDs associated with each gene symbol across all its human-only BioGRID interaction records (`gene_symbol`, `n_distinct_publications`), matched by exact gene-symbol string against the same raw-BioGRID column the PPI edges are built from (no separate ID-mapping step). A proxy for how extensively a protein has been studied, not its biological connectivity - BioGRID degree is partly a function of research attention, since a heavily-studied protein like TP53 (1,713 distinct publications here) accumulates recorded interactions faster than an understudied one regardless of true connectivity. Used by `python/rq1/research_attention.py` to check whether the RQ1 hub-ranking findings hold up after controlling for this - see `python/rq1/README.md`.

  The raw BioGRID release all three files above are derived from (`BIOGRID-ALL-5.0.264.tab2.txt`, ~1.2GB) is **not committed** — it's over GitHub's 100MB file limit. Download it yourself from [thebiogrid.org/downloads.php](https://thebiogrid.org/downloads.php) if you need the full, unfiltered dataset.

- **`CandidateDrug4Cancer/`** — summary PDFs and a target-name lookup from the CandidateDrugs4Cancer dataset (Ye et al., arXiv:2203.00836). `cancer_all.csv` (73,770 compound-target rows) and `cancer_0.2.csv` (a 14,746-row subset) are the actual compound-target data the RQ1/RQ4 Python and R analyses run on, but they're **not committed** — their license wasn't independently verified (see `python/docs/data_notes.md`), so they're kept local-only even though both are well under GitHub's size limit. Download them from the Google Drive link in the top-level README and place them in this folder.
