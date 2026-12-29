# data/

Small, shared reference data used across multiple research questions. Each `RQ*/data/` folder holds data specific to that question.

- **`biogrid_human_ppi.tsv`** — human-only (taxon 9606) protein-protein interaction edges derived from the full BioGRID release, deduplicated and with self-loops removed, **all experimental system types included** (BioGRID records both "physical" interactions - direct protein binding - and "genetic" ones - functional relationships like synthetic lethality that don't imply physical contact). Two columns, `from` and `to`, each an official gene symbol. This is the exact filtered edge list the RQ1/RQ4 and RQ2 scripts build from the raw BioGRID file:
  ```r
  biogrid_human <- biogrid_df %>%
    filter(Organism.Interactor.A == 9606 & Organism.Interactor.B == 9606) %>%
    select(Official.Symbol.Interactor.A, Official.Symbol.Interactor.B) %>%
    distinct() %>%
    filter(Official.Symbol.Interactor.A != Official.Symbol.Interactor.B)
  ```

- **`biogrid_human_ppi_physical.tsv`** — the same filter, with one more condition: `Experimental System Type == "physical"`. Of the ~3.06M human-only interaction records, ~68% are physical and ~32% are genetic; dropping the genetic ones takes the edge count from 1,159,345 down to 1,054,536. Kept as a separate file alongside `biogrid_human_ppi.tsv` (not a replacement) specifically so `python/rq1/network_metrics.py` can compute PPI centrality against both and check whether hub rankings are robust to the interaction-type definition - see `python/rq1/README.md`.

- **`biogrid_gene_publication_counts.tsv`** — distinct PubMed IDs associated with each gene symbol across all its human-only BioGRID interaction records (`gene_symbol`, `n_distinct_publications`). A proxy for how extensively a protein has been studied, not its biological connectivity - BioGRID degree is partly a function of research attention, since a heavily-studied protein like TP53 (1,713 distinct publications here) accumulates recorded interactions faster than an understudied one regardless of true connectivity. Intended for eventually checking whether PPI-centrality hub rankings persist after controlling for this; not yet wired into any analysis.

  The raw BioGRID release all three files above are derived from (`BIOGRID-ALL-5.0.264.tab2.txt`, ~1.2GB) is **not committed** — it's over GitHub's 100MB file limit. Download it yourself from [thebiogrid.org/downloads.php](https://thebiogrid.org/downloads.php) if you need the full, unfiltered dataset.

- **`CandidateDrug4Cancer/`** — summary PDFs and a target-name lookup from the CandidateDrugs4Cancer dataset (Ye et al., arXiv:2203.00836). `cancer_all.csv` (73,770 compound-target rows) and `cancer_0.2.csv` (a 14,746-row subset) are the actual compound-target data the RQ1/RQ4 Python and R analyses run on, but they're **not committed** — their license wasn't independently verified (see `python/docs/data_notes.md`), so they're kept local-only even though both are well under GitHub's size limit. Download them from the Google Drive link in the top-level README and place them in this folder.
