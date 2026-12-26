# data/

Small, shared reference data used across multiple research questions. Each `RQ*/data/` folder holds data specific to that question.

- **`biogrid_human_ppi.tsv`** — human-only (taxon 9606) protein-protein interaction edges derived from the full BioGRID release, deduplicated and with self-loops removed. Two columns, `from` and `to`, each an official gene symbol. This is the exact filtered edge list the RQ1/RQ4 and RQ2 scripts build from the raw BioGRID file:
  ```r
  biogrid_human <- biogrid_df %>%
    filter(Organism.Interactor.A == 9606 & Organism.Interactor.B == 9606) %>%
    select(Official.Symbol.Interactor.A, Official.Symbol.Interactor.B) %>%
    distinct() %>%
    filter(Official.Symbol.Interactor.A != Official.Symbol.Interactor.B)
  ```
  The raw BioGRID release this was derived from (`BIOGRID-ALL-*.tab2.txt`, ~1.2GB) is **not committed** — it's over GitHub's 100MB file limit. Download it yourself from [thebiogrid.org/downloads.php](https://thebiogrid.org/downloads.php) if you need the full, unfiltered dataset.

- **`CandidateDrug4Cancer/`** — summary PDFs and a target-name lookup from the CandidateDrugs4Cancer dataset (Ye et al., arXiv:2203.00836). `cancer_all.csv` (73,770 compound-target rows) and `cancer_0.2.csv` (a 14,746-row subset) are the actual compound-target data the RQ1/RQ4 Python and R analyses run on, but they're **not committed** — their license wasn't independently verified (see `python/docs/source_and_methodology_audit.md`), so they're kept local-only even though both are well under GitHub's size limit. Download them from the Google Drive link in the top-level README and place them in this folder.
