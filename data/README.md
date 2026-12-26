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

- **`CandidateDrug4Cancer/`** — summary PDFs and a target-name lookup from the CandidateDrugs4Cancer dataset. The full dataset is not included (>1GB); see the top-level README for the download link.
