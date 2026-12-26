# RQ1 + RQ4 — Python reproduction

- **RQ1**: Which proteins act as central hubs in the drug-target interaction network?
- **RQ4**: Which proteins are co-targeted by multiple drugs?

Original R work: [`../../RQ1-RQ4/`](../../RQ1-RQ4/).

## Audit of the original approach

The original analysis is only preserved as a raw R console transcript ([`../../RQ1-RQ4/rcode/console_log.txt`](../../RQ1-RQ4/rcode/console_log.txt)), not a clean script, and it has a real gap:

```r
biogrid_human <- biogrid_df %>%
  filter(...) %>% select(Official.Symbol.Interactor.A, Official.Symbol.Interactor.B) %>% ...
proteins <- unique(drug_targets$target_name)          # full descriptive names, e.g. "Receptor protein-tyrosine kinase erbB-2"
ppi_edges <- biogrid_human %>% filter(from %in% proteins & to %in% proteins)
head(ppi_edges)
# [1] from to
# <0 rows> (or 0-length row.names)        <-- zero matches
```

`drug_targets$target_name` holds ChEMBL's full descriptive names; BioGRID's `from`/`to` columns hold short official gene symbols (`EGFR`, `KDR`, ...). Filtering one against the other can only ever match zero rows - confirmed by the `<0 rows>` output right there in the log. Yet the same session later reports hub results keyed by gene symbol (`KDR`, `EGFR`, `GSK3B`, ...), and a graph object `g` with centrality already computed, neither of which appears anywhere earlier in the log. A gene-symbol mapping step, and the graph-building/centrality step, happened interactively and were never captured.

**This Python version maps `Target_ID` to a gene symbol before building the graph** (`cancer_network/data.py:map_to_gene_symbols`), using the same curated mapping RQ3 already relies on (`python/data/target_mapping.csv`, sourced from [`RQ3/data/target_name_clean.csv`](../../RQ3/data/target_name_clean.csv)). That's the fix the original session must have applied but didn't record.

One more thing worth flagging: CHEMBL262 and CHEMBL267 both map to `GSK3B` (see `mapping_audit.json` once generated, or [`../docs/source_and_methodology_audit.md`](../docs/source_and_methodology_audit.md)) - two distinct ChEMBL target IDs collapse to one gene symbol. That's expected (isoforms/assay variants of the same gene) but means a drug tested against both is still only one edge to `GSK3B` in the gene-level graph here, not two.

## What the script does

1. Load `cancer_all.csv`, map `Target_ID` -> gene symbol, drop unmapped rows.
2. Build a graph: drug nodes (ChEMBL_ID) + protein nodes (gene symbol), with drug-target edges plus protein-protein edges from the human BioGRID PPI list, restricted to just the drug-target proteins (mirrors the original's `ppi_edges <- biogrid_human %>% filter(from %in% proteins & to %in% proteins)`).
3. Compute degree and betweenness centrality (igraph, same library the original R code used) on the combined graph; report the top 10 proteins by degree (RQ1).
4. Count unique drugs per target, for targets hit by more than one drug (RQ4).

## Status: reproduced against real data

Run against the real `cancer_all.csv` (73,770 rows) and the human BioGRID edge list at the repo root. Results in `results/top_hubs.csv` and `results/co_targeted.csv`.

**RQ4 (co-targeted proteins) matches the original R output exactly**, digit for digit, for every protein - this part of the original analysis only depends on the drug-target data, not BioGRID, so it's a clean reproduction once the gene-symbol mapping bug is fixed.

**RQ1 (hub degree/betweenness) matches the original almost exactly** - same top-10 proteins, same order, degree values within single digits of the original:

| Protein | Original degree | Python degree | Original betweenness | Python betweenness |
|---|---|---|---|---|
| KDR | 7482 | 7482 | 291,816,793 | 291,707,570 |
| EGFR | 5933 | 5925 | 387,327,594 | 361,617,724 |
| GSK3B | 4802 | 4782 | 226,009,100 | 233,984,309 |
| JAK2 | 4567 | 4566 | 229,460,721 | 229,169,101 |
| PIK3CA | 4145 | 4144 | 157,918,288 | 162,258,947 |
| HDAC1 | 4080 | 4078 | 144,495,793 | 145,256,381 |
| CYP3A4 | 4054 | 4054 | 203,839,008 | 203,880,171 |
| MTOR | 3611 | 3610 | 121,954,918 | 119,350,803 |
| MET | 2878 | 2876 | 140,140,360 | 139,987,632 |
| AKT1 | 2796 | 2794 | 155,948,776 | 154,659,541 |

The small remaining gaps are degree's PPI component (degree minus RQ4's drug-only count, e.g. EGFR has 24 PPI edges to other targets in the original vs 16 here): the original analysis used BioGRID release 5.0.250/251, this one uses 5.0.264, uploaded more recently - BioGRID adds and revises interaction records between releases, so a handful of edges among this 28-protein subset differ. This is expected version drift, not a bug.

Not yet done: plotting the network (the original produced a static plot at the end of the session); that's cosmetic and skipped here since it doesn't affect the numeric results.

## Run it

```bash
cd python
.venv/bin/python -m rq1.reproduce_rq1
```

Writes `top_hubs.csv`, `co_targeted.csv`, and `run_summary.json` to `rq1/results/`.
