# RQ4 — Python

**RQ4**: Which proteins are co-targeted by multiple drugs?

R version: [`../../RQ1-RQ4/`](../../RQ1-RQ4/) (combined with RQ1 there). In this Python port, RQ4 is its own module since it doesn't actually need the PPI network - just the compound-target data.

## What the script does

1. Load `cancer_all.csv`, map `Target_ID` to a gene symbol (`cancer_network/data.py:map_to_gene_symbols`), drop unmapped rows.
2. Build the drug -> gene-symbol edge table (`cancer_network/data.py:build_drug_target_edges` — shared with RQ1).
3. Count the number of distinct drugs per target; keep targets hit by more than one drug.
4. Render the result as a ranked bar chart (see Visuals below).

## Visuals

`rq4/visualize.py` generates **`results/co_targeted.png`** — a horizontal bar chart of every co-targeted protein, ranked by number of distinct drugs, colored by rank.

## Run it

```bash
cd python
.venv/bin/python -m rq4.analysis
.venv/bin/python -m rq4.visualize
```

Writes `co_targeted.csv`, `run_summary.json`, and `co_targeted.png` to `rq4/results/`.
