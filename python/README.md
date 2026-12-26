# Python implementation

A Python port of the analysis (`RQ1-RQ4/`, `RQ2/`, `RQ3/`), research question by research question. The goal is a faster, more feature-complete version of each analysis with cleaner visualizations than the original R plots — same underlying `igraph` library, so results stay consistent, but easier to extend (more centrality measures, better figures, reusable data-loading code shared across research questions).

Progress: **RQ1/RQ4 done** — see [`rq1/README.md`](rq1/README.md). RQ2 and RQ3 are next.

## Layout

```
python/
├── cancer_network/     Shared package: data loading, gene-symbol mapping, PPI loading
├── data/
│   └── target_mapping.csv   ChEMBL target -> gene symbol map (from RQ3/data/target_name_clean.csv)
├── docs/
│   └── data_notes.md        Dataset provenance and interpretation notes
└── rq1/                 RQ1 (hub centrality) + RQ4 (co-targeted proteins)
```

## Setup

```bash
cd python
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

## Data

Scripts read their inputs from the repo-root `data/` folder, the same data the R analysis uses:

- `data/CandidateDrug4Cancer/cancer_all.csv` — the CandidateDrug4Cancer compound-target table (73,770 rows; Ye et al., arXiv:2203.00836). See the top-level README for where this came from.
- `data/biogrid_human_ppi.tsv` — the human BioGRID PPI edge list.

Both are the defaults in `cancer_network/paths.py`; pass `--input`/`--ppi` to point elsewhere.
