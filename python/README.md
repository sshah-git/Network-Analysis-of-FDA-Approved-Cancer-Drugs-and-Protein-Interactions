# Python implementation

A Python port of the analysis (`RQ1-RQ4/`, `RQ2/`, `RQ3/`), research question by research question. The goal is a faster, more feature-complete version of each analysis with cleaner visualizations than the original R plots — same underlying `igraph` library, so results stay consistent, but easier to extend (more centrality measures, better figures, reusable data-loading code shared across research questions). Each research question gets its own folder here, even where the R version combined two (RQ1 and RQ4 share one R folder but don't need the same graph, so they're split).

Progress: **RQ1** has a working analysis plus a methodology review (target-mapping validation, an independent research-attention check, significance testing) - see [`rq1/README.md`](rq1/README.md) for what's done and what's still open. **RQ4** has a working analysis ([`rq4/README.md`](rq4/README.md)). RQ2 and RQ3 are next.

## Layout

```
python/
├── cancer_network/     Shared package: data loading, gene-symbol mapping, PPI loading
├── data/
│   ├── target_mapping.csv   ChEMBL target -> gene symbol map (from RQ3/data/target_name_clean.csv)
│   └── prepared/            Generated: mapping coverage + per-target summary (cancer_network.prepare_interactions)
├── docs/
│   └── data_notes.md        Dataset provenance and interpretation notes
├── rq1/                 Hub centrality
└── rq4/                 Co-targeted proteins
```

## Setup

The venv lives outside this iCloud-synced project folder and is symlinked in, since iCloud's storage optimization silently offloads a venv's compiled files otherwise:

```bash
mkdir -p ~/.venvs
python3 -m venv ~/.venvs/cosc421-network-analysis
cd python
ln -s ~/.venvs/cosc421-network-analysis .venv
.venv/bin/pip install -r requirements.txt
```

If a script suddenly can't find a data file that was there before, it's probably an iCloud-offloaded placeholder (`.<filename>.icloud` sitting next to where the real file should be) - open the real file once (in Finder, or `cat`/`wc -l` it) to force it back down, or `git checkout -- <path>` for anything that's committed.

## Data

Scripts read their inputs from the repo-root `data/` folder, the same data the R analysis uses:

- `data/CandidateDrug4Cancer/cancer_all.csv` — the CandidateDrug4Cancer compound-target table (73,770 rows; Ye et al., arXiv:2203.00836). See the top-level README for where this came from.
- `data/biogrid_human_ppi.tsv` — the human BioGRID PPI edge list (only needed by RQ1).

Both are the defaults in `cancer_network/paths.py`; pass `--input`/`--ppi` to point elsewhere.
