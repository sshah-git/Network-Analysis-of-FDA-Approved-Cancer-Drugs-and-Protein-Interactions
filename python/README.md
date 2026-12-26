# Python audit and reproduction

A from-scratch Python reproduction of the original R analysis (`RQ1-RQ4/`, `RQ2/`, `RQ3/`), going research question by research question. Each `rq*/` folder audits the original approach and reproduces it (with fixes where the original had a real bug) in Python.

This grew out of an earlier audit session (`docs/source_and_methodology_audit.md`) that found several concrete issues in the original analysis before any Python code was written - see that file for the full writeup. The short version:

- CandidateDrug4Cancer is a broad drug-target-interaction benchmark (preclinical + clinical + FDA-approved compounds), not an FDA-approved-only cohort - the original report overstates this.
- RQ1/RQ4's BioGRID-to-target matching used ChEMBL's full descriptive target names directly against BioGRID gene symbols, which matches nothing; a gene-symbol mapping step is required first.
- RQ2's oncology filter silently no-ops.
- RQ3's "bridge proteins" are a cross-community label, not graph-theoretic bridging.

Progress: **RQ1/RQ4 done** (code + audit written, verified against synthetic fixtures - see [`rq1/README.md`](rq1/README.md) for what's still pending against the real dataset). RQ2 and RQ3 not started yet.

## Layout

```
python/
├── cancer_network/     Shared package: data loading, gene-symbol mapping, PPI loading
├── data/
│   └── target_mapping.csv   Normalized ChEMBL target -> gene symbol map (from RQ3/data/target_name_clean.csv)
├── docs/
│   └── source_and_methodology_audit.md
└── rq1/                 RQ1 (hub centrality) + RQ4 (co-targeted proteins)
```

## Setup

```bash
cd python
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

## Data

Scripts read their inputs from the repo-root `data/` folder, the same data the original R analysis uses:

- `data/CandidateDrug4Cancer/cancer_all.csv` — the CandidateDrug4Cancer compound-target table (73,770 rows; Ye et al., arXiv:2203.00836). See the top-level README for where this came from.
- `data/biogrid_human_ppi.tsv` — the human BioGRID PPI edge list.

Both are the defaults in `cancer_network/paths.py`; pass `--input`/`--ppi` to point elsewhere.
