# Network Analysis of Cancer Drug-Target and Protein Interactions

A network-analysis project studying how cancer-associated drug candidates connect to their protein targets and the broader human protein-protein interaction (PPI) network, using R and `igraph`. The drug-target dataset (CandidateDrug4Cancer, Ye et al., arXiv:2203.00836) spans preclinical, clinical, and FDA-approved compounds — a broad drug-discovery benchmark, not an FDA-approved-only cohort; see [`python/docs/data_notes.md`](python/docs/data_notes.md) for the distinction. Originally built as a team project for COSC 421 (Network Science); this repo continues and extends that work.

## Research questions

- **RQ1** — To what extent does the number of cancer-associated compounds tested against a protein correspond to its network centrality within the human protein-protein interaction network? ([RQ1-RQ4](RQ1-RQ4))
- **RQ2** — Do drugs cluster into communities that target similar regions of the PPI network, suggesting shared mechanisms of action or cross-reactivity? ([RQ2](RQ2))
- **RQ3** — Which protein targets act as "bridges," hit by drugs from multiple distinct communities? ([RQ3](RQ3))
- **RQ4** — Which proteins are co-targeted by multiple drugs, and what does that imply about synergistic or unintended effects? ([RQ1-RQ4](RQ1-RQ4))

## Repository structure

```
.
├── docs/           Project proposal, progress report, and final report
├── data/           Small reference/summary data used across research questions
├── RQ1-RQ4/        Hub centrality (RQ1) and co-targeted proteins (RQ4) — R analysis
├── RQ2/            Drug community detection in the PPI network — R analysis
├── RQ3/            Bridge-protein analysis between drug communities — R analysis
└── python/         Python implementation of each RQ (see python/README.md)
```

Each `RQ*` folder is self-contained with its own `README.md`, R code (`rcode/`), inputs (`data/`), and generated outputs (`results/`).

## Python implementation

[`python/`](python/) is an in-progress port of the analysis to Python, research question by research question — faster to run on the full dataset, with a few extra features and cleaner visualizations than the original plots. See [`python/README.md`](python/README.md). RQ1 and RQ4 have a working analysis (split into their own folders there, since RQ4 doesn't need the PPI network RQ1 does) - RQ1 in particular has also been through a methodology review (target-mapping validation, an independent research-attention check, significance testing - see [`python/rq1/README.md`](python/rq1/README.md)); RQ2 and RQ3 are next.

## Data sources

Several source datasets are too large to store in the repo and are documented per-folder with download links instead:

- **BioGRID** protein-protein interaction data — [thebiogrid.org/downloads.php](https://thebiogrid.org/downloads.php). The filtered human-only edge list derived from it is committed at [`data/biogrid_human_ppi.tsv`](data/biogrid_human_ppi.tsv); the raw release (~1.2GB) is not, since it's over GitHub's file size limit.
- **CandidateDrugs4Cancer** drug–target dataset — [Google Drive link](https://drive.google.com/file/d/1gXpGc5UhAYB9zVYnSl6E2MEaWfl5w98O/view)
- **FDA** drug application/approval data (used in RQ2, `RQ2/data/fda/`)

Small derived/summary files from these sources live in `data/` — see [`data/README.md`](data/README.md).

## Setup

Analysis is in R. Install the packages used across the project:

```r
install.packages(c("igraph", "readr", "dplyr", "tidyverse"))
```

Run scripts with the repository root as the working directory, e.g.:

```r
source("RQ3/rcode/rq3_bridge_proteins.R")
```

## Reports

- [`docs/proposal.pdf`](docs/proposal.pdf) — initial project proposal
- [`docs/progress_report.pdf`](docs/progress_report.pdf) — midpoint progress report
- [`docs/final_report.pdf`](docs/final_report.pdf) — final write-up of methods and results
