# Network Analysis of FDA-Approved Cancer Drugs and Protein Interactions

A network-analysis project studying how FDA-approved cancer drugs connect to their protein targets and the broader human protein-protein interaction (PPI) network, using R and `igraph`. Originally built as a team project for COSC 421 (Network Science); this repo continues and extends that work.

## Research questions

- **RQ1** — Which human proteins act as central hubs in the drug–target interaction network, and what does their centrality suggest about sensitivity or resistance? ([RQ1-RQ4](RQ1-RQ4))
- **RQ2** — Do drugs cluster into communities that target similar regions of the PPI network, suggesting shared mechanisms of action or cross-reactivity? ([RQ2](RQ2))
- **RQ3** — Which protein targets act as "bridges," hit by drugs from multiple distinct communities? ([RQ3](RQ3))
- **RQ4** — Which proteins are co-targeted by multiple drugs, and what does that imply about synergistic or unintended effects? ([RQ1-RQ4](RQ1-RQ4))

## Repository structure

```
.
├── docs/           Project proposal, progress report, and final report
├── data/           Small reference/summary data used across research questions
├── RQ1-RQ4/        Hub centrality (RQ1) and co-targeted proteins (RQ4) — original R analysis
├── RQ2/            Drug community detection in the PPI network — original R analysis
├── RQ3/            Bridge-protein analysis between drug communities — original R analysis
└── python/         Ongoing audit + Python reproduction of each RQ (see python/README.md)
```

Each `RQ*` folder is self-contained with its own `README.md`, R code (`rcode/`), inputs (`data/`), and generated outputs (`results/`).

## Python audit and reproduction

[`python/`](python/) is an in-progress effort to audit and reproduce the original R analysis in Python, one research question at a time. It already surfaced a few real issues with the original methodology (an identifier-matching bug in RQ1/RQ4, a no-op filter in RQ2, imprecise terminology in RQ3) — see [`python/README.md`](python/README.md) and [`python/docs/source_and_methodology_audit.md`](python/docs/source_and_methodology_audit.md) for details. RQ1/RQ4 has a working, tested implementation; RQ2 and RQ3 are not started yet.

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
