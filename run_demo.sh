#!/usr/bin/env bash
# Full trial run on simulated data. Needs R and its bundled `survival` package only.
set -euo pipefail
cd "$(dirname "$0")"
unset GENIE_DATA_DIR
Rscript scripts/00_simulate_data.R
Rscript scripts/01_check_data.R
Rscript scripts/02_feasibility.R
N_BOOT="${N_BOOT:-200}" Rscript scripts/03_analysis.R
N_BOOT="${N_BOOT:-200}" Rscript scripts/05_replicate_published.R CRC
