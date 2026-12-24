# When do survival estimates in clinico-genomic data go wrong?

**First ARPI in advanced prostate cancer, tumor-suppressor alterations, and the bias of being
sequenced late.**

Patients enter a clinico-genomic database only if they live long enough to be sequenced. Those who died
earlier are invisible, so survival looks better than it was. This project measures that bias in
real-world prostate cancer data and tests whether it changes what we conclude about *TP53*, *PTEN* and
*RB1*.

[![CI](https://github.com/mdgasgatehuintle/prostate-rwe-delayed-entry/actions/workflows/ci.yml/badge.svg)](https://github.com/mdgasgatehuintle/prostate-rwe-delayed-entry/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25554102.svg)](https://doi.org/10.5281/zenodo.25554102)
[![License: MIT](https://img.shields.io/badge/License-MIT-0b2545.svg)](LICENSE)
[![R 4.1+](https://img.shields.io/badge/R-4.1%2B-276DC3.svg)](https://www.r-project.org/)

> **Status: protocol and code ready, no prostate results yet.** Everything shown below comes from simulated
> data with invented parameters. The estimators recovered a published colorectal result
> ([positive control](docs/REPLICATION.md)). Feasibility and registration are pending.

![Simulated survival curves, higher when delayed entry is ignored](docs/figures/simulated_curves.png)

## What the simulation already shows

True HR 1.50, true median 900 days ([details](docs/SIMULATION_STUDY.md)):

| If patients sequenced late are... | Ignoring it gives | Adjusting gives |
| :-- | :-- | :-- |
| Similar to the rest | HR 1.54, median 1,110 days | HR 1.51, median 904 days |
| Mostly those with altered tumors | **HR 1.24**, median 984 days | HR 1.50, median 905 days |

Absolute survival is inflated in both cases. The hazard ratio is distorted mainly in the second.

## Quick start

Needs R 4.1 or later. The analysis uses only `survival`, which ships with standard R installations.

```bash
./run_demo.sh            # simulate, check, assess feasibility and analyse, in under a minute
Rscript tests/run.R      # test suite, needs the testthat package
```

With GENIE data, follow [docs/DATA_ACCESS.md](docs/DATA_ACCESS.md).

## Design choices that protect the result

| Risk | Safeguard |
| :-- | :-- |
| Choosing the question after seeing the answer | Feasibility never relates outcomes to gene status, and a test checks it |
| Trusting code that was never proven on real data | It must first recover a published lung or colorectal result |
| Analysing before registering | With real data the analysis needs a feasibility decision and a registration URL. NO-GO blocks every analysis by gene |
| Counting unknown genes as normal | A gene the panel did not measure is "not evaluable", not "intact" |
| Calling treatment-induced changes baseline | Specimens taken after treatment are excluded from the main analysis |
| Trusting the correction blindly | The independence assumption is tested and cross-checked in patients without delayed entry |
| Leaking patient information | Shareable tables hide small counts and round the rest |
| Confusing simulated and real data | Simulated identifiers are marked, kept apart and refused if mixed |

## Workflow

| Script | Purpose |
| :-- | :-- |
| `scripts/00_simulate_data.R` | Simulated release with the documented file and column names |
| `scripts/01_check_data.R` | Compares files with the expected columns and lists coded values |
| `scripts/02_feasibility.R` | Attrition, events and go/no-go decision |
| `scripts/03_analysis.R` | Pre-specified analysis |
| `scripts/04_simulation_study.R` | Performance of the estimators when the truth is known |
| `scripts/05_replicate_published.R` | Positive control against a published result |
| `scripts/06_precision.R` | Precision and power by cohort size |

Documents: [protocol](docs/PROTOCOL.md) · [registration text](docs/OSF_REGISTRATION.md) ·
[positive control](docs/REPLICATION.md) · [precision](docs/PRECISION.md) · [data access](docs/DATA_ACCESS.md)

## Limitations

- Associations are prognostic. They do not show who benefits from an ARPI.
- The cohort is selected, academic, and sequenced between 2013 and 2018. AACR's
  [release summary](https://www.aacr.org/wp-content/uploads/2026/03/20260313_Prostate-1.0-public_preview_graphics.pdf)
  reports ages of 37 to 88 years at sequencing, but the data guide says 18 to 56. To be settled at feasibility.
- The association between these genes and survival is already published in this same dataset
  ([Cresta Morgado et al. 2026](https://doi.org/10.1158/1538-7445.PROSTATECA26-A013)). The contribution here is
  the size of the delayed-entry bias, and whether it changes that association.
- Column names come from public guides and have not been tested on the real files.
- Not a medical device, and not for patient care.

## Data and license

Data: AACR Project GENIE BPC Prostate v1.0-public, not included and not redistributable. Code: MIT.
AI assistance is disclosed in [AI_USE_STATEMENT.md](AI_USE_STATEMENT.md).

## Author

**Adrian Gasga Tehuintle, MD, MSc** ·
[ORCID 0009-0007-1405-6805](https://orcid.org/0009-0007-1405-6805) ·
Archived version 0.3.0: [10.5281/zenodo.25554102](https://doi.org/10.5281/zenodo.25554102)
