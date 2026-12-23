# Positive control: reproduce a published result first

If this code cannot recover a known result from the same consortium, its prostate results cannot be
trusted. This step runs **before** the prostate outcome analysis.

**Status:** Estimator positive control (Option 2, authors' de-identified Stage IV CRC table,
`N = 659`) **verified on 2026-12-22**: `38.1` months unadjusted vs `25.1` months adjusted,
overestimation **`13.0` months** (95% bootstrap CI `9.2` to `16.1`, `425` deaths, `min_risk_set = 27`;
published: **`13.0` months**, verdict `REPRODUCED`). Full release-to-cohort replication (Option 1,
from raw GENIE BPC CRC/NSCLC files) remains pending data access.

## Targets

Brown et al., *JAMA Oncol* 2022;8(2):287-291, [PMC9190030](https://pmc.ncbi.nlm.nih.gov/articles/PMC9190030/).
Overall survival from diagnosis, entry at genomic sequencing.

| Cohort | Patients | Published overestimation of median survival |
| :-- | --: | --: |
| Stage IV colorectal | 659 | 13.0 months |
| Stage IV non-small cell lung | 727 | 12.0 months |

## Rule fixed in advance

| Verdict | Condition | Consequence |
| :-- | :-- | :-- |
| Reproduced | Within 3 months, and cohort size within 10% | Continue |
| Same bias, different cohort size | Within 3 months only | Explain who differs, then continue |
| Same direction only | Overestimation with an interval above zero | Review the cohort definition first |
| Not reproduced | Anything else | Stop |

Three months is a judgement, about a quarter of the published difference.

## Why an exact match is not expected

- The article does not state which data release it used. Public releases have changed since.
- It does not say whether entry is the date the test was ordered or reported. This code uses the report.
- Individual medians appear only in its figures, so only the difference is compared.

## How to run it

**Option 1, GENIE BPC releases.** Request NSCLC and CRC access together with prostate
([DATA_ACCESS.md](DATA_ACCESS.md)).

```bash
Rscript scripts/05_replicate_published.R CRC   /path/to/CRC_release
Rscript scripts/05_replicate_published.R NSCLC /path/to/NSCLC_release
```

**Option 2, the authors' de-identified colorectal data**, posted at
<https://github.com/slb2240/delayed_entry_clin_genom_studies>. Read its terms, download it, and run the
script once to see the column names. Then name the entry, time and event columns and the time unit:

```bash
Rscript scripts/05_replicate_published.R CRC crc_stage_iv_os_dx_data.csv \
  tt_cpt_report_mos tt_os_dx_mos os_status_dx months
```

Option 2 checks the estimators only. Option 1 also checks how the cohort is built from the release, which
is where most errors would occur, so option 2 does not replace it.
