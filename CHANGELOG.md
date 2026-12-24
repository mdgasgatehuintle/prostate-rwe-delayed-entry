# Changelog

## 0.3.1 - 2026-12-23

- **Fixed immortal time in the genomic subcohort.** 0.3.0 started observation at each patient's first report, even
  when a later report was the one that made the patient eligible. Entry is now that later report. The primary
  cohort is unchanged. Any genomic estimate obtained with 0.3.0 must be recomputed.
- Independence of entry is now also tested in the primary cohort, without gene status, and runs after a NO-GO.
  Medians of patients sequenced before treatment are reported next to it.
- Feasibility reports age at sequencing. Two official AACR documents disagree on it, and both are now cited.
- Corrected what Backenroth et al. 2022 is cited for: entry was not independent in their database.
- `AI_USE_STATEMENT.md`: reviews that other documents list as pending are marked as pending again.
- Registration text: the data have been downloaded.

## 0.3.0 - 2026-12-22

- Decoupled the **Primary Cohort** (Objective 1: absolute survival bias across all eligible sequenced patients)
  from the nested **Genomic Subcohort** (Objective 2: baseline specimen and *TP53*/*PTEN*/*RB1* evaluability),
  anchoring `entry` in both cohorts to each patient's earliest valid GENIE sequencing report (`R/cohort.R`,
  `R/feasibility.R`, `R/models.R`, `scripts/03_analysis.R`).
- Hardened Stage IV matching via `is_stage_iv()` to recognize AJCC substages (`Stage IVA`, `Stage IVB`,
  `Stage IV NOS`) without false matches on Stages I-III (`R/io.R`, `R/replication.R`).
- Corrected the GENIE BPC Prostate age-range note (`37-88` years at sequencing rather than `18-56`) and
  completed the full citation for Backenroth et al. (*Cancer Epidemiol Biomarkers Prev* 2022;31:1195-1201,
  PMC9377725).
- Verified end-to-end execution and test suite on macOS (`R 4.4.2`).

## 0.2.2 - 2026-12-22

- Fixed: a NO-GO decision blocked the primary objective, although the protocol lets it continue. It now runs alone,
  and nothing by gene status is computed.

## 0.2.1 - 2026-12-22

- Abstract A013 read in full. It used the same dataset and genes, so the association is no longer a study
  question. The key secondary objective is now how much the hazard ratio changes when delayed entry is ignored.
- Precision of that change, and deaths needed, using the published prevalences (`docs/PRECISION.md`).

## 0.2.0 - 2026-12-22

- Positive control: reproduces the published lung and colorectal result before the prostate analysis
  (`R/replication.R`, `scripts/05_replicate_published.R`). Tested on simulated data only.
- Precision of the primary objective by cohort size (`docs/PRECISION.md`).
- Registration text for OSF (`docs/OSF_REGISTRATION.md`).
- Protocol: acknowledges conference abstract A013, which overlaps the key secondary objective.
- Citation metadata for a Zenodo DOI.

## 0.1.0 - 2026-12-22

- Protocol, feasibility, analysis and simulation study. Never published.
