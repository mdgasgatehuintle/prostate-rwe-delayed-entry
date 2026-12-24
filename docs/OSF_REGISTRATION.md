# Registration text for OSF

Draft answers that follow the 25 items of the secondary-data preregistration template by
[van den Akker et al.](https://doi.org/10.15626/MP.2020.2625). The OSF form may group them differently.
**[FIX]** marks what must be completed before submitting. The detailed plan is [PROTOCOL.md](PROTOCOL.md);
if the two disagree, correct them before registering.

## Study information

**1. Title.** Delayed entry and survival after the first androgen receptor pathway inhibitor (ARPI) in
clinico-genomic prostate cancer data: a retrospective cohort study.

**2. Authors.** Adrian Gasga Tehuintle, ORCID 0009-0007-1405-6805. **[FIX]** Biostatistician and oncologist.

**3. Research questions.**

1. How much is median overall survival (OS) after the first ARPI overestimated when delayed entry is ignored?
2. How much does the hazard ratio (HR) for the number of altered genes among *TP53*, *PTEN* and *RB1* change
   when delayed entry is ignored?

**4. Hypotheses.** Frequentist framework.

- H1, directional: ignoring delayed entry gives a longer median OS than risk-set adjustment. Patients who died
  before sequencing cannot be in the database, and the same bias was shown in lung and colorectal cohorts.
- H2, two-sided: the HR differs when delayed entry is ignored. The direction is not predicted, because it
  depends on whether altered tumors are sequenced later.
- That more altered genes go with shorter OS is already published in this dataset. It is not a hypothesis here.

## Data description

**5. Dataset.** AACR Project GENIE BPC Prostate v1.0-public: 1,116 patients, with clinical data curated from
health records using PRISSMM and tumor sequencing.

**6. Openness.** Public after registration and acceptance of terms. Redistribution is not allowed.

**7. Access.** Synapse `syn73719283`. AACR has announced a move away from Synapse on 2026-12-31. **[FIX]** New
location.

**8. Access dates.** Downloaded by A. Gasga Tehuintle by 2026-12-23. **[FIX]** Exact date, release version, and
what had been looked at before registering: file names, columns, counts, or outcomes. Date for each co-author.

**9. Data collection.** Routine care at DFCI, MSK, UHN and VICC, sequencing from 2013 to 2018. Academic centers
and patients selected for sequencing, so not representative of all patients. Public AACR GENIE BPC Prostate
documents disagree on age at sequencing: 37 to 88 years in the
[release summary](https://www.aacr.org/wp-content/uploads/2026/03/20260313_Prostate-1.0-public_preview_graphics.pdf),
18 to 56 in the data guide. **[FIX]** Report the percentiles from the feasibility step.

**10. Codebook.** GENIE BPC Prostate v1.0-public Analytic Data Guide (AACR, 2026).

## Variables

**11. Manipulated variables.** None. Observational study.

**12. Measured variables.**

- Outcome: OS from ARPI start (`tt_os_g_days`, `os_g_status`).
- Entry: the later of ARPI start and the report that made the patient eligible: the earliest valid report for Q1,
  and the earliest report evaluable for the three genes for Q2.
- Exposure (Genomic Subcohort): number of altered genes (0, 1, 2 or more), linear. Definitions in PROTOCOL section 5.
- Covariates: age at ARPI start, stage IV at diagnosis, earlier docetaxel, liver metastasis. Stratified by
  institution.

**13. Inclusion, exclusion and sample size.** PROTOCOL section 4 defines two nested populations: the Primary
Cohort for Q1 (rules 1-5, without excluding post-ARPI biopsies or panels lacking copy-number calls) and the
Genomic Subcohort for Q2 (rules 6-8, baseline specimen and all three genes evaluable). At most 1,116 patients;
eligible counts are reported by the feasibility step without relating outcomes to gene status.

**14. Missing data.** Unknown until the feasibility step. Patients without a date, survival time or evaluable genes
are excluded and counted. A gene not covered by the panel is "not evaluable", never "not altered". PSA is used only in a
sensitivity analysis.

**15. Outliers.** None removed. Impossible values, such as follow-up ending before entry, are excluded and counted.

**16. Weights.** None available or used.

## Knowledge of the data

**17. Previous work on this dataset.** None by A. Gasga Tehuintle. **[FIX]** Co-authors.

**18. Prior knowledge.** The author has read the public data guide and knows of:

- Brown et al. 2022, which reports the bias in lung and colorectal cohorts of the same consortium. The author
  reproduced its colorectal estimate from the table posted with the article ([REPLICATION.md](REPLICATION.md)).
- Backenroth et al. 2022, in which delayed entry was not independent of survival in another database.
- Abstract A013, "Genomic prognostic biomarkers in prostate cancer from the AACR GENIE cohort" (*Cancer Res*
  2026;86(2_Suppl):A013). It used **this same dataset** (1,114 patients). Univariable HRs for OS: *TP53* 2.6,
  *PTEN* 2.4, *RB1* 4.1, all three 9.0. Prevalences: *TP53* 25%, *PTEN* 15%, *RB1* 4%. The author therefore knows
  the direction and size of the gene associations. The abstract does not mention delayed entry. **[FIX]** Authors'
  answer.

An AI assistant helped draft the protocol and code. It had no access to patient data.

## Analyses

**19. Models.**

- Q1: Kaplan-Meier medians with and without risk-set adjustment. Difference with a 95% percentile interval from
  1,000 patient-level bootstrap samples, seed 20261222.
- Q2: Cox model with delayed entry, Efron ties, stratified by institution.

**20. Effect sizes of interest.** Q1: 3 months in median OS, considered enough to alter an external-control
comparison. **[FIX]** Oncologist to confirm. Q2: a ratio of naive to
adjusted HR outside 0.90 to 1.10. **[FIX]** Biostatistician to confirm.

**21. Precision and power.** [PRECISION.md](PRECISION.md). In simulated cohorts of 200 and 400 patients, the standard
error for Q1 was about 2.0 and 1.4 months. The same file gives the precision expected for Q2 and the deaths
needed.

**22. Inference criteria.** Q1: H1 is supported if the 95% interval of the difference lies above zero. Q2: the HR has
changed if the 95% bootstrap interval of the ratio excludes 1. Each question has one main test. Other analyses are
reported without claims of significance, except single-gene models, which use Holm correction.

**23. If assumptions fail.** Independence of entry: tested in both cohorts, and compared with patients sequenced
before treatment. If dependence is suggested, survival beyond the median is not interpreted. If the estimates disagree, both are reported and neither is preferred. Non-proportional hazards: period-specific HRs. If the
feasibility rule fails, Q2 is dropped or redefined before any outcome is examined by gene status.

**24. Robustness.** Sensitivity analyses in PROTOCOL section 7. As a positive control, the same estimators must first
recover the published lung or colorectal result ([REPLICATION.md](REPLICATION.md)).

**25. Exploratory analyses.** Single-gene models and secondary outcomes, labeled as exploratory.

## Before pressing "Register"

- [ ] Every **[FIX]** is resolved here and in PROTOCOL.md
- [ ] Co-authors have approved the text
- [ ] The registered commit is noted: `git rev-parse HEAD`
- [ ] After registering, the URL is in `REGISTRATION.txt`, on the first line
