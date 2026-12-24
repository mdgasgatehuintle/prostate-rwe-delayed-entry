# Study protocol (draft, not registered)

**Status:** draft for registration (for example on OSF). **[FIX]** marks decisions still open. The
analysis script refuses real data until this document is registered and feasibility is confirmed.

## 1. Background and rationale

Alterations in *TP53*, *PTEN* and *RB1* are associated with worse outcomes in prostate cancer
(Hamid et al. 2019 and later work). That association is not the novelty here. It has
already been reported **in this same resource**: abstract A013 (Cresta Morgado et al. 2026) analysed 1,114
GENIE BPC patients and found worse OS with alterations in *TP53* (HR 2.6), *PTEN* (2.4), *RB1* (4.1) and all
three together (9.0).

That abstract does not mention delayed entry or left truncation, nor its time origin. Silence in an abstract
does not prove that the bias was ignored. **[FIX]** Ask the authors before registration.

What this study adds: the size of the bias in absolute survival, a treatment-based time origin, and whether the
published association changes when delayed entry is handled.

Clinico-genomic resources include only patients who lived long enough to be sequenced. Ignoring this
delayed entry overestimated median survival by more than one year in stage IV lung and colorectal
cancer in the same consortium (Brown et al. 2022). A comparable analysis in its prostate cohort was
not found in a non-systematic search on 2026-12-22. **[FIX]** Repeat that search in PubMed and Embase
before registration.

## 2. Objectives

1. **Primary.** Quantify how much ignoring delayed entry changes median overall survival (OS) after
   the first androgen receptor pathway inhibitor (ARPI).
2. **Key secondary.** Estimate how much the hazard ratio (HR) for the number of altered genes (*TP53*,
   *PTEN*, *RB1*) changes when delayed entry is ignored. The association itself is already published and is
   reported as context, not as a finding.

Why this order: in simulation, ignoring delayed entry inflated median survival in every scenario, but
distorted the HR mainly when altered tumors were sequenced later than the rest
([SIMULATION_STUDY.md](SIMULATION_STUDY.md)).

The study describes prognosis under routine treatment. It does **not** test whether gene status
predicts benefit from ARPIs, and it does not compare drugs.

## 3. Data

AACR Project GENIE BPC Prostate v1.0-public: 1,116 patients from DFCI, MSK, UHN and VICC, curated from
health records with PRISSMM. Access and terms: [DATA_ACCESS.md](DATA_ACCESS.md).

Points to confirm in the data before registration:

- Two official documents disagree on age at sequencing. The
  [release summary](https://www.aacr.org/wp-content/uploads/2026/03/20260313_Prostate-1.0-public_preview_graphics.pdf)
  reports **37 to 88 years**. The analytic data guide lists 18 to 56 as an eligibility criterion, the same
  wording as in the breast cancer guide, so it may be a copying error. `scripts/02_feasibility.R` reports the
  5th, 50th and 95th percentiles, which will settle it.
- Sequencing dates run from 2013 to 2018, so treatment patterns predate current practice.
- Coded values and column names, using `scripts/01_check_data.R`.

## 4. Design

Retrospective cohort with two nested analysis populations. **Unit of analysis:** patient. **Time zero:**
start of the first regimen containing abiraterone, enzalutamide, apalutamide or darolutamide.

**Eligibility, applied in this order**

1. Index prostate adenocarcinoma in the release
2. Received an ARPI, with start date and survival time known
3. Stage IV at diagnosis (including IVA/IVB), or distant metastasis recorded by time zero
4. At least one sequencing report with a date, issued before death
5. Alive and under follow-up after cohort entry (**defines the Primary Cohort for Objective 1**)
6. Sequenced specimen collected on or before time zero
7. *TP53*, *PTEN* and *RB1* all evaluable on that baseline specimen
8. Alive and under follow-up after the report of that specimen (**defines the Genomic Subcohort for Objective 2**)

Rules 1 to 5 define the **Primary Cohort**: because Objective 1 does not depend on baseline gene status,
it retains patients whose delayed sequencing came from a post-ARPI metastatic biopsy or a targeted panel
without copy-number calls. Rules 6 to 8 narrow the Primary Cohort to the **Genomic Subcohort** so that
alterations arising under ARPI pressure are not misclassified as baseline.

**Cohort entry:** the later of time zero and the report that made the patient eligible for that cohort.

| Cohort | Report that starts observation |
| :-- | :-- |
| Primary Cohort | The earliest valid report for the index cancer |
| Genomic Subcohort | The earliest report evaluable for the three genes, on a baseline specimen |

The two can differ. A patient whose first panel did not cover the three genes joins the subcohort only if
alive at a later, evaluable report. Counting from the first report would add immortal time. The feasibility
step reports how many patients this affects.

## 5. Exposure

Number of altered genes: 0, 1, or 2 or more, analysed as a linear term.

| Gene | Counts as altered |
| :-- | :-- |
| *TP53* | Truncating or missense variant, or deep deletion |
| *PTEN*, *RB1* | Truncating variant or deep deletion (copy-number value of -2 or lower) |

- A gene is **not evaluable** if the panel does not cover it. *PTEN* and *RB1* are also not evaluable
  when copy number is missing and no truncating variant is found.
- *PTEN* and *RB1* missense variants are treated as of uncertain significance.
- Not assessed: structural variants, biallelic loss, clonality and tumor purity. Low purity can hide
  deletions, which would push associations toward no effect.
- Some panels are tumor-only, so rare germline variants may remain.

## 6. Outcomes

| Role | Outcome | Variables |
| :-- | :-- | :-- |
| Primary | OS from ARPI start | `tt_os_g_days`, `os_g_status` |
| Secondary | Progression or death (imaging or oncologist) | `tt_pfs_i_or_m_g_days`, `pfs_i_or_m_g_status` |
| Secondary | Next treatment or death | `ttnt_ca_seq_days`, `ttnt_ca_seq_status` |

## 7. Statistical analysis

**Handling of entry.** Each model is fitted three ways:

| Method | Assumption |
| :-- | :-- |
| Naive | Everyone was observed from time zero; expected to be wrong |
| Risk-set adjustment | Entry is unrelated to survival, given the model's covariates |
| Sequenced before treatment only | No delayed entry; smaller and possibly different population |

0. **Positive control, before any prostate outcome is analysed.** The same estimators must recover the
   published bias in stage IV lung or colorectal cancer ([REPLICATION.md](REPLICATION.md)).
1. **Primary (on the full Primary Cohort).** Difference in median OS, naive minus adjusted, with a 95%
   percentile interval from 1,000 patient-level bootstrap samples. The smallest risk set before the
   median (`min_risk_set`) is reported alongside each left-truncated Kaplan-Meier estimate, because an
   estimate that rests on few patients is unstable.
2. **Key secondary (on the Genomic Subcohort).** Cox model stratified by institution, with age, stage IV
   at diagnosis, earlier docetaxel and liver metastasis. The result is the ratio of naive to adjusted HR
   per altered gene, with a 95% bootstrap interval. The HR has changed if that interval excludes 1. Both
   HRs are reported.
3. **Independence of entry.** Checked in each cohort, for the assumption that its analysis makes.
   - *Primary Cohort:* entry time alone in a Cox model, because the adjusted Kaplan-Meier curve assumes
     independence without covariates. Violation is plausible here: this cohort keeps patients biopsied after
     treatment started, often because the disease progressed.
   - *Genomic Subcohort:* entry time added to the adjusted model, given genes and covariates.

   In another clinico-genomic database this assumption did not hold, although the adjusted curve agreed with
   that of all patients until about the median (Backenroth et al. 2022). Estimates beyond the median are
   therefore not interpreted if the test suggests dependence. The test has limited power, so a non-significant
   result is not taken as proof. If the adjusted and sequenced-before-treatment estimates disagree, both are
   reported and neither is preferred.
4. **Proportional hazards.** Scaled Schoenfeld residuals. If violated, period-specific HRs are shown.
5. **Sensitivity.** No covariates; adding log PSA; no earlier docetaxel; no earlier masked regimen;
   *TP53* truncating variants only; specimens at any time; secondary outcomes.
6. **Exploratory.** Each gene adjusted for the others, with Holm correction.

PSA is left out of the primary model because it may be missing not at random and may lie on the path
between alteration and death. **[FIX]** Confirm with the study statistician.

## 8. Feasibility and go/no-go rule

`scripts/02_feasibility.R` reports counts without relating outcomes to gene status. The analysis
proceeds only if **all** of these hold:

- Enough deaths to detect an HR of 1.5 per altered gene with 80% power (computed from the observed
  exposure variance, assuming R² = 0.10 with covariates)
- At least 10 deaths per model parameter (5 parameters)
- At least 30 patients with no altered gene, and 30 with two or more

The third condition is the most likely to fail. With the prevalences in A013, 7% to 10% of patients would have
two or more altered genes, so about 310 to 420 eligible patients would be needed. This is an approximation: the
abstract does not define "alteration", and prevalence may be higher in treated metastatic disease.

If the rule fails, the key secondary objective is dropped or redefined before any outcome is examined
by gene status. The primary objective continues, because it does not depend on gene status. In that case the
code analyses it alone, together with its own independence test.

## 9. Limitations known in advance

- Patients come from four academic centers and were selected for sequencing.
- Castration-resistant and hormone-sensitive disease could not be separated with a dedicated
  variable identified in the guide. Earlier treatment is only a partial proxy. **[FIX]**
- Stage IV at diagnosis may include node-positive disease without distant metastasis.
- Earlier trial drugs are masked, so some "first" ARPIs may not be the first.
- No dose information. Death ascertainment varies by institution.
- Requiring an earlier specimen and a fully evaluable panel may select a different population.
- Residual confounding. No causal claim will be made.

## 10. Governance

- The data guide forbids redistribution. Only code, simulated data and aggregated results are
  published. Counts under 11 are hidden and the rest rounded in shareable tables.
- Patient-level data stay on the approved machine and are not uploaded to AI assistants unless the
  terms explicitly allow it.
- Ethics review or exemption for secondary use of de-identified data, obtained before analysis. medRxiv asks
  for a statement from an independent committee even for anonymized data, except openly available data, and
  GENIE requires registration and terms (<https://medrxiv.org/about/FAQ>). **[FIX]**
- Reporting: STROBE and RECORD. Deviations are logged with date and reason.
- Team: oncologist and biostatistician. **[FIX]**

## References

- Brown S, Lavery JA, Shen R, et al. Implications of selection bias due to delayed study entry in
  clinical genomic studies. *JAMA Oncol* 2022;8(2):287-291. PMID 34734967.
- Cresta Morgado P, Navarro V, Vilacampa G, et al. Genomic prognostic biomarkers in prostate cancer from the
  AACR GENIE cohort [abstract]. *Cancer Res* 2026;86(2_Suppl):A013. doi:10.1158/1538-7445.PROSTATECA26-A013.
- Backenroth D, Snider J, Shen R, et al. Accounting for delayed entry in analyses of overall survival
  in clinico-genomic databases. *Cancer Epidemiol Biomarkers Prev* 2022;31(6):1195-1201. PMID 35027431;
  PMCID PMC9377725.
- Hamid AA, et al. Compound genomic alterations of TP53, PTEN, and RB1 tumor suppressors in localized
  and metastatic prostate cancer. *Eur Urol* 2019;76:89-97.
- AACR Project GENIE Consortium. *Cancer Discov* 2017;7(8):818-831.
- GENIE BPC Prostate v1.0-public Analytic Data Guide, AACR, 2026.
