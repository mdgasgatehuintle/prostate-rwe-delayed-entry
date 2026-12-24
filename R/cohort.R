# Build the nested analysis cohorts: one row per patient, time zero = start of the first ARPI.
#
# - `primary` (Objective 1): all eligible metastatic ARPI-treated patients who entered GENIE via a
#   dated pre-death sequencing report and remained under follow-up after entry. Does not exclude
#   post-ARPI metastatic biopsies or panels lacking PTEN/RB1 copy-number coverage.
# - `data` (Objective 2, genomic subcohort): subset of `primary` with a baseline specimen collected
#   on or before ARPI start and evaluable TP53, PTEN and RB1 status.
#
# Each cohort starts observing a patient at the report that made the patient eligible for THAT cohort.

#' First regimen containing an ARPI, for the index cancer.
first_arpi <- function(regimen) {
  drugs <- as.matrix(regimen[, paste0("drugs_drug_", 1:5)])
  has <- function(names) rowSums(matrix(drugs %in% names, nrow(drugs))) > 0
  regimen$arpi <- has(STUDY$arpi)
  regimen$docetaxel <- has(STUDY$docetaxel)
  regimen$masked <- has(STUDY$masked_drug)
  regimen <- regimen[order(regimen$record_id, regimen$dx_reg_start_int, regimen$regimen_number), ]

  arpi <- regimen[regimen$arpi, ]
  first <- arpi[!duplicated(arpi$record_id), ]
  start <- first$dx_reg_start_int[match(regimen$record_id, first$record_id)]
  before <- !is.na(start) & !is.na(regimen$dx_reg_start_int) & regimen$dx_reg_start_int < start
  any_before <- function(flag) first$record_id %in% regimen$record_id[before & flag]
  first$prior_docetaxel <- any_before(regimen$docetaxel)
  # A masked earlier regimen may itself have contained an ARPI.
  first$prior_masked <- any_before(regimen$masked)
  first
}

#' PSA closest to, and not after, time zero within the pre-specified window.
baseline_psa <- function(tumor_marker, ids, start) {
  psa <- tumor_marker[
    tumor_marker$tm_type == "PSA" & tumor_marker$tm_result_units %in% STUDY$psa_units &
      !is.na(tumor_marker$tm_num_result),
  ]
  psa$start <- start[match(psa$record_id, ids)]
  gap <- psa$start - psa$dx_tm_days
  psa <- psa[!is.na(gap) & gap >= 0 & gap <= STUDY$psa_window_days, ]
  psa <- psa[order(psa$record_id, -psa$dx_tm_days), ]
  psa <- psa[!duplicated(psa$record_id), ]
  psa$tm_num_result[match(ids, psa$record_id)]
}

#' Assemble the primary survival cohort and nested genomic subcohort, recording every exclusion.
#'
#' Delayed entry: a patient could not have been observed to die before the report that brought them in.
#' `entry` is `max(0, report day - ARPI start day)`, where the report is
#'   - primary cohort: the earliest report, since any report is enough to be included;
#'   - genomic subcohort: the earliest report that is evaluable for the three genes. Using an earlier,
#'     non-evaluable report would add immortal time: patients who died between the two reports are
#'     absent from the subcohort, so that interval contains no deaths by construction.
#'
#' @return list(primary = Objective 1 data.frame, data = Objective 2 genomic data.frame,
#'   attrition = data.frame, notes = counts to disclose)
build_cohort <- function(src, tp53_missense = TRUE, allow_late_specimen = FALSE) {
  attrition <- data.frame(step = character(), n = integer())
  log_step <- function(label, ids) {
    attrition[nrow(attrition) + 1, ] <<- list(label, length(unique(ids)))
  }
  log_step("Patients in the release", src$patient$record_id)

  cancer <- src$cancer[is_yes(src$cancer$redcap_ca_index), ]
  cancer <- cancer[order(cancer$record_id, cancer$ca_seq), ]
  cancer <- cancer[!duplicated(cancer$record_id), ]
  log_step("Index prostate cancer", cancer$record_id)

  key <- function(d) paste(d$record_id, d$ca_seq)
  regimen <- src$regimen[key(src$regimen) %in% key(cancer), ]
  arpi <- first_arpi(regimen)
  log_step("Received an ARPI", arpi$record_id)

  d <- merge(cancer, arpi[, setdiff(names(arpi), c("ca_seq", "redcap_ca_index"))], by = "record_id")
  d$institution <- src$patient$institution[match(d$record_id, src$patient$record_id)]
  d <- d[!is.na(d$dx_reg_start_int) & !is.na(d$tt_os_g_days) & d$tt_os_g_days > 0 &
    d$os_g_status %in% 0:1, ]
  log_step("ARPI start and survival time known", d$record_id)

  d$denovo_stage_iv <- is_stage_iv(d$stage_dx)
  metastatic <- d$denovo_stage_iv |
    (!is.na(d$dx_to_dmets_days) & d$dx_to_dmets_days <= d$dx_reg_start_int)
  d <- d[metastatic, ]
  log_step("Stage IV at diagnosis or distant metastasis by ARPI start", d$record_id)

  tests <- src$panel_test[key(src$panel_test) %in% key(d), ]
  n_post_death <- length(unique(tests$record_id[is_yes(tests$cpt_report_post_death)]))
  tests <- tests[!is.na(tests$dx_cpt_rep_days) & !is_yes(tests$cpt_report_post_death), ]
  tests <- tests[order(tests$record_id, tests$dx_cpt_rep_days, tests$cpt_number), ]
  log_step("Sequencing report dated and issued before death", tests$record_id)

  first_rep <- tests[!duplicated(tests$record_id), c("record_id", "dx_cpt_rep_days")]
  names(first_rep)[2] <- "first_cpt_rep_days"
  d <- merge(d, first_rep, by = "record_id")
  d$entry <- pmax(0, d$first_cpt_rep_days - d$dx_reg_start_int)
  late <- d$tt_os_g_days <= d$entry
  n_never_at_risk <- sum(late)
  d <- d[!late, ]
  log_step("Alive and followed after cohort entry (primary cohort)", d$record_id)

  psa <- baseline_psa(src$tumor_marker, d$record_id, d$dx_reg_start_int)
  liver_day <- d$dx_to_dist_mets_liver_days
  primary <- data.frame(
    id = d$record_id,
    site = d$institution,
    age_start = d$age_dx + d$dx_reg_start_int / 365.25,
    age_sequencing = d$age_dx + d$first_cpt_rep_days / 365.25,
    denovo_stage_iv = as.integer(d$denovo_stage_iv),
    prior_docetaxel = as.integer(d$prior_docetaxel),
    prior_masked = as.integer(d$prior_masked),
    liver_mets = as.integer(!is.na(liver_day) & liver_day <= d$dx_reg_start_int),
    log_psa = log1p(psa),
    entry = d$entry,
    time = d$tt_os_g_days,
    event = as.integer(d$os_g_status),
    pfs_time = d$tt_pfs_i_or_m_g_days,
    pfs_event = as.integer(d$pfs_i_or_m_g_status),
    ttnt_time = d$ttnt_ca_seq_days,
    ttnt_event = as.integer(d$ttnt_ca_seq_status)
  )
  stopifnot(!anyDuplicated(primary$id), all(primary$time > primary$entry), all(primary$entry >= 0))

  # Alterations found in a specimen taken after treatment may be a consequence of it.
  tests <- tests[tests$record_id %in% d$record_id, ]
  tests$start <- d$dx_reg_start_int[match(tests$record_id, d$record_id)]
  on_time <- !is.na(tests$dx_path_proc_cpt_days) & tests$dx_path_proc_cpt_days <= tests$start
  if (!allow_late_specimen) tests <- tests[on_time, ]
  log_step(
    if (allow_late_specimen) "Specimen at any time (sensitivity)" else "Specimen taken by ARPI start",
    tests$record_id
  )

  status <- classify_samples(
    data.frame(sample = tests$cpt_genie_sample_id, assay = tests$cpt_seq_assay_id),
    src$mutations, src$cna, src$panel_genes, tp53_missense
  )
  tests <- cbind(tests, status[, c(STUDY$genes, "evaluable", "n_altered")])
  n_not_evaluable <- length(setdiff(tests$record_id, tests$record_id[tests$evaluable]))
  tests <- tests[tests$evaluable, ]
  tests <- tests[order(tests$record_id, tests$dx_cpt_rep_days, tests$cpt_number), ]
  tests <- tests[!duplicated(tests$record_id), ]
  log_step("TP53, PTEN and RB1 all evaluable", tests$record_id)

  genomic <- merge(
    primary,
    tests[, c("record_id", "dx_cpt_rep_days", STUDY$genes, "n_altered")],
    by.x = "id", by.y = "record_id"
  )
  in_d <- match(genomic$id, d$record_id)
  n_earlier_non_eval <- sum(genomic$dx_cpt_rep_days > d$first_cpt_rep_days[in_d])
  genomic$entry <- pmax(0, genomic$dx_cpt_rep_days - d$dx_reg_start_int[in_d])
  genomic$dx_cpt_rep_days <- NULL
  late <- genomic$time <= genomic$entry
  n_never_at_risk_genomic <- sum(late)
  genomic <- genomic[!late, ]
  log_step("Alive and followed after that report (genomic subcohort)", genomic$id)
  stopifnot(!anyDuplicated(genomic$id), all(genomic$time > genomic$entry), all(genomic$entry >= 0))

  list(
    primary = primary,
    data = genomic,
    attrition = attrition,
    notes = c(
      reports_after_death = n_post_death,
      never_at_risk_after_entry = n_never_at_risk,
      no_evaluable_sample = n_not_evaluable,
      earlier_report_before_evaluable_panel = n_earlier_non_eval,
      never_at_risk_after_evaluable_report = n_never_at_risk_genomic,
      earlier_masked_regimen_primary = sum(primary$prior_masked),
      earlier_masked_regimen = sum(genomic$prior_masked)
    )
  )
}
