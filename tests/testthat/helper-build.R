# A tiny hand-made release in which the correct answer for every patient is known.
# Each patient isolates one rule; see the expectations in test-cohort.R.
tiny_release <- function() {
  ids <- c(
    "OK_EARLY", "OK_LATE", "NO_ARPI", "NOT_METASTATIC", "LATE_SPECIMEN", "POST_DEATH",
    "SMALL_PANEL", "DIED_BEFORE_ENTRY"
  )
  n <- length(ids)
  regimen <- data.frame(
    record_id = ids, ca_seq = 0, redcap_ca_index = "Yes", regimen_number = 2,
    drugs_drug_1 = ifelse(ids == "NO_ARPI", "Bicalutamide", "Enzalutamide"),
    drugs_drug_2 = NA, drugs_drug_3 = NA, drugs_drug_4 = NA, drugs_drug_5 = NA,
    dx_reg_start_int = 100, os_g_status = 1, tt_os_g_days = 500,
    pfs_i_or_m_g_status = 1, tt_pfs_i_or_m_g_days = 200,
    ttnt_ca_seq_status = 1, ttnt_ca_seq_days = 250
  )
  regimen$tt_os_g_days[ids == "DIED_BEFORE_ENTRY"] <- 40
  # OK_EARLY: docetaxel before, and a second ARPI later that must be ignored.
  extra <- regimen[c(1, 1), ]
  extra$drugs_drug_1 <- c("Docetaxel", "Abiraterone Acetate")
  extra$regimen_number <- c(1, 3)
  extra$dx_reg_start_int <- c(10, 400)
  extra$tt_os_g_days <- c(590, 200)
  report <- c(90, 160, 90, 90, 130, 700, 90, 160)
  specimen <- c(50, 60, 50, 50, 120, 50, 50, 60)
  src <- list(
    patient = data.frame(record_id = ids, institution = "S1"),
    cancer = data.frame(
      record_id = ids, ca_seq = 0, redcap_ca_index = "Yes", age_dx = 60,
      stage_dx = ifelse(ids == "NOT_METASTATIC", "Stage II", "Stage IV"),
      dx_to_dmets_days = ifelse(ids == "NOT_METASTATIC", 300, NA),
      dist_mets_liver = 0, dx_to_dist_mets_liver_days = NA
    ),
    regimen = rbind(extra, regimen),
    panel_test = data.frame(
      record_id = ids, ca_seq = 0, cpt_genie_sample_id = paste0(ids, "-T"),
      cpt_seq_assay_id = ifelse(ids == "SMALL_PANEL", "SMALL", "LARGE"), cpt_number = 1,
      dx_cpt_rep_days = report, dx_path_proc_cpt_days = specimen,
      cpt_report_post_death = ifelse(ids == "POST_DEATH", "Yes", "No"), sample_type = "Primary tumor"
    ),
    tumor_marker = data.frame(
      record_id = c("OK_EARLY", "OK_EARLY", "OK_EARLY", "OK_LATE"), tm_type = "PSA",
      tm_num_result = c(50, 20, 999, 7), tm_result_units = "ng/mL",
      dx_tm_days = c(40, 95, 101, 5) # 95 is closest; 101 is after start; 5 is out of the window.
    ),
    mutations = data.frame(
      Hugo_Symbol = c("TP53", "PTEN"), Tumor_Sample_Barcode = "OK_EARLY-T",
      Variant_Classification = c("Missense_Mutation", "Missense_Mutation")
    ),
    cna = data.frame(Hugo_Symbol = c("TP53", "PTEN", "RB1"), check.names = FALSE),
    panel_genes = data.frame(
      SEQ_ASSAY_ID = c(rep("LARGE", 3), "SMALL"),
      Hugo_Symbol = c("TP53", "PTEN", "RB1", "TP53"), Feature_Type = "exon"
    )
  )
  for (s in setdiff(paste0(ids, "-T"), "SMALL_PANEL-T")) src$cna[[s]] <- 0
  src$cna[["OK_LATE-T"]] <- c(-1, -2, -2)
  src
}
