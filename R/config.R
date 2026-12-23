# Study constants. Every analytic choice that could be tuned after seeing results lives here,
# so that the registered protocol and the code can be compared line by line.

STUDY <- list(
  # Drug names exactly as listed in Appendix 2 of the GENIE BPC Prostate v1.0 data guide.
  arpi = c("Abiraterone Acetate", "Enzalutamide", "Apalutamide", "Darolutamide"),
  docetaxel = "Docetaxel",
  masked_drug = "Investigational Drug",
  genes = c("TP53", "PTEN", "RB1"),
  # Without copy-number data a deleted PTEN or RB1 looks normal, so "not altered" needs CNA there.
  genes_needing_cna = c("PTEN", "RB1"),
  truncating = c(
    "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site",
    "Translation_Start_Site", "Nonstop_Mutation"
  ),
  # Missense variants count only in TP53, where most are deleterious. PTEN and RB1 missense
  # variants are treated as of uncertain significance and reported separately.
  missense_genes = "TP53",
  deep_deletion = -2,
  psa_window_days = 90,
  psa_units = c("ng/mL", "ug/L"), # Numerically equivalent.
  # Design values used by the go/no-go rule.
  target_hr = 1.5,
  alpha = 0.05,
  power = 0.80,
  confounder_r2 = 0.10,
  events_per_parameter = 10,
  model_parameters = 5,
  # Shareable tables hide counts below this value and round the rest.
  min_cell = 11,
  round_to = 5,
  seed = 20261222
)

# PSA is not in the primary model: it is often missing, and because these alterations may raise PSA
# it could lie on the causal path. It enters a sensitivity analysis instead.
COVARIATES <- c("age_start", "denovo_stage_iv", "prior_docetaxel", "liver_mets")

# Files and columns the study needs, transcribed from the GENIE BPC Prostate v1.0-public analytic
# data guide and the GENIE 19.0-public data guide. `check_schema()` compares them with the files.
SCHEMA <- list(
  patient = list(
    file = "patient_level_dataset.csv",
    columns = c("record_id", "institution")
  ),
  cancer = list(
    file = "cancer_level_dataset_index.csv",
    columns = c(
      "record_id", "ca_seq", "redcap_ca_index", "age_dx", "stage_dx",
      "dx_to_dmets_days", "dist_mets_liver", "dx_to_dist_mets_liver_days"
    )
  ),
  regimen = list(
    file = "regimen_cancer_level_dataset.csv",
    columns = c(
      "record_id", "ca_seq", "redcap_ca_index", "regimen_number",
      paste0("drugs_drug_", 1:5), "dx_reg_start_int",
      "os_g_status", "tt_os_g_days", "pfs_i_or_m_g_status", "tt_pfs_i_or_m_g_days",
      "ttnt_ca_seq_status", "ttnt_ca_seq_days"
    )
  ),
  panel_test = list(
    file = "cancer_panel_test_level_dataset.csv",
    columns = c(
      "record_id", "ca_seq", "cpt_genie_sample_id", "cpt_seq_assay_id", "cpt_number",
      "dx_cpt_rep_days", "dx_path_proc_cpt_days", "cpt_report_post_death", "sample_type"
    )
  ),
  tumor_marker = list(
    file = "tm_level_dataset.csv",
    columns = c("record_id", "tm_type", "tm_num_result", "tm_result_units", "dx_tm_days")
  ),
  mutations = list(
    file = "data_mutations_extended.txt",
    columns = c("Hugo_Symbol", "Tumor_Sample_Barcode", "Variant_Classification")
  ),
  cna = list(
    file = "data_CNA.txt",
    columns = "Hugo_Symbol"
  ),
  panel_genes = list(
    file = "genomic_information.txt",
    columns = c("SEQ_ASSAY_ID", "Hugo_Symbol", "Feature_Type")
  )
)
