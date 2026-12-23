# Simulated data. Identifiers start with "SIM-" and sites are fictitious, so simulated records can
# never be mistaken for GENIE patients. All parameters are invented: they are not estimates.

#' Draw survival and entry times under left truncation.
#'
#' Patients are generated until `n` are observable, that is, alive at their entry time.
#' @param entry_effect log hazard ratio per year of delay (0 = independent entry).
#' @param entry_by_gene extra delay, in days, per altered gene.
#' @param altered_share proportion of patients with 0, 1 and 2 altered genes.
#' @param late_by_gene added probability of late sequencing per altered gene.
simulate_times <- function(n, log_hr = log(1.5), median_days = 900, p_late = 0.5,
                           mean_delay = 500, entry_effect = 0, entry_by_gene = 0,
                           late_by_gene = 0,
                           censor_mean = 1800, altered_share = c(0.50, 0.32, 0.18)) {
  kept <- NULL
  while (is.null(kept) || nrow(kept) < n) {
    m <- 2 * n
    x <- sample(0:2, m, replace = TRUE, prob = altered_share)
    late <- stats::rbinom(m, 1, pmin(1, p_late + late_by_gene * x))
    entry <- ifelse(late == 1, stats::rexp(m, 1 / (mean_delay + entry_by_gene * x)), 0)
    rate <- log(2) / median_days * exp(log_hr * x + entry_effect * entry / 365.25)
    death <- stats::rexp(m, rate)
    # Censoring runs from entry, because only observed patients can be lost to follow-up.
    censor <- entry + stats::rexp(m, 1 / censor_mean)
    batch <- data.frame(
      n_altered = x, entry = round(entry), time = ceiling(pmin(death, censor)),
      event = as.integer(death <= censor), observable = death > entry
    )
    batch <- batch[batch$observable & batch$time > batch$entry, ]
    kept <- rbind(kept, batch)
  }
  kept <- kept[seq_len(n), c("n_altered", "entry", "time", "event")]
  kept$site <- sample(c("SITE_A", "SITE_B", "SITE_C"), n, replace = TRUE)
  rownames(kept) <- NULL
  kept
}

#' Write a complete simulated release with the same files and columns as the real one.
simulate_release <- function(dir, n = 900, seed = STUDY$seed) {
  set.seed(seed)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  t <- simulate_times(n)
  id <- sprintf("SIM-%s-%05d", t$site, seq_len(n))
  sample <- paste0(id, "-T1")
  start <- round(stats::runif(n, 30, 2500))
  denovo <- stats::runif(n) < 0.45
  on_arpi <- stats::runif(n) < 0.80
  # A small panel without copy-number calls, to exercise the "not evaluable" rule.
  assay <- ifelse(stats::runif(n) < 0.12, "SIM-SMALL", "SIM-LARGE")

  put <- function(x, name) {
    sep <- if (grepl("csv$", name)) "," else "\t"
    utils::write.table(x, file.path(dir, name), sep = sep, row.names = FALSE, na = "", quote = FALSE)
  }
  put(data.frame(cohort = "Prostate", record_id = id, institution = t$site), SCHEMA$patient$file)

  mets_day <- ifelse(denovo, NA, pmax(0, start - round(stats::rexp(n, 1 / 200))))
  # Some patients start treatment before metastasis is documented and must be excluded.
  early <- !denovo & stats::runif(n) < 0.08
  mets_day[early] <- start[early] + 60
  liver <- stats::runif(n) < 0.12
  put(data.frame(
    cohort = "Prostate", record_id = id, ca_seq = 0, redcap_ca_index = "Yes",
    age_dx = round(stats::rnorm(n, 64, 8)), stage_dx = ifelse(denovo, "Stage IV", "Stage II"),
    dx_to_dmets_days = mets_day, dist_mets_liver = as.integer(liver),
    dx_to_dist_mets_liver_days = ifelse(liver, pmax(0, start - 20), NA)
  ), SCHEMA$cancer$file)

  regimen_row <- function(i, number, drug, day, with_outcome) {
    k <- length(i)
    out <- data.frame(
      cohort = rep("Prostate", k), record_id = id[i], ca_seq = rep(0, k),
      redcap_ca_index = rep("Yes", k), regimen_number = rep(number, k), drugs_drug_1 = drug,
      drugs_drug_2 = rep(NA, k), drugs_drug_3 = rep(NA, k), drugs_drug_4 = rep(NA, k),
      drugs_drug_5 = rep(NA, k), dx_reg_start_int = day
    )
    pfs <- pmax(1, round(t$time[i] * stats::runif(k, 0.2, 0.9)))
    out$os_g_status <- if (with_outcome) t$event[i] else NA
    out$tt_os_g_days <- if (with_outcome) t$time[i] else NA
    out$pfs_i_or_m_g_status <- if (with_outcome) stats::rbinom(k, 1, 0.8) else NA
    out$tt_pfs_i_or_m_g_days <- if (with_outcome) pfs else NA
    out$ttnt_ca_seq_status <- if (with_outcome) stats::rbinom(k, 1, 0.75) else NA
    out$ttnt_ca_seq_days <- if (with_outcome) pmin(pfs + 30, t$time[i]) else NA
    out
  }
  docetaxel <- which(stats::runif(n) < 0.25)
  masked <- which(stats::runif(n) < 0.05)
  drug <- sample(c("Abiraterone Acetate", "Enzalutamide", "Apalutamide"), n, TRUE, c(.5, .4, .1))
  drug[!on_arpi] <- "Bicalutamide"
  put(rbind(
    regimen_row(docetaxel, 1, rep("Docetaxel", length(docetaxel)), pmax(0, start[docetaxel] - 25), FALSE),
    regimen_row(masked, 2, rep("Investigational Drug", length(masked)), pmax(0, start[masked] - 10), FALSE),
    regimen_row(seq_len(n), 3, drug, start, TRUE)
  ), SCHEMA$regimen$file)

  # Reports before treatment for on-time patients; after it, by the simulated delay, otherwise.
  report <- ifelse(t$entry > 0, start + t$entry, start - round(stats::runif(n, 0, 25)))
  specimen <- pmin(report - 14, start - 1)
  late_specimen <- t$entry > 60 & stats::runif(n) < 0.35
  specimen[late_specimen] <- report[late_specimen] - 14
  put(data.frame(
    cohort = "Prostate", record_id = id, ca_seq = 0, cpt_genie_sample_id = sample,
    cpt_seq_assay_id = assay, cpt_number = 1, dx_cpt_rep_days = report,
    dx_path_proc_cpt_days = specimen, cpt_report_post_death = "No",
    sample_type = ifelse(late_specimen, "Distant organ metastasis", "Primary tumor")
  ), SCHEMA$panel_test$file)

  has_psa <- which(stats::runif(n) < 0.85)
  put(data.frame(
    cohort = "Prostate", record_id = id[has_psa], tm_type = "PSA",
    tm_num_result = round(stats::rlnorm(length(has_psa), 3, 1.2), 1), tm_result_units = "ng/mL",
    dx_tm_days = start[has_psa] - round(stats::runif(length(has_psa), 0, 60))
  ), SCHEMA$tumor_marker$file)

  # Assign which genes are altered: one gene, or two, by mutation or deep deletion.
  altered <- matrix(FALSE, n, 3, dimnames = list(NULL, STUDY$genes))
  for (i in which(t$n_altered > 0)) {
    altered[i, sample.int(3, t$n_altered[i], prob = c(0.5, 0.35, 0.15))] <- TRUE
  }
  by_deletion <- altered & cbind(FALSE, matrix(stats::runif(2 * n) < 0.6, n))
  by_mutation <- altered & !by_deletion
  hits <- which(by_mutation, arr.ind = TRUE)
  gene <- STUDY$genes[hits[, 2]]
  put(data.frame(
    Hugo_Symbol = c(gene, "PTEN"), Tumor_Sample_Barcode = c(sample[hits[, 1]], sample[1]),
    Variant_Classification = c(ifelse(gene == "TP53", "Missense_Mutation", "Nonsense_Mutation"), "Silent")
  ), SCHEMA$mutations$file)

  large <- assay == "SIM-LARGE"
  cna <- t(ifelse(by_deletion[large, ], -2, sample(c(-1, 0, 0, 1), 3 * sum(large), TRUE)))
  colnames(cna) <- sample[large]
  put(data.frame(Hugo_Symbol = STUDY$genes, cna, check.names = FALSE), SCHEMA$cna$file)

  put(data.frame(
    SEQ_ASSAY_ID = c(rep("SIM-LARGE", 3), "SIM-SMALL", "SIM-SMALL"),
    Hugo_Symbol = c(STUDY$genes, "TP53", "PTEN"), Feature_Type = "exon"
  ), SCHEMA$panel_genes$file)
  invisible(dir)
}

#' Compare the estimators when the truth is known.
simulation_study <- function(n_rep = 500, n = 400, seed = STUDY$seed) {
  true_log_hr <- log(1.5)
  scenarios <- list(
    "A. Independent entry" = list(),
    "B. Sequencing delayed mainly in altered tumors" =
      list(p_late = 0.2, late_by_gene = 0.35, entry_by_gene = 200),
    "C. Later entry, higher risk (dependent)" = list(entry_effect = log(1.35))
  )
  set.seed(seed)
  rows <- list()
  for (name in names(scenarios)) {
    results <- lapply(seq_len(n_rep), function(i) {
      d <- do.call(simulate_times, c(list(n = n, log_hr = true_log_hr), scenarios[[name]]))
      est <- do.call(rbind, lapply(c("naive", "adjusted", "prospective"), function(m) {
        cbind(method = m, summarise_cox(fit_cox(d, m)))
      }))
      # Marginal survival is judged in patients without alterations, whose true median is known.
      ref <- d[d$n_altered == 0, ]
      est$median <- c(
        median_survival(ref, FALSE)[1], median_survival(ref, TRUE)[1],
        median_survival(ref[ref$entry == 0, ], FALSE)[1]
      )
      est$flag <- c(NA, test_independent_entry(d)$p < 0.05, NA)
      est
    })
    results <- do.call(rbind, results)
    for (m in unique(results$method)) {
      r <- results[results$method == m, ]
      rows[[length(rows) + 1]] <- data.frame(
        scenario = name, method = m,
        mean_hr = exp(mean(r$log_hr)),
        coverage = mean(abs(r$log_hr - true_log_hr) <= stats::qnorm(0.975) * r$se),
        median_days = mean(r$median, na.rm = TRUE),
        dependence_flagged = mean(r$flag)
      )
    }
  }
  do.call(rbind, rows)
}
