# Positive control: can this code recover a published result from the same consortium?
#
# Brown et al., JAMA Oncol 2022;8(2):287-291, PMC9190030, reported how much median overall survival
# from diagnosis falls in stage IV disease once delayed entry is taken into account.

PUBLISHED <- data.frame(
  target = c("CRC", "NSCLC"),
  cancer = c("Stage IV colorectal", "Stage IV non-small cell lung"),
  n = c(659, 727),
  difference_months = c(13.0, 12.0)
)

# Agreement rule, fixed before running it on real data. Three months is a judgement: about a quarter
# of the published difference. Cohort sizes may differ because releases have changed since the article.
REPLICATION <- list(max_n_gap = 0.10, max_difference_gap = 3, days_per_month = 365.25 / 12)

REPLICATION_SCHEMA <- list(
  cancer = list(
    file = "cancer_level_dataset_index.csv",
    columns = c("record_id", "ca_seq", "redcap_ca_index", "stage_dx", "os_dx_status", "tt_os_dx_days")
  ),
  panel_test = list(
    file = "cancer_panel_test_level_dataset.csv",
    columns = c("record_id", "ca_seq", "cpt_number", "dx_cpt_rep_days")
  )
)

#' Stage IV cohort from a GENIE BPC release: time from diagnosis, entry at first sequencing report.
stage_iv_from_release <- function(dir) {
  problems <- check_schema(dir, REPLICATION_SCHEMA)
  if (nrow(problems) > 0) {
    stop("Schema check failed:\n",
      paste(utils::capture.output(print(problems, row.names = FALSE)), collapse = "\n"),
      call. = FALSE
    )
  }
  tables <- lapply(REPLICATION_SCHEMA, function(s) {
    read_table(find_file(dir, s$file))[, s$columns]
  })
  cancer <- tables$cancer
  cancer <- cancer[is_yes(cancer$redcap_ca_index) & is_stage_iv(cancer$stage_dx), ]
  cancer <- cancer[order(cancer$record_id, cancer$ca_seq), ]
  cancer <- cancer[!duplicated(cancer$record_id), ]

  tests <- tables$panel_test
  tests <- tests[!is.na(tests$dx_cpt_rep_days), ]
  tests <- tests[order(tests$record_id, tests$dx_cpt_rep_days), ]
  key <- function(x) paste(x$record_id, x$ca_seq)
  tests <- tests[!duplicated(key(tests)), ]
  entry <- tests$dx_cpt_rep_days[match(key(cancer), key(tests))]
  out <- delayed_entry_data(entry, cancer$tt_os_dx_days, cancer$os_dx_status)
  attr(out, "synthetic") <- any(grepl("^SIM-", cancer$record_id))
  out
}

#' Stage IV cohort from any table with one row per patient, naming its columns explicitly.
#' Intended for the de-identified data that the authors posted with their article.
stage_iv_from_table <- function(path, entry, time, event, unit = c("months", "days")) {
  unit <- match.arg(unit)
  table <- read_table(path)
  absent <- setdiff(c(entry, time, event), names(table))
  if (length(absent) > 0) {
    stop("Columns not found: ", paste(absent, collapse = ", "),
      "\nColumns in the file: ", paste(names(table), collapse = ", "),
      call. = FALSE
    )
  }
  scale <- if (unit == "months") REPLICATION$days_per_month else 1
  delayed_entry_data(table[[entry]] * scale, table[[time]] * scale, table[[event]])
}

#' Keep patients who were observable, and count those who were not.
delayed_entry_data <- function(entry, time, event) {
  if (!all(event[!is.na(event)] %in% 0:1)) stop("Event must be coded 0 or 1.", call. = FALSE)
  complete <- !is.na(entry) & !is.na(time) & !is.na(event)
  d <- data.frame(entry = pmax(0, entry), time = time, event = event)[complete, ]
  usable <- d$time > d$entry
  structure(d[usable, ],
    excluded = c(incomplete = sum(!complete), not_after_entry = sum(!usable))
  )
}

#' Naive and adjusted medians, their difference in months, and a bootstrap interval.
median_shift <- function(d, n_boot = 1000, seed = STUDY$seed) {
  shift <- function(x) {
    months <- c(median_survival(x, FALSE)["median"], median_survival(x, TRUE)["median"]) /
      REPLICATION$days_per_month
    c(naive = unname(months[1]), adjusted = unname(months[2]), difference = unname(months[1] - months[2]))
  }
  estimate <- shift(d)
  set.seed(seed)
  draws <- replicate(n_boot, shift(d[sample.int(nrow(d), replace = TRUE), ])["difference"])
  data.frame(
    n = nrow(d), deaths = sum(d$event), naive = estimate[["naive"]],
    adjusted = estimate[["adjusted"]], difference = estimate[["difference"]],
    lower = unname(stats::quantile(draws, 0.025, na.rm = TRUE)),
    upper = unname(stats::quantile(draws, 0.975, na.rm = TRUE)),
    min_risk_set = unname(median_survival(d, TRUE)["min_risk_set"])
  )
}

#' Compare with the published value and state the outcome in words.
judge_replication <- function(result, target) {
  published <- PUBLISHED[PUBLISHED$target == target, ]
  n_ok <- abs(result$n - published$n) / published$n <= REPLICATION$max_n_gap
  size_ok <- !is.na(result$difference) &&
    abs(result$difference - published$difference_months) <= REPLICATION$max_difference_gap
  verdict <- if (n_ok && size_ok) {
    "REPRODUCED"
  } else if (size_ok) {
    "SAME SIZE OF BIAS IN A DIFFERENT COHORT SIZE: explain the difference in patients"
  } else if (!is.na(result$difference) && result$difference > 0 && result$lower > 0) {
    "SAME DIRECTION ONLY: review cohort definition before trusting the pipeline"
  } else {
    "NOT REPRODUCED: do not proceed to the prostate analysis"
  }
  cbind(
    target = target, result,
    published_n = published$n, published_difference = published$difference_months, verdict = verdict
  )
}

#' Simulated stage IV release, used only to test the module.
simulate_stage_iv_release <- function(dir, n = 700, seed = STUDY$seed) {
  set.seed(seed)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  t <- simulate_times(n, log_hr = 0, p_late = 1, mean_delay = 450)
  id <- sprintf("SIM-%05d", seq_len(n + 1))
  utils::write.csv(data.frame(
    record_id = id, ca_seq = 0, redcap_ca_index = "Yes",
    stage_dx = c(rep("Stage IV", n), "Stage II"), # The last patient must be left out.
    os_dx_status = c(t$event, 1), tt_os_dx_days = c(t$time, 100)
  ), file.path(dir, REPLICATION_SCHEMA$cancer$file), row.names = FALSE)
  # A second, later report per patient must not move the entry date.
  utils::write.csv(data.frame(
    record_id = rep(id, 2), ca_seq = 0, cpt_number = rep(1:2, each = n + 1),
    dx_cpt_rep_days = c(t$entry, 10, t$entry + 30, 40)
  ), file.path(dir, REPLICATION_SCHEMA$panel_test$file), row.names = FALSE)
  invisible(t)
}
