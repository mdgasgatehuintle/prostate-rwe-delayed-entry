# Positive control on real data. Run this BEFORE the prostate analysis.
#
# With GENIE BPC releases (one folder each):
#   Rscript scripts/05_replicate_published.R CRC /path/to/CRC_v2.0
#   Rscript scripts/05_replicate_published.R NSCLC /path/to/NSCLC_v2.0
# Without a path it runs on simulated data, to try the code:
#   Rscript scripts/05_replicate_published.R CRC
# With a one-row-per-patient table, naming its entry, time and event columns and the time unit:
#   Rscript scripts/05_replicate_published.R CRC table.csv ENTRY TIME EVENT months
source("R/setup.R")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1 || !args[1] %in% PUBLISHED$target) {
  stop("Usage: Rscript scripts/05_replicate_published.R CRC|NSCLC [PATH [ENTRY TIME EVENT UNIT]]",
    call. = FALSE
  )
}
target <- args[1]
path <- if (length(args) > 1) args[2] else file.path(tempdir(), "simulated")
if (length(args) == 1) simulate_stage_iv_release(path)
if (dir.exists(path)) {
  d <- stage_iv_from_release(path)
} else if (!file.exists(path)) {
  stop("Not found: ", path, call. = FALSE)
} else if (length(args) == 6) {
  d <- stage_iv_from_table(path, args[3], args[4], args[5], args[6])
} else {
  cat("Name the entry, time and event columns, and the unit. Columns in this file:\n")
  cat(" ", paste(names(read_table_header(path)), collapse = "\n  "), "\n")
  quit(status = 1)
}
result <- judge_replication(
  median_shift(d, n_boot = as.integer(Sys.getenv("N_BOOT", "1000"))), target
)
excluded <- attr(d, "excluded")
synthetic <- isTRUE(attr(d, "synthetic"))
if (synthetic) result$verdict <- "none, the data are simulated"
banner(synthetic)
cat(sprintf(
  paste0(
    "%s\n  Patients: %d (published %d). Deaths: %d.\n",
    "  Excluded: %d incomplete, %d without follow-up after entry.\n",
    "  Median survival, months: %.1f ignoring delayed entry, %.1f adjusted.\n",
    "  Overestimation, months : %.1f (95%% CI %.1f to %.1f). Published: %.1f.\n",
    "  Smallest risk set before the median: %d\n  Verdict: %s\n"
  ),
  PUBLISHED$cancer[PUBLISHED$target == target], result$n, result$published_n, result$deaths,
  excluded[["incomplete"]], excluded[["not_after_entry"]], result$naive, result$adjusted,
  result$difference, result$lower, result$upper, result$published_difference,
  as.integer(result$min_risk_set), result$verdict
))
save_csv(result, output_dir(synthetic, "replication"), paste0(tolower(target), ".csv"))
