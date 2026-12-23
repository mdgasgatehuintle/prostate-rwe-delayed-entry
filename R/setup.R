# Load the study functions. Scripts are run from the repository root.
if (!file.exists("R/config.R")) stop("Run scripts from the repository root.", call. = FALSE)
for (f in c("config", "io", "genomics", "cohort", "models", "feasibility", "simulate", "replication")) {
  source(file.path("R", paste0(f, ".R")))
}

#' Data directory: first command-line argument, then GENIE_DATA_DIR, then simulated data.
data_dir <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  dir <- if (length(args) > 0) args[1] else Sys.getenv("GENIE_DATA_DIR", "data/simulated")
  if (!dir.exists(dir)) {
    stop("Data directory not found: ", dir,
      "\nFor a trial run: Rscript scripts/00_simulate_data.R",
      call. = FALSE
    )
  }
  dir
}

#' Output directory, separate for simulated and real data so they are never confused.
output_dir <- function(synthetic, kind) {
  dir <- file.path("results", if (synthetic) "simulated" else "real", kind)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  dir
}

banner <- function(synthetic) {
  if (synthetic) cat("*** SIMULATED DATA: numbers are invented and must not be reported ***\n\n")
}

save_csv <- function(x, dir, name) {
  utils::write.csv(x, file.path(dir, name), row.names = FALSE, na = "")
}
