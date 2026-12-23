# Run from the repository root: Rscript tests/run.R
library(testthat)
source("R/setup.R")
Sys.setenv(STUDY_ROOT = getwd())
results <- as.data.frame(test_dir("tests/testthat", env = globalenv(), stop_on_failure = FALSE))
if (any(results$failed > 0 | results$error)) quit(status = 1)
