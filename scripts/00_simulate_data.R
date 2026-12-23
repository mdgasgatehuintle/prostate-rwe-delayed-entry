# Write a simulated release with the same file and column names as GENIE BPC Prostate.
source("R/setup.R")
dir <- "data/simulated"
simulate_release(dir)
cat("Simulated release written to", dir, "\n")
