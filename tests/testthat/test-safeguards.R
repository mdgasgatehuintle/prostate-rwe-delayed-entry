release <- function() {
  dir <- tempfile("release")
  simulate_release(dir, n = 300, seed = 7)
}

test_that("feasibility output does not depend on how outcomes relate to gene status", {
  cohort <- build_cohort(load_sources(release()))
  shuffled <- cohort
  set.seed(3)
  # Shuffle gene status within "sequenced late" and "sequenced on time": the report may show that
  # split, but nothing that links gene status to survival.
  order <- stats::ave(seq_len(nrow(cohort$data)), cohort$data$entry > 0, FUN = sample)
  gene_columns <- c(STUDY$genes, "n_altered")
  shuffled$data[gene_columns] <- cohort$data[order, gene_columns]
  expect_equal(feasibility_table(shuffled), feasibility_table(cohort))
  expect_equal(feasibility_decision(shuffled), feasibility_decision(cohort))
})

test_that("small counts are hidden and the rest are rounded", {
  expect_equal(shareable_count(c(0, 3, 10, 11, 123)), c("0", "<11", "<11", "10", "125"))
})

test_that("a renamed column is reported with its closest match", {
  dir <- release()
  path <- file.path(dir, SCHEMA$regimen$file)
  text <- readLines(path)
  text[1] <- sub("tt_os_g_days", "tt_os_g_day", text[1])
  writeLines(text, path)
  problems <- check_schema(dir)
  expect_equal(problems$column, "tt_os_g_days")
  expect_equal(problems$closest, "tt_os_g_day")
  expect_error(load_sources(dir), "Schema check failed")
})

test_that("two releases in one directory are refused", {
  dir <- release()
  dir.create(file.path(dir, "old"))
  file.copy(file.path(dir, SCHEMA$cna$file), file.path(dir, "old"))
  expect_error(find_file(dir, SCHEMA$cna$file), "Several copies")
})

test_that("real data cannot be analysed without a feasibility decision and a registration", {
  dir <- release()
  for (f in list.files(dir, full.names = TRUE)) {
    writeLines(gsub("SIM-SITE", "FAKE-SITE", readLines(f)), f)
  }
  expect_false(attr(load_sources(dir), "synthetic"))
  # Work in a copy so that the repository's results are never touched.
  root <- tempfile("repo")
  dir.create(root)
  file.copy(file.path(Sys.getenv("STUDY_ROOT"), c("R", "scripts")), root, recursive = TRUE)
  run <- function(script) {
    old <- setwd(root)
    on.exit(setwd(old))
    suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c(script, dir), stdout = TRUE, stderr = TRUE))
  }
  expect_match(paste(run("scripts/03_analysis.R"), collapse = " "), "needs its decision")
  private <- file.path(root, "results", "real", "private")
  writeLines("decision: GO", file.path(private, "decision.txt"))
  expect_match(paste(run("scripts/03_analysis.R"), collapse = " "), "REGISTRATION.txt")
  expect_false(file.exists(file.path(private, "primary.csv")))

  # Registered but NO-GO: the primary objective runs, and nothing by gene status is written.
  writeLines("https://example.org/registration", file.path(root, "REGISTRATION.txt"))
  writeLines("decision: NO-GO", file.path(private, "decision.txt"))
  old_boot <- Sys.getenv("N_BOOT", NA)
  Sys.setenv(N_BOOT = "20")
  expect_match(paste(run("scripts/03_analysis.R"), collapse = " "), "only the primary objective")
  if (is.na(old_boot)) Sys.unsetenv("N_BOOT") else Sys.setenv(N_BOOT = old_boot)
  expect_setequal(list.files(private), c(
    "decision.txt", "primary_objective_only.csv", "primary_independence.csv", "primary_medians.csv"
  ))
})

test_that("simulated and real records cannot be mixed", {
  dir <- release()
  path <- file.path(dir, SCHEMA$patient$file)
  cat("Prostate,FAKE-1,SITE_A\n", file = path, append = TRUE)
  expect_error(load_sources(dir), "mixed")
})
