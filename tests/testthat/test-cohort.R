test_that("each exclusion rule removes exactly the intended patient", {
  cohort <- build_cohort(tiny_release())
  expect_setequal(cohort$data$id, c("OK_EARLY", "OK_LATE"))
  expect_equal(cohort$attrition$n, c(8, 8, 7, 7, 6, 5, 4, 3, 2, 2))
  expect_equal(cohort$notes[["reports_after_death"]], 1)
  expect_equal(cohort$notes[["no_evaluable_sample"]], 1)
  expect_equal(cohort$notes[["never_at_risk_after_entry"]], 1)
})

test_that("time zero is the first ARPI and entry is the later of start and report", {
  d <- build_cohort(tiny_release())$data
  early <- d[d$id == "OK_EARLY", ]
  late <- d[d$id == "OK_LATE", ]
  expect_equal(early$time, 500) # Not the 200 days counted from the second ARPI.
  expect_equal(early$prior_docetaxel, 1)
  expect_equal(late$prior_docetaxel, 0)
  expect_equal(early$entry, 0)
  expect_equal(late$entry, 60)
})

test_that("baseline PSA is the closest value before treatment, inside the window", {
  d <- build_cohort(tiny_release())$data
  expect_equal(d$log_psa[d$id == "OK_EARLY"], log1p(20))
  expect_true(is.na(d$log_psa[d$id == "OK_LATE"]))
})

test_that("late specimens enter only the sensitivity genomic subcohort, but always stay in primary", {
  base_cohort <- build_cohort(tiny_release())
  expect_setequal(base_cohort$primary$id, c("OK_EARLY", "OK_LATE", "LATE_SPECIMEN", "SMALL_PANEL"))
  expect_false("LATE_SPECIMEN" %in% base_cohort$data$id)

  sens_cohort <- build_cohort(tiny_release(), allow_late_specimen = TRUE)
  expect_true("LATE_SPECIMEN" %in% sens_cohort$data$id)
})

test_that("each cohort starts at the report that made the patient eligible for it", {
  src <- tiny_release()
  # Give OK_LATE an earlier SMALL panel report at day 120 (20 days after ARPI start at day 100),
  # before its evaluable LARGE panel report at day 160 (specimen taken at day 60 <= 100).
  early_small <- src$panel_test[src$panel_test$record_id == "OK_LATE", ]
  early_small$cpt_genie_sample_id <- "OK_LATE-T0"
  early_small$cpt_seq_assay_id <- "SMALL"
  early_small$cpt_number <- 1
  early_small$dx_cpt_rep_days <- 120
  src$panel_test$cpt_number[src$panel_test$record_id == "OK_LATE"] <- 2
  src$panel_test <- rbind(src$panel_test, early_small)

  cohort <- build_cohort(src)
  expect_equal(cohort$primary$entry[cohort$primary$id == "OK_LATE"], 20)
  # The subcohort needs the evaluable report on day 160. Starting at day 120 would credit 40 days in
  # which the patient could not have died, because dying then means never being in the subcohort.
  expect_equal(cohort$data$entry[cohort$data$id == "OK_LATE"], 60)
  expect_equal(cohort$notes[["earlier_report_before_evaluable_panel"]], 1)
})

test_that("follow-up that ends before the evaluable report excludes the patient from the subcohort only", {
  src <- tiny_release()
  early_small <- src$panel_test[src$panel_test$record_id == "OK_LATE", ]
  early_small$cpt_genie_sample_id <- "OK_LATE-T0"
  early_small$cpt_seq_assay_id <- "SMALL"
  early_small$dx_cpt_rep_days <- 120
  src$panel_test <- rbind(early_small, src$panel_test)
  last <- src$regimen$record_id == "OK_LATE"
  src$regimen$tt_os_g_days[last] <- 40 # Day 140: after the first report, before the evaluable one.
  src$regimen$os_g_status[last] <- 0

  cohort <- build_cohort(src)
  expect_true("OK_LATE" %in% cohort$primary$id)
  expect_false("OK_LATE" %in% cohort$data$id)
  expect_equal(cohort$notes[["never_at_risk_after_evaluable_report"]], 1)
})

test_that("is_stage_iv recognizes AJCC Stage IV substages and rejects Stages I to III", {
  stages <- c("Stage IV", "Stage IVA", "Stage IVB", "Stage IVC", "Stage IV NOS", "IV",
              "Stage I", "Stage II", "Stage IIA", "Stage III", "Stage IIIC", NA, "")
  expect_equal(is_stage_iv(stages), c(rep(TRUE, 6), rep(FALSE, 7)))
})
