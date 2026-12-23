test_that("the release reader uses the first report, stage IV and the index cancer", {
  dir <- tempfile("crc")
  truth <- simulate_stage_iv_release(dir, n = 300, seed = 11)
  d <- stage_iv_from_release(dir)
  expect_equal(nrow(d), 300)
  expect_equal(d$entry, truth$entry)
  expect_equal(d$time, truth$time)
})

test_that("a table in months gives the same answer as the release in days", {
  dir <- tempfile("crc")
  truth <- simulate_stage_iv_release(dir, n = 300, seed = 11)
  path <- tempfile(fileext = ".csv")
  m <- REPLICATION$days_per_month
  write.csv(data.frame(a = truth$entry / m, b = truth$time / m, c = truth$event), path, row.names = FALSE)
  from_table <- median_shift(stage_iv_from_table(path, "a", "b", "c", "months"), n_boot = 20)
  from_release <- median_shift(stage_iv_from_release(dir), n_boot = 20)
  expect_equal(from_table[c("naive", "adjusted")], from_release[c("naive", "adjusted")])
  expect_error(stage_iv_from_table(path, "x", "b", "c", "months"), "Columns in the file: a, b, c")
})

test_that("patients without follow-up after entry are counted, not hidden", {
  d <- delayed_entry_data(entry = c(5, 10, NA), time = c(9, 10, 4), event = c(1, 1, 0))
  expect_equal(nrow(d), 1)
  expect_equal(attr(d, "excluded"), c(incomplete = 1, not_after_entry = 1))
  expect_error(delayed_entry_data(1, 2, 2), "coded 0 or 1")
})

test_that("verdicts follow the rule fixed in advance", {
  result <- function(n, difference, lower = 1) data.frame(n = n, difference = difference, lower = lower)
  verdict <- function(...) judge_replication(result(...), "CRC")$verdict
  expect_equal(verdict(650, 12.1), "REPRODUCED")
  expect_match(verdict(400, 12.1), "DIFFERENT COHORT SIZE")
  expect_match(verdict(650, 6), "SAME DIRECTION ONLY")
  expect_match(verdict(650, 0.5, lower = -2), "NOT REPRODUCED")
})
