test_that("delayed entry changes the risk set as computed by hand", {
  # Deaths at 5 and 10. Patient 3 enters at day 7, so only 2 patients are at risk on day 5.
  d <- data.frame(entry = c(0, 0, 7), time = c(5, 10, 12), event = c(1, 1, 0))
  adjusted <- summary(survival::survfit(survival::Surv(entry, time, event) ~ 1, d))
  expect_equal(adjusted$n.risk, c(2, 2))
  expect_equal(adjusted$surv, c(1 / 2, 1 / 4))
  expect_equal(unname(median_survival(d, adjusted = FALSE)["median"]), 10)
})

test_that("adjustment removes the bias in median survival when entry is independent", {
  set.seed(1)
  d <- simulate_times(20000, log_hr = 0)
  expect_equal(unname(median_survival(d, TRUE)["median"]), 900, tolerance = 0.04)
  expect_gt(median_survival(d, FALSE)["median"], 1050)
})

test_that("the entry test detects dependence and tolerates independence", {
  set.seed(2)
  expect_lt(test_independent_entry(simulate_times(5000, entry_effect = log(1.5)))$p, 0.001)
  p <- replicate(100, test_independent_entry(simulate_times(300))$p)
  expect_lt(mean(p < 0.05), 0.13)
})

test_that("the marginal entry test needs no gene status and behaves like the adjusted one", {
  set.seed(3)
  no_genes <- function(...) {
    d <- simulate_times(...)
    d$n_altered <- NULL
    d
  }
  expect_lt(test_independent_entry(no_genes(5000, entry_effect = log(1.5)), marginal = TRUE)$p, 0.001)
  p <- replicate(100, test_independent_entry(no_genes(300), marginal = TRUE)$p)
  expect_lt(mean(p < 0.05), 0.13)
})

test_that("required events and detectable hazard ratio are inverse of each other", {
  events <- required_events(0.5, hr = 1.5)
  expect_equal(events, ceiling((qnorm(.975) + qnorm(.8))^2 / (0.5 * log(1.5)^2 * 0.9)))
  expect_equal(detectable_hr(events, 0.5), 1.5, tolerance = 0.01)
})
