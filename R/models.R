# Survival models with and without delayed-entry adjustment.

suppressPackageStartupMessages(library(survival))

#' Cox model for the number of altered genes (0, 1, 2 or more), stratified by institution.
#'
#' @param method "naive" ignores delayed entry; "adjusted" enters each patient into the risk set
#'   at the sequencing report; "prospective" keeps only patients sequenced before treatment, who
#'   are not subject to left truncation at all.
fit_cox <- function(d, method = c("adjusted", "naive", "prospective"), covariates = character(),
                    exposure = "n_altered") {
  method <- match.arg(method)
  if (method == "prospective") d <- d[d$entry == 0, ]
  if (method == "naive") d$entry <- 0
  terms <- c(exposure, covariates)
  if (length(unique(d$site)) > 1) terms <- c(terms, "strata(site)")
  form <- stats::as.formula(
    paste("survival::Surv(entry, time, event) ~", paste(terms, collapse = " + "))
  )
  survival::coxph(form, data = d, ties = "efron", x = TRUE)
}

#' Hazard ratio per additional altered gene with a 95% interval.
summarise_cox <- function(fit, term = "n_altered") {
  s <- summary(fit)
  data.frame(
    n = fit$n, events = fit$nevent,
    log_hr = unname(s$coefficients[term, "coef"]),
    se = unname(s$coefficients[term, "se(coef)"]),
    hr = unname(s$conf.int[term, "exp(coef)"]),
    lower = unname(s$conf.int[term, "lower .95"]),
    upper = unname(s$conf.int[term, "upper .95"]),
    p = unname(s$coefficients[term, "Pr(>|z|)"])
  )
}

#' Median survival in days. With delayed entry, early risk sets can be tiny, so the smallest risk
#' set before the median is returned as a warning sign.
median_survival <- function(d, adjusted = TRUE) {
  if (!adjusted) d$entry <- 0
  km <- survival::survfit(survival::Surv(entry, time, event) ~ 1, data = d)
  median <- unname(summary(km)$table["median"])
  before <- km$n.event > 0 & (is.na(median) | km$time <= median)
  c(median = median, min_risk_set = if (any(before)) min(km$n.risk[before]) else NA)
}

#' Is entry time associated with survival after entry, given gene status and covariates?
#'
#' The adjusted Cox model assumes that it is not. Conditioning on gene status matters: if altered
#' tumors are simply sequenced later, entry and survival are associated overall although the model
#' is valid. A non-significant result is weak reassurance, because power is limited
#' (docs/SIMULATION_STUDY.md, scenario C).
#'
#' @param marginal TRUE tests entry time alone. That is what an adjusted Kaplan-Meier curve assumes, so
#'   it is the right check for the primary objective, and it needs no gene status.
test_independent_entry <- function(d, covariates = character(), marginal = FALSE) {
  d$entry_years <- d$entry / 365.25
  if (stats::sd(d$entry_years) == 0) {
    return(data.frame(hr_per_year = NA, lower = NA, upper = NA, p = NA))
  }
  if (marginal) d$site <- "all"
  given <- if (marginal) character() else c("n_altered", covariates)
  fit <- fit_cox(d, "adjusted", given, exposure = "entry_years")
  s <- summarise_cox(fit, "entry_years")
  data.frame(hr_per_year = s$hr, lower = s$lower, upper = s$upper, p = s$p)
}

#' Medians with and without the adjustment, one pair of rows per group.
median_table <- function(groups) {
  do.call(rbind, lapply(names(groups), function(g) {
    rbind(
      data.frame(group = g, method = "naive", t(median_survival(groups[[g]], FALSE))),
      data.frame(group = g, method = "adjusted", t(median_survival(groups[[g]], TRUE)))
    )
  }))
}

#' Primary cohort, and the part of it sequenced before treatment, which has no delayed entry.
primary_groups <- function(p) {
  list("Primary cohort" = p, "Primary, sequenced before ARPI" = p[p$entry == 0, ])
}

#' Patient-level bootstrap of what changes when delayed entry is taken into account.
#'
#' @param d Genomic subcohort for the hazard-ratio comparison (`hr_ratio`).
#' @param primary_d Primary survival cohort for absolute median OS shift (`median_diff_days`).
bootstrap_bias <- function(d, covariates = character(), n_boot = 1000, seed = STUDY$seed,
                           primary_d = d) {
  hr_stat <- function(x) {
    logs <- tryCatch(
      c(
        stats::coef(fit_cox(x, "naive", covariates))["n_altered"],
        stats::coef(fit_cox(x, "adjusted", covariates))["n_altered"]
      ),
      error = function(e) c(NA, NA)
    )
    unname(exp(logs[1] - logs[2]))
  }
  med_stat <- function(x) {
    medians <- c(median_survival(x, FALSE)["median"], median_survival(x, TRUE)["median"])
    unname(medians[1] - medians[2])
  }
  set.seed(seed)
  draws <- replicate(n_boot, c(
    hr_ratio = hr_stat(d[sample.int(nrow(d), replace = TRUE), ]),
    median_diff_days = med_stat(primary_d[sample.int(nrow(primary_d), replace = TRUE), ])
  ))
  estimate <- c(hr_ratio = hr_stat(d), median_diff_days = med_stat(primary_d))
  limits <- apply(draws, 1, stats::quantile, probs = c(0.025, 0.975), na.rm = TRUE)
  data.frame(
    quantity = names(estimate), estimate = unname(estimate),
    lower = limits[1, ], upper = limits[2, ],
    failed_draws = rowSums(is.na(draws)), row.names = NULL
  )
}

#' Events needed to detect a hazard ratio per unit of the exposure (Hsieh and Lavori formula).
required_events <- function(exposure_variance, hr = STUDY$target_hr, alpha = STUDY$alpha,
                            power = STUDY$power, r2 = STUDY$confounder_r2) {
  z <- stats::qnorm(1 - alpha / 2) + stats::qnorm(power)
  ceiling(z^2 / (exposure_variance * log(hr)^2 * (1 - r2)))
}

#' Smallest hazard ratio detectable with a given number of events.
detectable_hr <- function(events, exposure_variance, alpha = STUDY$alpha, power = STUDY$power,
                          r2 = STUDY$confounder_r2) {
  z <- stats::qnorm(1 - alpha / 2) + stats::qnorm(power)
  exp(z / sqrt(events * exposure_variance * (1 - r2)))
}
