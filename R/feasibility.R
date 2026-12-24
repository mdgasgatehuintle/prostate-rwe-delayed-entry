# Feasibility without looking at the answer.
#
# Nothing here relates outcomes to tumor-suppressor status. Events are reported only as totals, so
# the go/no-go decision and the registration cannot be influenced by the study result.

#' Hide small counts and round the rest. Rounding also protects against recovering a hidden count
#' by subtracting neighbouring rows of the attrition table.
shareable_count <- function(n) {
  ifelse(is.na(n), NA_character_,
    ifelse(n == 0, "0",
      ifelse(n < STUDY$min_cell, paste0("<", STUDY$min_cell),
        as.character(STUDY$round_to * round(n / STUDY$round_to))
      )
    )
  )
}

#' All feasibility quantities, in long format: section, item, value, type.
feasibility_table <- function(cohort) {
  p <- cohort$primary
  d <- cohort$data
  rows <- list()
  add <- function(section, item, value, type = "count") {
    rows[[length(rows) + 1]] <<- data.frame(section, item, value = as.numeric(value), type)
  }
  for (i in seq_len(nrow(cohort$attrition))) {
    add("Attrition", cohort$attrition$step[i], cohort$attrition$n[i])
  }
  for (name in names(cohort$notes)) add("Disclosures", gsub("_", " ", name), cohort$notes[[name]])

  add("Primary cohort", "eligible patients", nrow(p))
  add("Primary cohort", "deaths after entry", sum(p$event))
  add("Primary cohort", "sequenced after ARPI start", sum(p$entry > 0))
  p_late <- p$entry[p$entry > 0]
  add("Primary cohort", "median delay if late (days)", if (length(p_late)) stats::median(p_late) else NA, "value")

  q <- stats::quantile(p$age_sequencing, c(0.05, 0.5, 0.95), na.rm = TRUE)
  add("Age at sequencing", "5th percentile", q[1], "value")
  add("Age at sequencing", "median", q[2], "value")
  add("Age at sequencing", "95th percentile", q[3], "value")

  for (s in sort(unique(d$site))) add("Patients by site", s, sum(d$site == s))
  for (k in 0:2) add("Altered genes", c("none", "one", "two or more")[k + 1], sum(d$n_altered == k))
  for (g in STUDY$genes) add("Altered genes", g, sum(d[[g]]))

  # Outcome totals only, never by gene status.
  add("Events after entry", "deaths", sum(d$event))
  add("Events after entry", "progression or death", at_risk_events(d, "pfs"))
  add("Events after entry", "next treatment or death", at_risk_events(d, "ttnt"))

  add("Delayed entry", "sequenced after ARPI start", sum(d$entry > 0))
  late <- d$entry[d$entry > 0]
  add("Delayed entry", "median delay if late (days)", if (length(late)) stats::median(late) else NA, "value")

  # Imbalance here is what can distort the hazard ratio. It involves no outcome.
  for (k in 0:2) {
    label <- paste("sequenced late, altered genes:", c("none", "one", "two or more")[k + 1])
    add("Delayed entry", label, sum(d$entry > 0 & d$n_altered == k))
  }

  q <- stats::quantile(d$age_start, c(0.05, 0.5, 0.95), na.rm = TRUE)
  add("Age at ARPI start", "5th percentile", q[1], "value")
  add("Age at ARPI start", "median", q[2], "value")
  add("Age at ARPI start", "95th percentile", q[3], "value")
  for (v in c(COVARIATES, "log_psa")) add("Missing values", v, sum(is.na(d[[v]])))
  do.call(rbind, rows)
}

#' Events that contribute to an endpoint once delayed entry is respected.
at_risk_events <- function(d, prefix) {
  time <- d[[paste0(prefix, "_time")]]
  event <- d[[paste0(prefix, "_event")]]
  sum(!is.na(time) & time > d$entry & event == 1, na.rm = TRUE)
}

#' Apply the pre-specified rule. Every condition must hold.
feasibility_decision <- function(cohort) {
  d <- cohort$data
  events <- sum(d$event)
  variance <- stats::var(d$n_altered)
  needed <- required_events(variance)
  rules <- data.frame(
    rule = c(
      sprintf("Deaths needed to detect HR %.2f per altered gene", STUDY$target_hr),
      sprintf("Deaths needed for %d model parameters", STUDY$model_parameters),
      "Patients with no altered gene",
      "Patients with two or more altered genes"
    ),
    observed = c(events, events, sum(d$n_altered == 0), sum(d$n_altered == 2)),
    minimum = c(needed, STUDY$events_per_parameter * STUDY$model_parameters, 30, 30)
  )
  rules$met <- rules$observed >= rules$minimum
  list(
    go = all(rules$met), rules = rules,
    detectable_hr = detectable_hr(events, variance)
  )
}

#' Convert the full table to one that can leave the secure machine.
make_shareable <- function(table) {
  counts <- table$type == "count"
  data.frame(
    section = table$section, item = table$item,
    value = ifelse(counts, shareable_count(table$value), as.character(round(table$value)))
  )
}
