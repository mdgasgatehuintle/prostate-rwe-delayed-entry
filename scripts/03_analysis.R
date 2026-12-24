# Pre-specified analysis. With real data it needs a feasibility decision and a registration.
# GO runs everything. NO-GO runs the primary objective only, and nothing by gene status.
source("R/setup.R")
src <- load_sources(data_dir())
synthetic <- attr(src, "synthetic")
banner(synthetic)

private <- output_dir(synthetic, "private")
decision_file <- file.path(private, "decision.txt")
decision <- if (file.exists(decision_file)) readLines(decision_file, n = 1) else ""
if (!synthetic) {
  url <- if (file.exists("REGISTRATION.txt")) trimws(readLines("REGISTRATION.txt", n = 1)) else ""
  if (!decision %in% c("decision: GO", "decision: NO-GO")) {
    stop("Run scripts/02_feasibility.R first; the analysis needs its decision.", call. = FALSE)
  }
  if (!grepl("^https://", url)) {
    stop("Register docs/PROTOCOL.md and put its URL in REGISTRATION.txt before analysing outcomes.",
      call. = FALSE
    )
  }
}

cohort <- build_cohort(src)
p <- cohort$primary
d <- cohort$data

if (decision == "decision: NO-GO") {
  result <- median_shift(p, n_boot = as.integer(Sys.getenv("N_BOOT", "1000")))
  save_csv(result, private, "primary_objective_only.csv")
  cat("NO-GO: only the primary objective is analysed (full primary cohort). Median survival in months:\n")
  print(result, row.names = FALSE, digits = 3)
  independence <- test_independent_entry(p, marginal = TRUE)
  medians <- median_table(primary_groups(p))
  save_csv(independence, private, "primary_independence.csv")
  save_csv(medians, private, "primary_medians.csv")
  cat("\nIs entry related to survival? Hazard ratio per year of delay:\n")
  print(independence, row.names = FALSE, digits = 3)
  cat("\nMedians in days. The group sequenced before ARPI has no delayed entry:\n")
  print(medians, row.names = FALSE, digits = 3)
  quit(status = 0)
}

label <- function(name, table) cbind(analysis = name, table)

# 1. Association of the number of altered genes with overall survival, three ways of handling entry.
methods <- c("adjusted", "naive", "prospective")
primary <- do.call(rbind, lapply(methods, function(m) label(m, summarise_cox(fit_cox(d, m, COVARIATES)))))

# 2. Primary objective: how much does ignoring delayed entry change the answer?
#    Is the adjustment trustworthy?
n_boot <- as.integer(Sys.getenv("N_BOOT", "1000"))
bias <- bootstrap_bias(d, COVARIATES, n_boot = n_boot, primary_d = p)
independence <- rbind(
  cbind(cohort = "Primary, entry alone", test_independent_entry(p, marginal = TRUE)),
  cbind(cohort = "Genomic, given genes and covariates", test_independent_entry(d, COVARIATES))
)
medians <- median_table(c(
  primary_groups(p),
  list("Genomic subcohort" = d),
  split(d, factor(d$n_altered, 0:2, c("No altered gene", "One", "Two or more")))
))
proportional <- survival::cox.zph(fit_cox(d, "adjusted", COVARIATES))$table

# 3. Sensitivity analyses, all with the adjusted model.
endpoint <- function(prefix) {
  x <- d
  x$time <- x[[paste0(prefix, "_time")]]
  x$event <- x[[paste0(prefix, "_event")]]
  x[!is.na(x$time) & !is.na(x$event) & x$time > x$entry, ]
}
adjusted <- function(x, covariates = COVARIATES) summarise_cox(fit_cox(x, "adjusted", covariates))
sensitivity <- rbind(
  label("Without covariates", adjusted(d, character())),
  label("Adding log PSA (complete cases)", adjusted(d[!is.na(d$log_psa), ], c(COVARIATES, "log_psa"))),
  label("No prior docetaxel", adjusted(d[d$prior_docetaxel == 0, ], setdiff(COVARIATES, "prior_docetaxel"))),
  label("No earlier masked regimen", adjusted(d[d$prior_masked == 0, ])),
  label("TP53 truncating variants only", adjusted(build_cohort(src, tp53_missense = FALSE)$data)),
  label("Specimen at any time", adjusted(build_cohort(src, allow_late_specimen = TRUE)$data)),
  label("Outcome: progression or death", adjusted(endpoint("pfs"))),
  label("Outcome: next treatment or death", adjusted(endpoint("ttnt")))
)

# 4. Exploratory: each gene adjusted for the other two, with Holm-adjusted p-values.
genes <- d
for (g in STUDY$genes) genes[[g]] <- as.integer(genes[[g]])
fit <- fit_cox(genes, "adjusted", c(STUDY$genes[-1], COVARIATES), exposure = STUDY$genes[1])
by_gene <- do.call(rbind, lapply(STUDY$genes, function(g) label(g, summarise_cox(fit, g))))
by_gene$p_holm <- stats::p.adjust(by_gene$p, "holm")

for (item in c("primary", "bias", "independence", "medians", "sensitivity", "by_gene")) {
  cat("\n==", item, "==\n")
  x <- get(item)
  numeric <- vapply(x, is.numeric, logical(1))
  x[numeric] <- lapply(x[numeric], signif, 3)
  print(x, row.names = FALSE)
  save_csv(get(item), private, paste0(item, ".csv"))
}
utils::write.csv(proportional, file.path(private, "proportional_hazards.csv"))
writeLines(utils::capture.output(utils::sessionInfo()), file.path(private, "session_info.txt"))

# 5. Figure: survival curves with and without the adjustment (full primary cohort).
grDevices::png(file.path(private, "survival_curves.png"), 1600, 1100, res = 200)
naive <- p
naive$entry <- 0
adjusted_km <- survival::survfit(survival::Surv(entry, time, event) ~ 1, data = p)
naive_km <- survival::survfit(survival::Surv(entry, time, event) ~ 1, data = naive)
graphics::par(mar = c(4.5, 4.5, 3, 1), las = 1)
plot(naive_km,
  conf.int = FALSE, xscale = 365.25, lwd = 2.5, col = "#B4552D", mark.time = FALSE,
  xlab = "Years from start of first ARPI", ylab = "Overall survival",
  main = if (synthetic) "SIMULATED DATA" else "Delayed entry and overall survival"
)
graphics::lines(adjusted_km, conf.int = FALSE, xscale = 365.25, lwd = 2.5, lty = 2, col = "#1F4E79", mark.time = FALSE)
graphics::legend("topright", c("Ignoring delayed entry", "Adjusted for delayed entry"),
  col = c("#B4552D", "#1F4E79"), lwd = 2.5, lty = 1:2, bty = "n"
)
invisible(grDevices::dev.off())
cat("\nResults saved to", private, "\n")
