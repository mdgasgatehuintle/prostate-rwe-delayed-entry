# Count patients and events and apply the go/no-go rule. Never shows outcomes by gene status.
source("R/setup.R")
src <- load_sources(data_dir())
synthetic <- attr(src, "synthetic")
banner(synthetic)

cohort <- build_cohort(src)
table <- feasibility_table(cohort)
decision <- feasibility_decision(cohort)

private <- output_dir(synthetic, "private")
shareable <- output_dir(synthetic, "shareable")
save_csv(table, private, "feasibility_full.csv")
save_csv(decision$rules, private, "feasibility_rules.csv")
save_csv(make_shareable(table), shareable, "feasibility.csv")
writeLines(c(paste("decision:", if (decision$go) "GO" else "NO-GO")), file.path(private, "decision.txt"))

options(width = 140)
print(make_shareable(table), row.names = FALSE, right = FALSE)
cat("\nRule                                                 met\n")
for (i in seq_len(nrow(decision$rules))) {
  cat(sprintf(
    "%-52s %-4s (minimum %d)\n", decision$rules$rule[i],
    if (decision$rules$met[i]) "yes" else "NO", as.integer(decision$rules$minimum[i])
  ))
}
cat(sprintf("\nSmallest detectable HR per altered gene: %.2f\n", decision$detectable_hr))
cat("Decision:", if (decision$go) "GO" else "NO-GO: only the primary objective can be analysed", "\n")
cat("\nShareable (rounded, small counts hidden):", shareable, "\n")
cat("Exact counts, keep on this machine     :", private, "\n")
