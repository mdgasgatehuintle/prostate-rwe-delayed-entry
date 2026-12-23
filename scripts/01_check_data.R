# Compare the downloaded files with the columns this study needs. Prints names only, no patient data.
source("R/setup.R")
dir <- data_dir()
problems <- check_schema(dir)
if (nrow(problems) > 0) {
  cat("The files do not match R/config.R. Correct SCHEMA after checking the official data guide:\n\n")
  print(problems, row.names = FALSE)
  quit(status = 1)
}
src <- load_sources(dir)
banner(attr(src, "synthetic"))
cat("All required files and columns are present.\n\n")

# Coded values that the cohort definition relies on. Read them before trusting any count.
show_values <- function(label, x) {
  cat(label, ":", paste(utils::head(sort(unique(as.character(x))), 25), collapse = " | "), "\n")
}
show_values("stage_dx", src$cancer$stage_dx)
show_values("redcap_ca_index", src$cancer$redcap_ca_index)
show_values("cpt_report_post_death", src$panel_test$cpt_report_post_death)
show_values("tm_type", src$tumor_marker$tm_type)
show_values("PSA units", src$tumor_marker$tm_result_units[src$tumor_marker$tm_type == "PSA"])
show_values("Variant_Classification", src$mutations$Variant_Classification)
show_values("CNA values", unlist(src$cna[, setdiff(names(src$cna), "Hugo_Symbol")]))
drugs <- unlist(src$regimen[, paste0("drugs_drug_", 1:5)])
cat("\nARPI names found   :", paste(intersect(STUDY$arpi, drugs), collapse = " | "), "\n")
cat("ARPI names missing :", paste(setdiff(STUDY$arpi, drugs), collapse = " | "), "\n")
similar <- unique(grep("abirat|lutamide|zytiga|xtandi", drugs, ignore.case = TRUE, value = TRUE))
cat("Similar drug names :", paste(similar, collapse = " | "), "\n")

out <- output_dir(attr(src, "synthetic"), "private")
save_csv(source_hashes(dir), out, "source_files.csv")
cat("\nFile checksums saved to", out, "\n")
