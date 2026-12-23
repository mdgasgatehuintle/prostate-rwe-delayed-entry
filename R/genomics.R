# Tumor-suppressor status per sequenced sample.
#
# The key distinction is between "not altered" and "not evaluable". A gene that a panel does not
# cover, or whose copy number was not measured, must not be counted as intact.

#' Genes covered by each panel (at least one exon captured).
panel_coverage <- function(panel_genes) {
  exons <- panel_genes[tolower(panel_genes$Feature_Type) == "exon", ]
  unique(exons[, c("SEQ_ASSAY_ID", "Hugo_Symbol")])
}

#' Classify each study gene in each sample as TRUE (altered), FALSE (intact) or NA (unknown).
#'
#' @param samples data.frame with `sample` and `assay`.
#' @param tp53_missense count TP53 missense variants (primary definition: TRUE).
classify_samples <- function(samples, mutations, cna, panel_genes, tp53_missense = TRUE) {
  coverage <- panel_coverage(panel_genes)
  out <- samples
  for (gene in STUDY$genes) {
    covered <- samples$assay %in% coverage$SEQ_ASSAY_ID[coverage$Hugo_Symbol == gene]

    counted <- STUDY$truncating
    if (tp53_missense && gene %in% STUDY$missense_genes) counted <- c(counted, "Missense_Mutation")
    mutated <- samples$sample %in% mutations$Tumor_Sample_Barcode[
      mutations$Hugo_Symbol == gene & mutations$Variant_Classification %in% counted
    ]

    copy <- cna_values(cna, gene, samples$sample)
    deleted <- !is.na(copy) & copy <= STUDY$deep_deletion

    status <- rep(FALSE, nrow(samples))
    if (gene %in% STUDY$genes_needing_cna) status[is.na(copy)] <- NA
    status[!covered] <- NA
    # Positive evidence is enough even if the other assay is missing.
    status[(covered & mutated) | deleted] <- TRUE
    out[[gene]] <- status
  }
  altered <- as.matrix(out[, STUDY$genes])
  out$evaluable <- rowSums(is.na(altered)) == 0
  # 0, 1 or 2 (two or more) altered genes; NA unless all three are evaluable.
  out$n_altered <- ifelse(out$evaluable, pmin(rowSums(altered), 2), NA)
  out
}

#' Copy-number values of one gene for given samples; NA when not measured.
cna_values <- function(cna, gene, samples) {
  row <- cna[cna$Hugo_Symbol == gene, , drop = FALSE]
  if (nrow(row) > 1) stop("data_CNA.txt has duplicated rows for ", gene, call. = FALSE)
  if (nrow(row) == 0) {
    return(rep(NA_real_, length(samples)))
  }
  values <- rep(NA_real_, length(samples))
  present <- samples %in% names(row)
  values[present] <- suppressWarnings(as.numeric(unlist(row[1, samples[present]])))
  values
}
