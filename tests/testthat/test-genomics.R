status <- function(...) {
  src <- tiny_release()
  s <- src$panel_test
  out <- classify_samples(
    data.frame(sample = s$cpt_genie_sample_id, assay = s$cpt_seq_assay_id),
    src$mutations, src$cna, src$panel_genes, ...
  )
  rownames(out) <- s$record_id
  out
}

test_that("missense counts in TP53 but not in PTEN", {
  s <- status()["OK_EARLY", ]
  expect_true(s$TP53)
  expect_false(s$PTEN)
  expect_equal(s$n_altered, 1)
  expect_false(status(tp53_missense = FALSE)["OK_EARLY", "TP53"])
})

test_that("deep deletion counts and shallow loss does not", {
  s <- status()["OK_LATE", ]
  expect_equal(c(s$TP53, s$PTEN, s$RB1), c(FALSE, TRUE, TRUE))
  expect_equal(s$n_altered, 2)
})

test_that("an uncovered gene is unknown, never intact", {
  s <- status()["SMALL_PANEL", ]
  expect_true(is.na(s$RB1))
  expect_false(s$evaluable)
  expect_true(is.na(s$n_altered))
})

test_that("missing copy number makes PTEN unknown unless a mutation is seen", {
  src <- tiny_release()
  src$cna[["OK_EARLY-T"]] <- NA
  samples <- data.frame(sample = "OK_EARLY-T", assay = "LARGE")
  expect_true(is.na(classify_samples(samples, src$mutations, src$cna, src$panel_genes)$PTEN))
  src$mutations$Variant_Classification[2] <- "Nonsense_Mutation"
  expect_true(classify_samples(samples, src$mutations, src$cna, src$panel_genes)$PTEN)
})
