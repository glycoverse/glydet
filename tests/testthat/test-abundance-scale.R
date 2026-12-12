test_that("nonlinear and invalid scales are rejected before any computation", {
  for (proteomics in c(FALSE, TRUE)) {
    exp <- scale_test_exp(proteomics)
    for (scale in list(
      "log",
      "log2",
      "log10",
      "logx",
      "unknown",
      NA_character_,
      NULL,
      character(),
      c("raw", "log"),
      1
    )) {
      input <- set_test_scale(exp, scale)
      expect_error(
        derive_traits(input, trait_fns = list(p = prop(selected))),
        "require linear abundances"
      )
      # Invalid motif ensures scale validation happens before motif work.
      expect_error(
        quantify_motifs(input, motifs = NULL),
        "require linear abundances"
      )
    }
  }
})

test_that("raw mixed traits have explicit unlogged output and preserve sample metadata", {
  traits <- list(
    p = prop(selected),
    r = ratio(selected, !selected),
    m = wmean(count),
    s = wsum(count),
    t = total(count > 0)
  )
  for (proteomics in c(FALSE, TRUE)) {
    input <- set_test_scale(scale_test_exp(proteomics), "raw")
    se <- derive_traits(input, trait_fns = traits)
    expect_equal(
      unname(SummarizedExperiment::assay(se)),
      matrix(c(.25, 1 / 3, 3.5, 14, 4, .25, 1 / 3, 3.5, 28, 8), 5)
    )
    expect_identical(S4Vectors::metadata(se)$scale, "raw")
    expect_identical(S4Vectors::metadata(se)$scale_test_note, "preserved")
    expect_identical(
      SummarizedExperiment::colData(se),
      SummarizedExperiment::colData(input)
    )
    expect_identical(colnames(se), colnames(input))
    expect_s4_class(se, "SummarizedExperiment")
    if (proteomics) {
      expect_equal(SummarizedExperiment::rowData(se)$protein, rep("P1", 5))
      expect_equal(
        SummarizedExperiment::rowData(se)$protein_site,
        rep(10L, 5)
      )
    }
  }
})

test_that("absent scale is backward compatible but output scale is explicit", {
  for (proteomics in c(FALSE, TRUE)) {
    exp <- scale_test_exp(proteomics)
    S4Vectors::metadata(exp)$scale <- NULL
    results <- list(
      derive_traits(exp, list(p = prop(selected))),
      quantify_motifs(exp, c(mannose = "Man"), method = "relative"),
      quantify_motifs(exp, c(mannose = "Man"), method = "absolute")
    )
    for (i in seq_along(results)) {
      se <- results[[i]]
      expect_identical(S4Vectors::metadata(se)$scale, "raw")
      expect_identical(S4Vectors::metadata(se)$scale_test_note, "preserved")
      expected <- if (i == 3L) c(1, 2) else c(.25, .25)
      expect_equal(as.numeric(SummarizedExperiment::assay(se)), expected)
    }
  }
})

test_that("the reported log2 proportion bug errors instead of returning zero", {
  exp <- set_test_scale(scale_test_exp(), "log2")
  SummarizedExperiment::assay(exp) <- log2(SummarizedExperiment::assay(exp))
  expect_error(
    derive_traits(exp, list(p = prop(selected))),
    "require linear abundances"
  )
  # The factory itself has no scale metadata: passing logged data directly is invalid.
  expect_equal(
    unname(prop(selected)(
      matrix(log2(c(1, 3)), 2),
      tibble::tibble(selected = c(TRUE, FALSE))
    )),
    0
  )
})

test_that("relative and absolute motifs return unlogged values for both experiment types", {
  for (proteomics in c(FALSE, TRUE)) {
    exp <- set_test_scale(scale_test_exp(proteomics), "raw")
    for (method in c("relative", "absolute")) {
      se <- quantify_motifs(exp, c(mannose = "Man"), method = method)
      expect_identical(S4Vectors::metadata(se)$scale, "raw")
      expected <- if (method == "relative") c(.25, .25) else c(1, 2)
      expect_equal(as.numeric(SummarizedExperiment::assay(se)), expected)
    }
  }
})
