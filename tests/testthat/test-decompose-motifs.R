part_experiment <- function(site = FALSE) {
  g <- glyparse::auto_parse(c(
    "Gal(b1-4)GlcNAc(b1-",
    "Neu5Ac(a2-3)Gal(b1-4)GlcNAc(b1-",
    "Gal(b1-4)[Fuc(a1-3)]GlcNAc(b1-",
    "Neu5Ac(a2-3)Gal(b1-4)[Fuc(a1-3)]GlcNAc(b1-"
  ))
  x <- matrix(c(10, 20, 30, 40, 20, 0, 5, 25, 30, 10, 15, 5), nrow = 4)
  if (site) {
    x <- rbind(x, x[2:3, ] * 2, x[1:2, ] * 3)
    g <- g[c(1:4, 2, 3, 1, 2)]
  }
  dimnames(x) <- list(paste0("g", seq_len(nrow(x))), c("b", "a", "c"))
  rows <- S4Vectors::DataFrame(
    glycan_structure = g,
    glycan_composition = glyrepr::as_glycan_composition(g)
  )
  constructor <- glyexp::GlycomicSE
  if (site) {
    rows$protein <- rep(c("P", "Q"), c(6, 2))
    rows$protein_site <- rep(c(11L, 12L, 11L), c(4, 2, 2))
    rows$gene <- paste0(rows$protein, "-gene")
    constructor <- glyexp::GlycoproteomicSE
  }
  constructor(
    x,
    rowData = rows,
    colData = S4Vectors::DataFrame(
      group = c("B", "A", "C"),
      row.names = colnames(x)
    ),
    metadata = list(glycan_type = "N", batch = "xyz")
  )
}

part_motifs <- function() {
  c(
    P = "Gal(b1-4)GlcNAc",
    S = "Neu5Ac(a2-3)Gal(b1-4)GlcNAc",
    F = "Gal(b1-4)[Fuc(a1-3)]GlcNAc"
  )
}

test_that("both weighting methods reconstruct each corresponding marginal", {
  for (site in c(FALSE, TRUE)) {
    exp <- part_experiment(site)
    for (method in c("absolute", "relative")) {
      out <- decompose_motifs(exp, part_motifs(), method)
      marginal <- quantify_motifs(exp, part_motifs(), method)
      expect_s4_class(out, "SummarizedExperiment")
      expect_identical(
        SummarizedExperiment::colData(out),
        SummarizedExperiment::colData(exp)
      )
      expect_equal(S4Vectors::metadata(out)$batch, "xyz")
      expect_equal(S4Vectors::metadata(out)$scale, "raw")
      source <- S4Vectors::metadata(out)$motif_decomposition
      expect_identical(source$source_ids, rownames(exp))
      expect_equal(rownames(source$counts), rownames(exp))
      rows <- test_var_info(out)
      mr <- test_var_info(marginal)
      expect_true(glyrepr::is_glycan_structure(rows$motif_structure))
      for (i in seq_len(nrow(mr))) {
        sel <- rows$parent == mr$trait[i]
        if (site) {
          sel <- sel &
            rows$protein == mr$protein[i] &
            rows$protein_site == mr$protein_site[i]
        }
        expect_equal(sum(rows$own[sel]), 1)
        expect_equal(
          colSums(SummarizedExperiment::assay(out)[sel, , drop = FALSE]),
          SummarizedExperiment::assay(marginal)[i, ]
        )
      }
      reversed <- decompose_motifs(
        exp[rev(seq_len(nrow(exp))), 3:1],
        rev(part_motifs()),
        method
      )
      expect_equal(
        SummarizedExperiment::assay(reversed)[rownames(out), colnames(out)],
        SummarizedExperiment::assay(out)
      )
      if (site) {
        expect_equal(length(unique(rows$parent_id)), 9L)
        expect_equal(rows$gene, paste0(rows$protein, "-gene"))
      }
    }
  }
})

test_that("joint coverage, missing carriers and true zeros remain distinguishable", {
  x <- part_experiment()
  m <- part_motifs()
  abs <- decompose_motifs(x, m, "absolute")
  expect_equal(
    as.numeric(SummarizedExperiment::assay(abs)["P:in:F&S", ]),
    c(40, 25, 5)
  )
  expect_equal(
    as.numeric(SummarizedExperiment::assay(abs, "reference")[1, ]),
    c(100, 50, 60)
  )
  SummarizedExperiment::assay(x)[2, 1] <- NA_real_
  SummarizedExperiment::assay(x)[, 3] <- NA_real_
  abs <- decompose_motifs(x, m, "absolute")
  values <- SummarizedExperiment::assay(abs)
  expect_true(is.na(values["P:in:S", 1]))
  expect_equal(values["P:in:S", 2], 0)
  expect_equal(
    as.numeric(SummarizedExperiment::assay(abs, "n_observed")["P:in:S", ]),
    c(0, 1, 0)
  )
  expect_true(all(is.na(values[, 3])))
  expect_equal(values["P:own", 1], 10)
  expect_equal(values["S:own", 1], 40)
  SummarizedExperiment::assay(x)[, 3] <- 0
  expect_true(all(is.na(SummarizedExperiment::assay(decompose_motifs(x, m))[,
    3
  ])))
  expect_true(all(
    SummarizedExperiment::assay(decompose_motifs(x, m, "absolute"))[, 3] == 0
  ))
  site <- decompose_motifs(part_experiment(TRUE), m)
  absent <- test_var_info(site)$n_carriers == 0
  expect_true(any(absent))
  expect_true(all(SummarizedExperiment::assay(site)[absent, ] == 0))
})

test_that("parsed definitions and extracted motifs work, invalid abundance fails early", {
  exp <- part_experiment()
  m <- part_motifs()
  expect_equal(
    SummarizedExperiment::assay(decompose_motifs(exp, glyparse::auto_parse(m))),
    SummarizedExperiment::assay(decompose_motifs(exp, m))
  )
  expect_gt(nrow(decompose_motifs(exp, glymotif::dynamic_motifs(2))), 0)
  S4Vectors::metadata(exp)$scale <- "log2"
  expect_error(decompose_motifs(exp, NULL), "require linear")
  S4Vectors::metadata(exp)$scale <- "raw"
  SummarizedExperiment::assay(exp)[1, 1] <- Inf
  expect_error(decompose_motifs(exp, m), "non-negative")
})

test_that("generic topology parts agree with site-specific marginal quantification", {
  exp <- glyexp::real_experiment[1:20, ]
  motifs <- c(
    HN = "Hex(??-?)HexNAc(??-",
    SHN = "NeuAc(??-?)Hex(??-?)HexNAc(??-",
    FHN = "Hex(??-?)[dHex(??-?)]HexNAc(??-"
  )
  for (method in c("relative", "absolute")) {
    y <- decompose_motifs(exp, motifs, method, ignore_linkages = TRUE)
    details <- S4Vectors::metadata(y)$motif_decomposition
    expect_identical(details$mono_type, "generic")
    expect_true(details$topology_only)
    expect_true(details$ignore_linkages)
    expect_identical(details$source_ids, rownames(exp))
    expect_identical(
      SummarizedExperiment::colData(y),
      SummarizedExperiment::colData(exp)
    )
    expect_setequal(details$edges$child, c("SHN", "FHN"))
    r <- test_var_info(y)
    marginal <- quantify_motifs(exp, motifs, method, ignore_linkages = TRUE)
    mr <- test_var_info(marginal)
    k <- paste(r$protein, r$protein_site, r$parent)
    target <- paste(mr$protein, mr$protein_site, mr$trait)
    sums <- rowsum(SummarizedExperiment::assay(y), k)[target, , drop = FALSE]
    ok <- is.finite(sums)
    expect_true(any(ok))
    expect_equal(sums[ok], SummarizedExperiment::assay(marginal)[ok])
    expect_equal(
      SummarizedExperiment::assay(y),
      SummarizedExperiment::assay(decompose_motifs(exp, motifs, method))
    )
  }
  expect_error(
    decompose_motifs(
      exp,
      c(specific = "Gal(b1-4)GlcNAc"),
      ignore_linkages = TRUE
    ),
    "generic motifs"
  )
})
