scale_test_exp <- function(proteomics = FALSE) {
  structures <- glyparse::parse_iupac_condensed(c("Man(b1-4)GlcNAc", "GlcNAc"))
  info <- tibble::tibble(
    glycan_structure = structures,
    glycan_composition = glyrepr::as_glycan_composition(structures),
    selected = c(TRUE, FALSE),
    count = c(2, 4)
  )
  if (proteomics) {
    info$protein <- "P1"
    info$protein_site <- 10L
  }
  constructor <- if (proteomics) {
    glyexp::GlycoproteomicSE
  } else {
    glyexp::GlycomicSE
  }
  constructor(
    matrix(c(1, 3, 2, 6), 2, dimnames = list(c("V1", "V2"), c("S1", "S2"))),
    colData = S4Vectors::DataFrame(group = factor(c("A", "B"))),
    rowData = S4Vectors::DataFrame(info),
    metadata = list(glycan_type = "N", scale_test_note = "preserved")
  )
}

set_test_scale <- function(exp, scale) {
  S4Vectors::metadata(exp)["scale"] <- list(scale)
  exp
}
