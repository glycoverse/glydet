# Quantify mutually exclusive motif contexts

Split motif occurrences by their immediate children before applying the
linear weights used by
[`quantify_motifs()`](https://glycoverse.github.io/glydet/dev/reference/quantify_motifs.md).
Glycoproteomic data are quantified separately by protein and glycosite.

## Usage

``` r
decompose_motifs(
  exp,
  motifs,
  method = "relative",
  alignments = NULL,
  ignore_linkages = FALSE
)
```

## Arguments

- exp:

  A
  [`glyexp::GlycomicSE()`](https://glycoverse.github.io/glyexp/reference/GlycomicSE.html)
  or
  [`glyexp::GlycoproteomicSE()`](https://glycoverse.github.io/glyexp/reference/GlycoproteomicSE.html)
  object. Before using this function, you should preprocess the data
  using the `glyclean` package. For glycoproteomics data, the data
  should be aggregated to the "gfs" (glycoforms with structures) level
  using
  [`glyclean::aggregate()`](https://glycoverse.github.io/glyclean/reference/aggregate.html).
  Also, please make sure that the `glycan_structure` column is present
  in
  [`SummarizedExperiment::rowData()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html),
  as not all glycoproteomics identification softwares provide this
  information. "glycan_structure" can be a
  [`glyrepr::glycan_structure()`](https://glycoverse.github.io/glyrepr/reference/glycan_structure.html)
  vector, or a character vector of glycan structure strings supported by
  [`glyparse::auto_parse()`](https://glycoverse.github.io/glyparse/reference/auto_parse.html).

- motifs:

  Motif names, patterns, parsed structures or a specification accepted
  by
  [`glymotif::motif_dag()`](https://glycoverse.github.io/glymotif/reference/motif_dag.html).

- method:

  Either `"relative"` (default) or `"absolute"` as in
  [`quantify_motifs()`](https://glycoverse.github.io/glydet/dev/reference/quantify_motifs.md).

- alignments:

  Optional per-motif alignment as in
  [`glymotif::motif_dag()`](https://glycoverse.github.io/glymotif/reference/motif_dag.html).

- ignore_linkages:

  A logical value. If `TRUE`, linkages will be ignored in the
  comparison. See
  [`glymotif::have_motifs()`](https://glycoverse.github.io/glymotif/reference/have_motif.html)
  for details.

## Value

A `SummarizedExperiment` with original sample order,
[`colData()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
and metadata. The first assay, `abundance`, contains linear part values.
`n_observed` counts measured carrier rows, including measured zeros.
`reference` is the glycome or site total in assay units (one for defined
relative profiles) for log-ratio comparisons.

[`rowData()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
contains `parent_id` (site-specific), `parent` (motif ID),
`motif_structure`, `alignment`, `part_id` (within the vocabulary),
`context`, `children`, `own`, `n_parts`, `n_carriers`, and site
identifiers and annotations where applicable. Row names identify parts
across sites. `metadata()$motif_decomposition` records the source assay,
feature order and structures, part count matrix, graph nodes and edges,
method, input residue resolution (`mono_type`), effective topology-only
matching (`topology_only`) and linkage policy. This records the original
construction even after subsetting. Keep all rows for each parent used
in downstream tests.

## Details

The motif vocabulary and containment graph are determined once from the
input structures. A fixed topology is sufficient for generic motifs such
as `Hex(??-?)HexNAc(??-`. Use fully unlinked patterns or explicitly set
`ignore_linkages = TRUE`. These counts describe residue classes and
branches. They do not distinguish specific isomers, linkages or anomers.
Missing structures and floating groups cannot define mutually exclusive
occurrences. A part counts occurrences of its parent, even when a child
has several copies of the parent. Only the observed combinations and an
explicit own part are materialized. A leaf has just its own part. The
full set of columns is shared across sites.

Absolute values sum abundance times occurrence count. Relative values
divide that sum by the total observed abundance in the glycome or site.
Both exclude missing observations from sums, as in
[`quantify_motifs()`](https://glycoverse.github.io/glydet/dev/reference/quantify_motifs.md).
A context with carriers but no measured carrier is missing, even if
unrelated glycans were measured. A context with no structural carrier
contributes zero. An entirely unmeasured sample at a site has missing
values throughout. A measured zero total gives absolute zeros and
undefined relative values. For complete partitions the sum equals the
corresponding marginal. Do not replace missing parts with zeros for
log-ratio analysis.

## See also

[`glymotif::motif_parts()`](https://glycoverse.github.io/glymotif/reference/motif_dag.html),
[`quantify_motifs()`](https://glycoverse.github.io/glydet/dev/reference/quantify_motifs.md)

## Examples

``` r
library(SummarizedExperiment)
g <- glyparse::auto_parse(c("Gal(b1-4)GlcNAc", "Neu5Ac(a2-3)Gal(b1-4)GlcNAc"))
x <- glyexp::GlycomicSE(
  matrix(c(2, 8, 6, 4), 2, dimnames = list(c("g1", "g2"), c("s1", "s2"))),
  rowData = S4Vectors::DataFrame(
    glycan_structure = g, glycan_composition = glyrepr::as_glycan_composition(g)
  ),
  metadata = list(glycan_type = "N")
)
motifs <- c(LacNAc = "Gal(b1-4)GlcNAc", sialyl = "Neu5Ac(a2-3)Gal(b1-4)GlcNAc")
parts <- decompose_motifs(x, motifs)
assay(parts)[rowData(parts)$parent == "LacNAc", ]
#>                   s1  s2
#> LacNAc:in:sialyl 0.8 0.4
#> LacNAc:own       0.2 0.6

# Generic topologies at individual glycosites
topology <- c(
  HN = "Hex(??-?)HexNAc(??-",
  SHN = "NeuAc(??-?)Hex(??-?)HexNAc(??-"
)
gp <- glyexp::real_experiment[1:20, ]
decompose_motifs(gp, topology, ignore_linkages = TRUE)
#> class: SummarizedExperiment 
#> dim: 21 12 
#> metadata(5): glycan_type quant_method scale exp_type
#>   motif_decomposition
#> assays(3): abundance n_observed reference
#> rownames(21): 6:P010193:161:HN:in:SHN 6:P010193:161:HN:own ...
#>   6:P436523:109:HN:own 6:P436523:109:SHN:own
#> rowData names(16): part_id parent ... peptide_site gene
#> colnames(12): C1 C2 ... Y2 Y3
#> colData names(1): group
```
