# Where did the LacNAc go?

Two groups can have the same amount of LacNAc and use it in different
contexts. Here we work through Approach 2 of [Zhao and
Bojar](https://doi.org/10.1016/j.carres.2026.110179) with five
illustrative structures. The example uses the two-antenna case in
section 2.3 and synthetic abundances. It follows the paper’s multi-group
test and uses ordinary residual tests without variance moderation.

``` r

library(glymotif)
library(glydet)
library(glystats)
library(SummarizedExperiment)
#> Warning: replacing previous import 'S4Arrays::makeNindexFromArrayViewport' by
#> 'DelayedArray::makeNindexFromArrayViewport' when loading 'SummarizedExperiment'
```

## Count occurrences on each structure

The fourth structure carries both modifications on the same LacNAc. The
fifth carries them on different arms.

``` r

motifs <- c(
  LacNAc = "Gal(b1-4)GlcNAc",
  S = "Neu5Ac(a2-3)Gal(b1-4)GlcNAc",
  F = "Gal(b1-4)[Fuc(a1-3)]GlcNAc"
)
g <- glyparse::auto_parse(c(
  unname(motifs),
  "Neu5Ac(a2-3)Gal(b1-4)[Fuc(a1-3)]GlcNAc",
  paste0(motifs["S"], "(b1-2)Man(a1-3)[", motifs["F"],
         "(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc")
))
names(g) <- c("plain", "sialyl", "fucosyl", "joint", "two_arms")
dag <- motif_dag(g, motifs)
dag$edges
#> # A tibble: 2 × 2
#>   parent child
#>   <chr>  <chr>
#> 1 LacNAc F    
#> 2 LacNAc S
atoms <- motif_parts(dag)
ids <- c("LacNAc:own", "LacNAc:in:S", "LacNAc:in:F", "LacNAc:in:F&S")
counts <- atoms$counts[, ids]
counts
#>          LacNAc:own LacNAc:in:S LacNAc:in:F LacNAc:in:F&S
#> plain             1           0           0             0
#> sialyl            0           1           0             0
#> fucosyl           0           0           1             0
#> joint             0           0           0             1
#> two_arms          0           1           1             0
stopifnot(all(counts == rbind(diag(4), c(0, 1, 1, 0))))
stopifnot(all(rowSums(counts) == dag$counts[, "LacNAc"]))
```

The four count columns also agree with the contexts returned for these
patterns by glycowork 1.12.0 using [`get_motif_dag()` and
`get_motif_atoms()`](https://github.com/BojarLab/glycowork/blob/v1.12.0/glycowork/motif/annotate.py).
The child names refer only to this vocabulary. Adding a more general
intermediate motif can change the immediate children and hence the
parts.

## Keep the parent total fixed

Each sample has total glycan abundance 100. Five units come from the
two-arm glycan, which has two LacNAc occurrences. Thus each parent total
is 105 in absolute units or 1.05 occurrences per glycan in relative
units.

``` r

own <- rep(c(18, 22, 21, 19, 20, 20), 2)
joint <- rep(c(9, 10, 11, 12, 8, 10), 2)
sialyl <- c(12, 14, 17, 16, 18, 13, 52, 54, 57, 56, 58, 53)
x <- rbind(own, sialyl, 95 - own - joint - sialyl, joint, 5)
dimnames(x) <- list(names(g), paste0("s", 1:12))
experiment <- glyexp::GlycomicSE(
  x,
  rowData = S4Vectors::DataFrame(
    glycan_structure = unname(g),
    glycan_composition = glyrepr::as_glycan_composition(unname(g))
  ),
  colData = S4Vectors::DataFrame(group = rep(c("A", "B"), each = 6)),
  metadata = list(glycan_type = "N")
)

parts <- decompose_motifs(experiment, motifs)
absolute <- decompose_motifs(experiment, motifs, method = "absolute")
marginal <- quantify_motifs(experiment, motifs)
stopifnot(all(colSums(assay(absolute)[ids, ]) == 105))
stopifnot(isTRUE(all.equal(colSums(assay(parts)[ids, ]), assay(marginal)["LacNAc", ])))
```

A measured zero contributes zero. A part whose carriers are all missing
is unavailable. Inspect `assay(parts, "n_observed")` against
`rowData(parts)$n_carriers` to see whether all carriers were measured.

## Compare contexts and residuals

``` r

fit <- gly_motif_redistribution(parts, group_col = "group")
parents <- get_tidy_result(fit, "parents")
changes <- get_tidy_result(fit, "contexts")
parents[parents$parent == "LacNAc",
        c("method", "p_adj", "own_share", "residual_p_adj")]
#> # A tibble: 1 × 4
#>   method          p_adj own_share residual_p_adj
#>   <chr>           <dbl>     <dbl>          <dbl>
#> 1 hotelling 0.000000178     0.190              1
changes[changes$parent == "LacNAc", c("context", "shift_pp")]
#> # A tibble: 4 × 2
#>   context shift_pp
#>   <chr>      <dbl>
#> 1 F          -38.1
#> 2 F & S        0  
#> 3 S           38.1
#> 4 own          0
stopifnot(isTRUE(all.equal(changes$shift_pp[match(ids, changes$part_id)],
                           c(0, 40, -40, 0) / 105 * 100)))
stopifnot(isTRUE(all.equal(parents, get_tidy_result(
  gly_motif_redistribution(absolute), "parents"
), tolerance = 1e-8)))
```

The S-only share rises by 38.1 percentage points and the F-only share
falls by the same amount. The joint and own shares have unchanged group
means. About 19% of LacNAc occurs outside both children. A
non-significant residual test here still refers to measured, positive
own abundance. An entirely zero residual receives no test.

For a separate marginal comparison, run `gly_limma(marginal)` with
`limma` installed. The redistribution and residual p-values each have
their own adjustment family. The residual uses the glycome total as its
default reference. For an alternative denominator supply `reference` in
the same units as the parts, named by sample. The raw output includes
matched marginal and residual log-ratios.

``` r

head(get_raw_result(fit, "LacNAc")$samples)
#> # A tibble: 6 × 7
#>   .sample group parent_abundance used  residual_used log2_marginal log2_residual
#>   <chr>   <fct>            <dbl> <lgl> <lgl>                 <dbl>         <dbl>
#> 1 s1      A                 1.05 TRUE  TRUE                 0.0704         -2.47
#> 2 s2      A                 1.05 TRUE  TRUE                 0.0704         -2.18
#> 3 s3      A                 1.05 TRUE  TRUE                 0.0704         -2.25
#> 4 s4      A                 1.05 TRUE  TRUE                 0.0704         -2.40
#> 5 s5      A                 1.05 TRUE  TRUE                 0.0704         -2.32
#> 6 s6      A                 1.05 TRUE  TRUE                 0.0704         -2.32
```

With a `GlycoproteomicSE`, the same calls calculate parts separately
within each protein and site. Join results using `parent_id` and use
`.variable` to match contexts to assay rows. Keep all parts of each
selected parent. For two paired groups supply `subject_col`. With more
groups use independent samples. Check the reported failure reasons
before interpreting missing p-values.

## Use generic topologies from glyexp

A fixed tree is enough to decide whether one set of matched nodes covers
another. The 12 samples of
[`glyexp::real_experiment`](https://glycoverse.github.io/glyexp/reference/real_experiment.html)
have generic residue labels and no resolved linkages. Here HN denotes
any Hex attached to a HexNAc. SHN adds NeuAc to that Hex, and DHN adds a
dHex branch to that HexNAc. A Hex can represent several hexoses. These
labels alone cannot establish LacNAc, a Lewis epitope or a particular
linkage.

``` r

topology_motifs <- c(
  HN = "Hex(??-?)HexNAc(??-",
  SHN = "NeuAc(??-?)Hex(??-?)HexNAc(??-",
  DHN = "Hex(??-?)[dHex(??-?)]HexNAc(??-"
)
topology_parts <- decompose_motifs(
  glyexp::real_experiment, topology_motifs, ignore_linkages = TRUE
)
details <- S4Vectors::metadata(topology_parts)$motif_decomposition
details$edges
#> # A tibble: 2 × 2
#>   parent child
#>   <chr>  <chr>
#> 1 HN     DHN  
#> 2 HN     SHN
colSums(details$counts)
#>       DHN:own     HN:in:DHN HN:in:DHN&SHN     HN:in:SHN        HN:own 
#>          2125          1158           967          3546          7103 
#>       SHN:own 
#>          4522
topology_fit <- gly_motif_redistribution(topology_parts, group_col = "group")
sites <- get_tidy_result(topology_fit, "parents")
hn_sites <- sites[sites$parent == "HN", ]
table(hn_sites$status, hn_sites$failure_reason, useNA = "ifany")
#>         
#>          insufficient_samples no_variation single_part <NA>
#>   failed                   30           60          11    0
#>   ok                        0            0           0  175
```

The example uses the supplied linear abundances directly to demonstrate
the API. For a study, check feature aggregation, missingness and sample
preprocessing first. A glycan can carry several HN occurrences,
including internal and core occurrences. Use alignment constraints when
a question concerns a particular position. Only observed, complete
parent partitions with positive totals enter the redistribution test.
Sites with sparse or constant contexts remain visible with a reason for
the missing test.

With fully unlinked motifs as above, omitting `ignore_linkages` gives
the same counts. Dynamic and branch specifications also work directly on
unlinked topologies. Resolve floating branches and substituents before
decomposition, since alternative localizations can change which nodes
overlap.

A large vocabulary increases pairwise matching work, and each site
contributes rows for the shared part vocabulary. Start with focused
motifs or a small `dynamic_motifs(max_size)` and inspect carrier
coverage before scaling up.
