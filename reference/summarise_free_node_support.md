# Summarise Free-Node Bootstrap Support by Clade Size

Partitions the internal nodes of an annotated maximum-likelihood
topology into constrained and unconstrained splits via
[`classify_constrained_nodes()`](https://beeamerino.github.io/PhyloCactus/reference/classify_constrained_nodes.md),
optionally pairs each node with its transfer bootstrap expectation
(`TBE`) score matched by unrooted bipartition, excludes imposed nodes
and trivial zero-tip root splits, and tabulates median support and `FBP`
frequency classes across clade-size intervals.

## Usage

``` r
summarise_free_node_support(
  tree,
  constraint_tree,
  tbe_tree = NULL,
  size_breaks = c(2, 10, 50, 200, Inf),
  size_labels = c("2–10", "11–50", "51–200", "> 200")
)
```

## Arguments

- tree:

  An `ape` `phylo` object, or a path to a Newick file carrying `FBP`
  support values (in percent, `0` to `100`) as internal node labels.

- constraint_tree:

  An `ape` `phylo` object, or a path to a Newick file holding the
  topology passed to `RAxML-NG --tree-constraint`.

- tbe_tree:

  Optional `ape` `phylo` object, or path to a Newick file carrying `TBE`
  node labels (as proportions, `0` to `1`) on the same topology. Matched
  to `tree` by canonical unrooted bipartition key. Defaults to `NULL`.

- size_breaks:

  Numeric vector of break points passed to
  [`base::cut()`](https://rdrr.io/r/base/cut.html) (`right = TRUE`,
  `include.lowest = TRUE`) on `n_tips` (the smaller side of each
  unrooted bipartition). Defaults to `c(2, 10, 50, 200, Inf)`.

- size_labels:

  Character vector of interval labels of length
  `length(size_breaks) - 1L`. Defaults to
  `c("2\u201310", "11\u201350", "51\u2013200", "> 200")`.

## Value

A `data.frame` with one row per size class followed by
`"All free nodes"`, containing columns `size_class`, `nodes`,
`median_fbp`, `n_fbp_ge90`, `n_fbp_70_89`, `n_fbp_lt70`,
`median_tbe_raw`, and `median_tbe` (`median_tbe_raw` rounded half-up to
three decimal places).

## Examples

``` r
ml_file <- system.file("extdata", "phylocactus_ml_tree.tree", package = "PhyloCactus")
con_file <- system.file("extdata", "phylocactus_constraint_tree.tree", package = "PhyloCactus")
if (nzchar(ml_file) && nzchar(con_file)) {
  summarise_free_node_support(ml_file, con_file)
}
#>       size_class nodes median_fbp n_fbp_ge90 n_fbp_70_89 n_fbp_lt70
#> 1           2–10   911       53.0        171         119        621
#> 2          11–50   210       25.5         19          19        172
#> 3         51–200    39        8.0          2           1         36
#> 4          > 200    11       39.0          0           0         11
#> 5 All free nodes  1171       45.0        192         139        840
#>   median_tbe_raw median_tbe
#> 1             NA         NA
#> 2             NA         NA
#> 3             NA         NA
#> 4             NA         NA
#> 5             NA         NA
```
