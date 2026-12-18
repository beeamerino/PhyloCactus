# Audit Non-Monophyletic Ingroup Genera on a Rooted Support Tree

Roots a maximum-likelihood support topology on the designated outgroup
clade via
[`root_on_clade()`](https://beeamerino.github.io/PhyloCactus/reference/root_on_clade.md),
classifies internal splits against the topological constraint via
[`classify_constrained_nodes()`](https://beeamerino.github.io/PhyloCactus/reference/classify_constrained_nodes.md),
identifies every ingroup genus sampled by two or more terminals that
does not form a clade, and distinguishes supported topological conflict
(`FBP >= 70` on an unconstrained contradicting node) from weakly
supported bifurcations (`FBP < 70`) that collapse into soft polytomies.

## Usage

``` r
audit_nonmonophyletic_genera(
  tree,
  constraint_tree,
  single_locus_species = character(0),
  rooting_pattern = "^(Talinum|Talinella)_",
  outgroup_pattern = "^(Talinum|Talinella|Anacampseros|Grahamia|Talinopsis|Portulaca)_",
  support_threshold = 70
)
```

## Arguments

- tree:

  An `ape` `phylo` object, or a path to a Newick file carrying `FBP`
  support values as internal node labels.

- constraint_tree:

  An `ape` `phylo` object, or a path to a Newick file holding the
  topology passed to `RAxML-NG --tree-constraint`.

- single_locus_species:

  Character vector of terminal names sampled by a single locus, used to
  re-evaluate monophyly after dropping single-locus terminals. Defaults
  to `character(0)`.

- rooting_pattern:

  Regular expression identifying the rooting outgroup terminals passed
  to
  [`root_on_clade()`](https://beeamerino.github.io/PhyloCactus/reference/root_on_clade.md).
  Defaults to `"^(Talinum|Talinella)_"`.

- outgroup_pattern:

  Regular expression matching all non-ingroup terminals excluded from
  the genus audit. Defaults to
  `"^(Talinum|Talinella|Anacampseros|Grahamia|Talinopsis|Portulaca)_"`.

- support_threshold:

  Numeric `FBP` cutoff separating supported contradicting clades from
  weakly supported splits. Defaults to `70`.

## Value

A `data.frame` with one row per non-monophyletic ingroup genus and 12
columns: `genus`, `species_in_tree`, `fragments`, `single_locus`,
`contradicting_clades`, `contradicting_FBP70_unconstrained`,
`contradicting_constrained`, `max_FBP_contradicting`, `best_clade_size`,
`best_clade_other_genera`, `without_single_locus`, and `reading`.

## Examples

``` r
ml_file <- system.file("extdata", "phylocactus_ml_tree.tree", package = "PhyloCactus")
con_file <- system.file("extdata", "phylocactus_constraint_tree.tree", package = "PhyloCactus")
if (nzchar(ml_file) && nzchar(con_file)) {
  head(audit_nonmonophyletic_genera(ml_file, con_file))
}
#>           genus species_in_tree fragments single_locus contradicting_clades
#> 1      Eriosyce              41         5            0                    6
#> 2      Matucana              17         5            0                    9
#> 3 Cephalocereus              13         2            0                    7
#> 4      Espostoa              11         7            0                    6
#> 5    Echinopsis              10         2            0                    9
#> 6   Pachycereus               5         2            0                    1
#>   contradicting_FBP70_unconstrained contradicting_constrained
#> 1                                 1                         0
#> 2                                 1                         0
#> 3                                 2                         0
#> 4                                 1                         0
#> 5                                 1                         0
#> 6                                 1                         0
#>   max_FBP_contradicting best_clade_size best_clade_other_genera
#> 1                    96               5              Rimacactus
#> 2                    71              14             Borzicactus
#> 3                    89               2             Lophocereus
#> 4                    87              11             Rauhocereus
#> 5                    70               2            Chamaecereus
#> 6                    97               2               Carnegiea
#>   without_single_locus                                       reading
#> 1     not monophyletic contradicted by a supported clade (FBP >= 70)
#> 2     not monophyletic contradicted by a supported clade (FBP >= 70)
#> 3     not monophyletic contradicted by a supported clade (FBP >= 70)
#> 4     not monophyletic contradicted by a supported clade (FBP >= 70)
#> 5     not monophyletic contradicted by a supported clade (FBP >= 70)
#> 6     not monophyletic contradicted by a supported clade (FBP >= 70)
```
