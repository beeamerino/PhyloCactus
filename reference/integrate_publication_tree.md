# Render Final Publication Figures and Registry

Maps statistical support values (Felsenstein Bootstrap Proportions, FBP)
and topological constraint status onto internal nodes of the
maximum-likelihood phylogeny and the dated summary chronogram. Weakly
supported nodes below `collapse_cutoff` are collapsed into soft
polytomies in the maximum-likelihood tree, right-hand clade bars display
non-overlapping group names with italicized genus names and `(n)`
terminal counts when taxonomic annotations are available, and the
chronogram includes an uncoloured geological epoch strip above an
`Age (Ma)` axis every `5 Ma`.

## Usage

``` r
integrate_publication_tree(
  ml_support_tree_path,
  summary_chronogram_path,
  constraints_path = NULL,
  out_dir,
  collapse_cutoff = 0.7,
  constraint_tree_path = NULL,
  node_min_tips = 10L,
  group_min_tips = 10L
)
```

## Arguments

- ml_support_tree_path:

  Character. Best ML support tree path.

- summary_chronogram_path:

  Character. Chronogram path (Newick or `TreeAnnotator` NEXUS with HPD
  annotations).

- constraints_path:

  Optional character path (or data frame) for `cactus_constraints.csv`
  (or a constraint tree file if a `.tree`/`.tre` path is supplied). When
  `NULL`, uses the distributed `cactus_constraints.csv` if its terminals
  match the input phylogeny.

- out_dir:

  Character. Publication figures directory.

- collapse_cutoff:

  Numeric. Felsenstein Bootstrap Proportion (FBP) threshold below which
  weakly supported nodes are collapsed into soft polytomies (`0.0` to
  `1.0`; default `0.70`, collapsing `840` of `1,171` free nodes in the
  reference dataset).

- constraint_tree_path:

  Optional character path to the topological constraint tree
  (`cactus_constraints.tree`) used to distinguish constrained nodes
  (`Fixed by constraint tree`) from estimated bootstrap support classes.

- node_min_tips:

  Integer. Minimum descendant terminal count for plotting internal node
  support circles on large trees (`>= 30` tips). Defaults to `10L`.

- group_min_tips:

  Integer. Minimum terminal count for level-4 right-hand clade bars on
  large trees (`>= 50` tips). Defaults to `10L`.

## Value

A data frame listing exported figure files and threshold parameters.

## Examples

``` r
# Needs the folders of a run
if (FALSE) { # \dontrun{
integrate_publication_tree("cactus_support.raxml.support", "dated_summary_hpd.tree",
                           out_dir = "9_Visualization")
} # }
```
