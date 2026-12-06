# Estimate Temporal Bootstrap Replicates Constrained to Best ML Topology

Generates non-parametric bootstrap tree replicates where branch lengths
are re-estimated while holding the focal maximum-likelihood topology
constrained. Temporal bootstraps propagate branch length uncertainty
into downstream penalized likelihood divergence time estimation
(`treePL`), providing empirical confidence intervals for node ages
without introducing topological variance.

## Usage

``` r
calculate_temporal_bootstraps(
  raxml_bin_path,
  aln_file,
  part_file,
  best_tree_file,
  bs_trees = 500,
  outgroup = NULL,
  seed = NULL,
  threads = 4,
  workers = NULL,
  blopt = "nr_safe",
  output_dir = dirname(aln_file),
  prefix = "cactus_temporal"
)
```

## Arguments

- raxml_bin_path:

  Character. System command or full path to executable `RAxML-NG`
  binary.

- aln_file:

  Character. Path to input PHYLIP supermatrix alignment file.

- part_file:

  Character. Path to partition file specifying substitution models.

- best_tree_file:

  Character. Path to reference maximum-likelihood tree topology file
  (used as constraint).

- bs_trees:

  Integer. Total number of temporal bootstrap trees to generate.
  Defaults to `500`.

- outgroup:

  Character vector of terminals passed to `RAxML-NG --outgroup`, or
  `NULL` (default); multiple terminals are joined with commas. With
  `--outgroup`, `RAxML-NG` writes its trees rooted on the stem of these
  terminals, with the root at the midpoint of that stem: the best tree,
  the bootstrap replicates and the 500 temporal replicates of the
  reference run were written so (`RAxML-NG` 1.2.2, eight Talinaceae
  terminals against 1200). The root is a choice and not an estimate,
  since under time-reversible substitution models every rooting of a
  topology has the same likelihood.
  [`automate_treePL()`](https://beeamerino.github.io/PhyloCactus/reference/automate_treePL.md)
  dates a rooted tree with its own root and applies its own `outgroup`
  only to trees that arrive unrooted. Declaring the same set at every
  stage roots the maximum-likelihood search, the bootstrap replicates
  and the temporal bootstraps on the same edge. Derive it with
  [`resolve_rooting_outgroup()`](https://beeamerino.github.io/PhyloCactus/reference/resolve_rooting_outgroup.md);
  do not name a terminal by hand.

- seed:

  Integer. Random seed for reproducible temporal bootstrap
  initialization. Defaults to `NULL` (random).

- threads:

  Integer. Number of CPU threads. Defaults to `4`.

- workers:

  Integer or NULL. Number of parallel tree search workers. If `NULL`,
  auto-configured. Defaults to `NULL`.

- blopt:

  Character. Branch length optimization method (`"nr_safe"` or
  `"nr_fast"`). Defaults to `"nr_safe"`, the more conservative of the
  two.

- output_dir:

  Character. Directory path to save output temporal bootstrap trees.
  Defaults to `dirname(aln_file)`.

- prefix:

  Character. Output file prefix. Defaults to `"cactus_temporal"`.

## Value

Character path to the resulting temporal bootstrap trees file
(`.raxml.bootstraps`).

## Examples

``` r
# Needs the external program and the files of a run
if (FALSE) { # \dontrun{
calculate_temporal_bootstraps("raxml-ng", "supermatrix.phy", "cactus_modeltest.part.aicc",
                              "cactus_ml.raxml.bestTree", bs_trees = 100, seed = 87786)
} # }
```
