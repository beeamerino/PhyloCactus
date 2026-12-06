# Infer Maximum-Likelihood Phylogeny under Constrained Search

Infers the maximum-likelihood evolutionary hypothesis explaining the
concatenated supermatrix under specified partition models and
topological constraint scaffolds using `RAxML-NG` (Kozlov *et al.*,
2019). Executes multiple independent tree searches starting from
randomized and parsimony starting trees to avoid local likelihood
Optima.

## Usage

``` r
calculate_ml_tree(
  raxml_bin_path,
  aln_file,
  part_file,
  constraint_file,
  outgroup = NULL,
  n_init_trees = "rand{25},pars{25}",
  seed = NULL,
  n_workers = NULL,
  min_threads_per_worker = 4L,
  threads = 4,
  output_dir = dirname(aln_file),
  prefix = "cactus_search"
)
```

## Arguments

- raxml_bin_path:

  Character. System command or full path to executable `RAxML-NG`
  binary.

- aln_file:

  Character. Path to input PHYLIP supermatrix alignment file.

- part_file:

  Character. Path to partition file specifying substitution models per
  partition.

- constraint_file:

  Character. Path to Newick topological constraint scaffold file.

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

- n_init_trees:

  Character. Initial starting tree specifications. Defaults to
  `"rand{25},pars{25}"` (25 random + 25 parsimony trees).

- seed:

  Integer. Random seed for reproducible tree search initialization.
  Defaults to `NULL` (random).

- n_workers:

  Integer. Parallel worker process count for RAxML-NG. If `NULL`
  (default), derived from `threads`, `n_init_trees` and
  `min_threads_per_worker` so that workers divide the starting tree
  count evenly and no worker idles in the final round. Set to `1` to
  reproduce a strictly sequential search.

- min_threads_per_worker:

  Integer. Lower bound on threads per worker when `n_workers` is
  derived. Defaults to `4L`.

- threads:

  Integer. Total number of CPU threads available to the search. Defaults
  to `4`.

- output_dir:

  Character. Directory path to save resulting maximum-likelihood tree
  files. Defaults to `dirname(aln_file)`.

- prefix:

  Character. Output file prefix. Defaults to `"cactus_search"`.

## Value

A named list containing paths to the best ML tree (`.raxml.bestTree`)
and all evaluated trees (`.raxml.mlTrees`).

## References

Kozlov, A. M., Darriba, D., Flouri, T., Morel, B., & Stamatakis, A.
(2019). RAxML-NG: a fast, scalable and user-friendly tool for maximum
likelihood phylogenetic inference. *Bioinformatics*, 35(21), 4453-4455.
[doi:10.1093/bioinformatics/btz305](https://doi.org/10.1093/bioinformatics/btz305)

## Examples

``` r
if (FALSE) { # \dontrun{
calculate_ml_tree(
  raxml_bin_path = "raxml-ng",
  aln_file = "ALIGNMENT_supermatrix.phy",
  part_file = "MODELTEST_cactus_phylo.part.aicc",
  constraint_file = "cactus_constraints.tree"
)
} # }
```
