# Automate treePL Divergence Time Estimation Pipeline Across Bootstrap Cohorts

Automates cross-validation parameter optimization, rate smoothing
selection, and chronogram estimation across temporal bootstrap
replicates using `treePL` (Sanderson, 2002; Smith & O'Meara, 2012).
Dating the bootstrap trees, which share the maximum-likelihood topology,
gives confidence intervals on node ages that reflect branch-length
uncertainty. Every treePL output (maximum-likelihood chronogram and each
bootstrap chronogram) is validated after execution: the resulting tree
must exist, be non-empty, parse as a valid Newick topology, and be
ultrametric. A run that fails silently (e.g., because the underlying
`treePL` binary did not converge) is therefore reported as an explicit
error. The rate-smoothing parameter is selected once, by
cross-validation on the maximum-likelihood tree, and reused for all
bootstrap replicates, as in the protocol of Maurin (2020);
cross-validating each replicate would multiply the run time by the
number of replicates. The confidence intervals therefore do not include
uncertainty in the smoothing value.

## Usage

``` r
automate_treePL(
  cfg_file,
  ml_tree_file,
  bs_trees_file,
  results_dir,
  treePL_out,
  num_bs = NULL,
  numsites = NULL,
  outgroup = NULL,
  seed = NULL,
  rescale_factor = 100,
  n_prime = 10L,
  prime_rule = c("lowest", "modal"),
  cv_method = c("randomcv", "cv"),
  cvstart = 1000,
  cvstop = 1e-14,
  cv_nthreads = 1L,
  cv_outlier_factor = 5,
  wrapper_sh = NULL,
  notify = FALSE,
  notify_to = NULL,
  notify_credentials = NULL,
  treepl_bin = "treePL",
  reuse_unverified = FALSE
)
```

## Arguments

- cfg_file:

  Character. Path to primary `treePL` configuration file specifying
  calibration bounds and parameters.

- ml_tree_file:

  Character. Path to input maximum-likelihood reference tree file.

- bs_trees_file:

  Character. Path to input temporal bootstrap trees file.

- results_dir:

  Character. Directory path to save intermediate optimization results.
  Results already in it are reused only when they were produced with the
  same inputs and parameters: each stage writes its seed,
  `rescale_factor`, scaled `numsites`, the md5 of `cfg_file` and of the
  rescaled maximum-likelihood tree, the priming and cross-validation
  settings and, for the replicates, the md5 of `bs_trees_file`, the
  number of replicates, the smoothing and the optimization lines, to
  `ML_tree/run_parameters_ML_tree.csv` and
  `BS_tree/run_parameters_BS_tree.csv`. A call whose values differ, or a
  folder with results and no such table (written before 0.5.5), stops,
  unless `reuse_unverified = TRUE`. Only the folders `BS_1` to
  `BS_<num_bs>` of the call are dated and collected.

- treePL_out:

  Character. Destination directory path for final output chronograms.

- num_bs:

  Integer or NULL. Maximum number of temporal bootstrap trees to
  evaluate. If `NULL`, processes all available trees.

- numsites:

  Integer or NULL. Alignment length, in sites, of the supermatrix
  actually analyzed. If `NULL`, the `numsites` line already present in
  `cfg_file` is used. This must be the length of the matrix `RAxML-NG`
  analyzed (typically the `*.raxml.reduced.phy` produced by
  [`preprocess_partitions()`](https://beeamerino.github.io/PhyloCactus/reference/preprocess_partitions.md)),
  not a rounded figure: `treePL` uses it to convert branch lengths into
  expected substitution counts, so an incorrect value biases the rate
  smoothing. Declare the true alignment length here; the division by
  `rescale_factor` is applied internally.

- outgroup:

  Character vector of terminals used to root the maximum-likelihood tree
  and every bootstrap replicate before penalized-likelihood dating, or
  `NULL`. Defaults to `NULL`, in which case the set is derived from the
  maximum-likelihood tree with
  [`resolve_rooting_outgroup()`](https://beeamerino.github.io/PhyloCactus/reference/resolve_rooting_outgroup.md).
  Adapt `outgroup` or specify `resolve_rooting_outgroup(pattern = ...)`
  to the outgroup lineage sampled in your dataset (for example
  `"^(Talinum|Talinella)_"` when Talinaceae roots the tree). No fixed
  default is offered because a clade-level rooting set depends on what
  the supermatrix sampled and cannot be a package constant.

  **Which trees this roots.** A tree that arrives rooted is dated with
  its own root, and a message says that `outgroup` is not applied to it.
  The wrappers of `RAxML-NG` in this package pass their own `outgroup`
  to `--outgroup`, and `RAxML-NG` then writes the maximum-likelihood
  tree and every replicate rooted at the midpoint of the outgroup stem;
  so were the trees of the reference run written, and this argument was
  not applied to them. It roots the trees that arrive unrooted (written
  without `--outgroup`, or by another program), through
  [`root_on_clade()`](https://beeamerino.github.io/PhyloCactus/reference/root_on_clade.md).

  **Why a clade and not a terminal.** The root is an outgroup decision
  placed on a chosen edge of a topology the search has already chosen.
  Naming a single terminal of a sampled outgroup clade places the root
  *inside* that clade, leaving it paraphyletic in the final tree and
  collapsing its crown node onto the root. Any calibration addressed by
  the MRCA of that clade then lands on the root instead of on the node
  it was written for. Supplying the whole clade places the root on its
  stem edge, which is the intended edge. Rooting is performed by
  [`root_on_clade()`](https://beeamerino.github.io/PhyloCactus/reference/root_on_clade.md),
  which also handles the basal polytomy of an unrooted `RAxML-NG` tree
  and places the root at the midpoint of the outgroup stem: each edge at
  the root gets half of the stem, as in the trees `RAxML-NG` writes with
  `--outgroup`. Up to 0.5.5 the outgroup side got length 0, and `treePL`
  then dated the outgroup crown at the age of the root, the collapse
  that rooting on a clade is meant to avoid.

  Unrooted bootstrap replicates are rooted with the intersection of this
  set and each replicate's tip labels, so a replicate missing some
  terminals is still rooted; only a replicate missing all of them is an
  error.

  **Topological assumption.** Placing the root on the outgroup lineage
  (Talinaceae or Portulacaceae) establishes the basal split for dating.
  In the reference dataset, Talinaceae roots the tree, placing the root
  on the stem of the ACP clade (Anacampserotaceae, Cactaceae,
  Portulacaceae) and allowing maximum-likelihood inference to test
  alternative topological resolutions among the three core families
  (Ramirez-Barahona et al., 2020; Zuntini et al., 2024). State this
  assumption in Methods, and treat the root age as conditional on it.

- seed:

  Integer or NULL. Seed for every stochastic step of the run: R's choice
  of which bootstrap replicates to date, and `treePL`'s own `seed`
  keyword, which is written into the maximum-likelihood configuration
  and, offset by the replicate index, into each replicate's. `treePL`
  seeds itself from the clock when the keyword is absent. A fixed `seed`
  reproduces the run when cross-validation uses one thread, which is the
  default of `cv_nthreads`. Defaults to `NULL`, which draws one and
  reports it; record the reported value, as it is required to reproduce
  the run. The random state of the session is restored on exit.

- rescale_factor:

  Numeric. Multiplier applied to every branch length before dating, and
  the divisor applied to `numsites` in the configurations written for
  `treePL`. Defaults to `100`.

  **Why the two are one argument.** `treePL` reads a branch as
  `edge.length * numsites` expected substitutions. Branch lengths are
  rescaled because a substantial fraction of a low-divergence plastid
  supermatrix falls below the internal minimum `treePL` imposes on a
  branch, and those branches would otherwise be clamped to a common
  value, erasing the rate signal across them. Rescaling without dividing
  `numsites` by the same factor leaves `treePL` reading a matrix it
  believes to be `rescale_factor` times more informative than it is. The
  likelihood term grows with the substitution counts while the roughness
  penalty does not, so the effective smoothing becomes weaker than the
  nominal value by that factor, rates vary almost freely between
  branches, and node ages stop being determined by the data and start
  being determined by the edges of the region the calibrations leave
  feasible. The symptom is a chronogram whose calibrated nodes sit
  exactly on their bounds. Coupling the two here makes the

- n_prime:

  Integer. Priming repeats on the maximum-likelihood tree. See
  [`run_treePL_cv()`](https://beeamerino.github.io/PhyloCactus/reference/run_treePL_cv.md).

- prime_rule:

  `"lowest"` (Maurin 2020) or `"modal"`. See
  [`run_treePL_cv()`](https://beeamerino.github.io/PhyloCactus/reference/run_treePL_cv.md).

- cv_method:

  `"randomcv"`, recommended by Maurin (2020) as faster and more stable,
  or `"cv"` for leave-one-out.

- cvstart, cvstop:

  Ends of the cross-validation smoothing grid, 1e+03 and 1e-14 by
  default. See
  [`run_treePL_cv()`](https://beeamerino.github.io/PhyloCactus/reference/run_treePL_cv.md)
  for how the shape of the resulting curve is classified and reported,
  and for the warning on failed random subsamples, which is repeated
  here when the maximum-likelihood stage is read from disk.

- cv_nthreads:

  Integer. Number of threads for the cross-validation stage. Defaults to
  `1L`, which makes the cross-validation curve reproducible for a given
  `seed`. See
  [`run_treePL_cv()`](https://beeamerino.github.io/PhyloCactus/reference/run_treePL_cv.md).

- cv_outlier_factor:

  One number above 1, or `NULL`. Random subsamples of the
  cross-validation that fail, or add more than this many times the
  median chi-square increment at a smoothing value of 0.1 or below, are
  left out of the selection of the smoothing. Defaults to `5`; `NULL`
  selects on every subsample. See the section on anomalous subsamples of
  [`run_treePL_cv()`](https://beeamerino.github.io/PhyloCactus/reference/run_treePL_cv.md).

- wrapper_sh:

  Ignored, with a warning. Priming, cross-validation and dating of the
  maximum-likelihood tree run through
  [`run_treePL_cv()`](https://beeamerino.github.io/PhyloCactus/reference/run_treePL_cv.md),
  which implements the protocol of Maurin (2020) in R.

- notify:

  Logical. Send an email when the run ends, whether it finished or
  failed. The message carries the status, the start and end times, the
  elapsed time, the host and the paths of the outputs. Intended for this
  step in particular, which runs on a local machine for hours and has no
  scheduler to mail on its behalf. A notification that cannot be sent is
  reported and ignored: it never fails the run. See
  [`send_run_notification()`](https://beeamerino.github.io/PhyloCactus/reference/send_run_notification.md)
  for what has to be configured. Defaults to `FALSE`.

- notify_to, notify_credentials:

  Passed to
  [`send_run_notification()`](https://beeamerino.github.io/PhyloCactus/reference/send_run_notification.md)
  as `to` and `credentials`. Both default to `NULL`, which reads the
  `MY_EMAIL` and `PHYLOCACTUS_SMTP_CREDS` environment variables.

- treepl_bin:

  Character. Name or path of the `treePL` binary, handed down to both
  stages, the cross-validation and the dating of the bootstrap
  replicates. Defaults to `"treePL"`, which is the name both stages used
  to run with written into the code.

- reuse_unverified:

  Logical. `TRUE` reuses results in `results_dir` that carry no record
  of the parameters they were produced with (written before 0.5.5), with
  a warning; results whose record differs from the call are never
  reused. Defaults to `FALSE`.

## Value

Invisibly, the path of the dated maximum-likelihood chronogram written
into `treePL_out`. The failed subsamples of the cross-validation per
smoothing value (`cv_failures`) are returned by
[`run_treePL_cv()`](https://beeamerino.github.io/PhyloCactus/reference/run_treePL_cv.md),
not by this function, which repeats only their warning when the
maximum-likelihood stage is read from disk.

## References

Sanderson, M. J. (2002). Estimating absolute rates of molecular
evolution and divergence times: a penalized likelihood approach.
*Molecular Biology and Evolution*, 19(1), 101-109.
[doi:10.1093/oxfordjournals.molbev.a003974](https://doi.org/10.1093/oxfordjournals.molbev.a003974)

Smith, S. A., & O’Meara, B. C. (2012). treePL: divergence time
estimation using penalized likelihood for large phylogenies.
*Bioinformatics*, 28(20), 2689-2690.
[doi:10.1093/bioinformatics/bts492](https://doi.org/10.1093/bioinformatics/bts492)

Maurin, K. J. (2020). An empirical guide for producing a dated phylogeny
with treePL in a maximum likelihood framework. *arXiv preprint
arXiv:2008.07054*.
[doi:10.48550/arXiv.2008.07054](https://doi.org/10.48550/arXiv.2008.07054)

## Examples

``` r
if (FALSE) { # \dontrun{
automate_treePL(
  cfg_file = "calibrations.cfg",
  ml_tree_file = "bestTree.tree",
  bs_trees_file = "temporal_bootstraps.tree",
  results_dir = "auto_results",
  treePL_out = "8_Dating",
  num_bs = 100
)
} # }
```
