#' Rescale Branch Lengths of a Phylogenetic Tree
#'
#' Multiplies all edge lengths of a `phylo` tree object by a constant scaling factor.
#'
#' The factor does not change which branches `treePL` clamps. `treePL` refuses to let a branch
#' carry less than one expected substitution and rewrites any shorter branch to `1/numsites`,
#' so the clamp acts on the substitution count, not on the raw length: the same branches are
#' clamped at factor 100 and at factor 1, once `numsites` is divided by the same factor as
#' `automate_treePL()` does. treePL lists each clamped branch in its log ("tiny branch length at
#' ... setting to"); a clamped branch receives a small nonzero duration in the chronogram. What the factor does
#' change is the scale of the rate parameters and therefore the numerical conditioning of the
#' optimization.
#'
#' @param tree An object of class `phylo` representing a phylogenetic tree.
#' @param factor Numeric multiplier applied to all edge lengths. Defaults to `100`.
#' @return A rescaled `phylo` object with updated edge lengths.
#' @examples
#' \dontrun{
#' library(ape)
#' tree <- rtree(10)
#' rescaled_tree <- rescale_tree(tree, factor = 100)
#' }
#' @export
rescale_tree <- function(tree, factor = 100){
  cat("Rescaling all branches by factor:", factor, "\n")
  tree$edge.length <- tree$edge.length * factor
  return(tree)
}

#' @noRd
.validate_treepl_output <- function(tree_file, label, tol = 1e-6) {
  if (!file.exists(tree_file) || file.info(tree_file)$size == 0) {
    stop("treePL output for '", label, "' is missing or empty at: ", tree_file,
         ". The treePL run likely failed silently; check the corresponding ",
         "final_", label, ".log for details.", call. = FALSE)
  }
  tr <- tryCatch(ape::read.tree(tree_file), error = function(e) NULL)
  if (is.null(tr) || !inherits(tr, "phylo")) {
    stop("treePL output for '", label, "' at ", tree_file,
         " could not be parsed as a valid Newick tree.", call. = FALSE)
  }
  if (!ape::is.ultrametric(tr, tol = tol)) {
    stop("treePL output for '", label, "' at ", tree_file,
         " is not ultrametric (tolerance ", tol, "). The penalized-likelihood ",
         "dating run likely failed to converge; do not treat this chronogram as valid.",
         call. = FALSE)
  }
  invisible(tr)
}

#' Root a Tree on a Clade of Terminals, Tolerating a Basal Polytomy
#'
#' Roots a tree that arrives unrooted. The trees of the reference run did not: `RAxML-NG`, called with
#' `--outgroup`, wrote them rooted at the midpoint of the outgroup stem, and [automate_treePL()] dates a
#' rooted tree with its own root. This function is what [automate_treePL()] uses for a tree written
#' without `--outgroup`, or by another program.
#'
#' `ape::root()` decides monophyly against the tree's *current* root. `RAxML-NG` without `--outgroup`
#' writes unrooted Newick with a basal trifurcation, and the terminals of the rooting clade routinely fall on more
#' than one branch of that trifurcation, so `ape::root()` does not see them as a clade and does not
#' place the root where it was asked to. For example, `{outgroup | ingroup}` is a valid bipartition
#' of the unrooted topology, yet several outgroup terminals may sit outside the largest basal branch.
#'
#' Rooting first on an ingroup terminal moves the current root into the ingroup, which makes the
#' outgroup a clade in the rooted sense whenever `{outgroup | ingroup}` is a bipartition of the
#' unrooted topology. The second call then places the root on the intended stem edge.
#'
#' The first step is unconditional. `ape::is.monophyletic()` cannot guard it, because on an
#' unrooted tree it answers in the bipartition sense and reports the terminals as monophyletic
#' while `ape::root()`, which looks for them as a clade of the tree as currently rooted, does not
#' find them; `ape::root()` then falls back to their MRCA, which is the existing root, and the call
#' silently does nothing. That silent no-op is the failure this function exists to remove.
#'
#' The outgroup stem is split at its midpoint (from 0.5.6). `ape::root(resolve.root = TRUE)`
#' places the new root at the outgroup end of the stem: the outgroup side gets length 0 and the
#' ingroup side the whole stem, so a penalized-likelihood dating of the result places the outgroup
#' crown at the age of the root (on a simulated 30-tip tree with a true root of 50 and an outgroup
#' crown of 20, `treePL` returned a root of 71.5 and an outgroup crown of 70.9). Both edges at the
#' root of the returned tree have half the length of the stem, the convention of the trees `RAxML-NG`
#' writes rooted. A position other than the midpoint is set by editing those two edge lengths.
#'
#' A tree already rooted on the outgroup, whose root separates exactly the rooting terminals present
#' from all the others, is returned unchanged, with the lengths of its two root edges as they are
#' (from 0.5.7). The trees `RAxML-NG` writes with `--outgroup` arrive this way, so the split applies
#' only to a root this function places.
#'
#' The search cannot place the root. Under time-reversible substitution models the likelihood is
#' identical for every rooting of the same unrooted topology (Felsenstein 1981), so the data carry no
#' information about its position: `--outgroup` of `RAxML-NG` and this function both apply an outgroup
#' decision to a topology the search has already chosen.
#'
#' @param phy An object of class `phylo`.
#' @param outgroup Character vector of rooting terminals, typically from
#'   `resolve_rooting_outgroup()`.
#' @return The rooted `phylo`, with the outgroup stem split equally between the two edges at the
#'   root, or `phy` unchanged when it is already rooted on the outgroup. Errors, via `ape::root()`, when the terminals are not a clade of the unrooted topology.
#' @examples
#' tr <- ape::read.tree(text = "((A:1,B:1):1,Portulaca_fulgens:1,Portulaca_oleracea:1);")
#' rooted <- root_on_clade(tr, c("Portulaca_fulgens", "Portulaca_oleracea"))
#' ape::is.monophyletic(rooted, c("Portulaca_fulgens", "Portulaca_oleracea"))
#' @export
root_on_clade <- function(phy, outgroup) {
  outgroup <- intersect(outgroup, phy$tip.label)
  if (length(outgroup) == 0L) {
    stop("None of the rooting terminals are present in the tree.", call. = FALSE)
  }
  # A tree already rooted on these terminals keeps its root and its root edge lengths (0.5.7).
  if (.rooted_on(phy, outgroup)) return(phy)
  if (length(outgroup) == 1L) {
    return(.split_root_stem(ape::root(phy, outgroup = outgroup, resolve.root = TRUE)))
  }

  # Unconditional, and deliberately so. `ape::is.monophyletic()` cannot guard this step: on an
  # unrooted tree it answers in the bipartition sense and reports the terminals as monophyletic
  # while `ape::root()`, which looks for them as a clade of the tree as currently rooted, does not
  # find them. Guarding on it therefore skips the step and lets `ape::root()` fall back to their
  # MRCA, which is the existing root, so the call silently does nothing.
  ingroup <- setdiff(phy$tip.label, outgroup)
  if (length(ingroup) > 0L) {
    phy <- ape::root(phy, outgroup = ingroup[[1]], resolve.root = TRUE)
  }

  # A set that is still not a clade here is not one in the unrooted topology either. `ape::root()`
  # errors in that case with a clear message, and letting it propagate is better than inventing a
  # fallback root placement that no calibration could rely on.
  .split_root_stem(ape::root(phy, outgroup = outgroup, resolve.root = TRUE))
}

#' Whether the root of a tree separates exactly the given terminals from the others
#' @noRd
.rooted_on <- function(phy, tips) {
  if (!ape::is.rooted(phy)) return(FALSE)
  root <- ape::Ntip(phy) + 1L
  kids <- phy$edge[phy$edge[, 1] == root, 2]
  if (length(kids) != 2L) return(FALSE)
  sides <- lapply(kids, function(k) {
    if (k <= ape::Ntip(phy)) phy$tip.label[k] else ape::extract.clade(phy, k)$tip.label
  })
  any(vapply(sides, function(s) setequal(s, tips), logical(1)))
}

#' Split the stem at the root of a tree rooted by ape::root(resolve.root = TRUE)
#'
#' Gives each of the two edges at the root half of their summed length (P1-02, 0.5.6). A tree without
#' edge lengths, or whose root is not bifurcating, is returned unchanged.
#' @noRd
.split_root_stem <- function(phy) {
  if (is.null(phy$edge.length)) return(phy)
  root_edges <- which(phy$edge[, 1] == ape::Ntip(phy) + 1L)
  if (length(root_edges) != 2L) return(phy)
  phy$edge.length[root_edges] <- sum(phy$edge.length[root_edges]) / 2
  phy
}

#' Abort When a Tree Handed to treePL Is Not Rooted
#'
#' `treePL` requires a rooted tree. Given an unrooted one it does not refuse the input, it fails
#' during optimization with a message that does not name the cause. Parsing the file and checking
#' rootedness first turns that into an actionable error.
#'
#' @param treefile Character. Path to a Newick tree file.
#' @param label Character. Run label used in the error message.
#' @return Invisible `TRUE` when the tree is rooted.
#' @noRd
.assert_rooted_treefile <- function(treefile, label) {
  if (!file.exists(treefile)) {
    stop("Tree file for '", label, "' does not exist: ", treefile, call. = FALSE)
  }
  tr <- tryCatch(ape::read.tree(treefile), error = function(e) NULL)
  if (is.null(tr)) {
    stop("Tree file for '", label, "' could not be parsed as Newick: ", treefile, call. = FALSE)
  }
  if (!ape::is.rooted(tr)) {
    stop("Tree file for '", label, "' is unrooted: ", treefile,
         ". treePL strictly requires a rooted tree. Root it on the outgroup clade first, for ",
         "example with root_on_clade(tree, resolve_rooting_outgroup(tree$tip.label)), or use ",
         "automate_treePL(), which roots its inputs itself.",
         call. = FALSE)
  }
  invisible(TRUE)
}

#' Extract the Tree Path Declared in a treePL Configuration File
#'
#' @param cfg_file Character. Path to a `treePL` configuration file.
#' @return Character path declared on the `treefile` line, or `NA_character_` when absent.
#' @noRd
.treefile_from_cfg <- function(cfg_file) {
  if (!file.exists(cfg_file)) return(NA_character_)
  lines <- readLines(cfg_file, warn = FALSE)
  hit <- grep("^\\s*treefile\\s*=", lines, value = TRUE)
  if (length(hit) == 0L) return(NA_character_)
  trimws(sub("^\\s*treefile\\s*=\\s*", "", hit[[1]]))
}


#' Run treePL Executable Directly
#'
#' Executes the `treePL` binary directly to estimate divergence times from a prepared configuration file.
#'
#' @param cfg_file Character. Path to `treePL` configuration file.
#' @param label Character. Descriptive run label identifier.
#' @param cwd Character. Optional working directory context. Defaults to `NULL`.
#' @param treepl_bin Character. Name or path of the `treePL` binary. Defaults to `"treePL"`, which
#'   is what this function used to run with the name written into the code: a run on a machine
#'   where the binary is not on the path failed with exit status 127 even when the caller had been
#'   given another path.
#' @details
#' The tree path is read from the `treefile` line of `cfg_file` and checked for rootedness before
#' the binary is invoked, because `treePL` fails opaquely on an unrooted tree. When the
#' configuration declares no `treefile`, or the declared path cannot be resolved, the check is
#' skipped with a warning and the run continues.
#' @return Invisible NULL upon system command execution.
#' @references
#' Smith, S. A., & O’Meara, B. C. (2012). treePL: divergence time estimation using penalized likelihood
#' for large phylogenies. *Bioinformatics*, 28(20), 2689-2690. \doi{10.1093/bioinformatics/bts492}
#' @examples
#' # Needs the external program and the files of a run
#' \dontrun{
#' run_treePL_direct("configure_smooth_ML_tree", label = "ML_tree", cwd = "8_Dating/ML_tree")
#' }
#' @export
run_treePL_direct <- function(cfg_file, label, cwd = NULL, treepl_bin = "treePL"){
  if (!is.null(cwd)) {
    oldwd <- getwd()
    on.exit(setwd(oldwd), add = TRUE)
    setwd(cwd)
  }

  # Resolved after the setwd() above, so a relative `treefile` in the configuration is interpreted
  # in the same directory treePL will interpret it.
  declared_tree <- .treefile_from_cfg(cfg_file)
  if (is.na(declared_tree) || !file.exists(declared_tree)) {
    warning("Could not resolve the `treefile` declared in '", cfg_file,
            "'; the rooting check was skipped. treePL requires a rooted tree.", call. = FALSE)
  } else {
    .assert_rooted_treefile(declared_tree, label)
  }

  # Captured to a file rather than streamed. Two reasons: the log is what
  # .verify_treepl_smoothing() reads to confirm treePL used the smoothing it was given, and a
  # 1000-taxon run emits one "tiny branch length" line per clamped branch, which buries every
  # other message in the console.
  log_file <- paste0("treepl_run_", label, ".log")
  cat(Sys.time(), "- Running treePL (direct) for:", label, "\n")
  status <- system2(treepl_bin, args = shQuote(cfg_file), stdout = log_file, stderr = log_file)
  if (!identical(as.integer(status), 0L)) {
    stop("treePL direct execution failed for '", label, "' with exit status ", status,
         ". See '", file.path(getwd(), log_file), "'.", call. = FALSE)
  }
  .verify_treepl_smoothing(log_file, cfg_file, label)
  .check_treepl_convergence(log_file, label)
  cat(Sys.time(), "- Finished:", label, "\n\n")
}

#' Report a treePL run whose gradient optimization never moved
#'
#' `treePL` optimizes in two phases: simulated annealing, then gradient descent (L-BFGS through
#' NLopt) from the point annealing reached. Both phases print their objective to the log, as
#' `exit siman:` and `after opt calc2:`. When the second equals the first to every printed digit,
#' the gradient phase improved nothing: what the program writes out is the annealing endpoint, not
#' an optimized penalized-likelihood solution. The exit status is still 0 and the chronogram is
#' still ultrametric, so nothing else in this package notices.
#'
#' Measured across twenty-one runs of the same tree at seven smoothing values. The
#' two runs whose ages were coherent improved by 0.90% and 0.71%; the five that returned absurd
#' ages improved by 0.0000%, 0.0000%, 0.0000%, 0.0000% and 0.0034%. One of those put `ACP_root` at
#' 188.13 Ma, older than the crown of Caryophyllales, and another moved `Opuntioideae_mrca` from
#' its lower bound to its upper bound while every other smoothing value left it on the lower one.
#' NLopt's own return codes did not separate the two groups; this quantity did, without overlap.
#'
#' That is a correlation over twenty-one runs on one dataset, not a proof, so this warns rather
#' than stops: annealing could in principle land on the optimum and leave the gradient phase with
#' nothing to do. Treat the warning as a reason to inspect the chronogram, and to distrust any node
#' whose age changes non-monotonically with smoothing.
#'
#' @param log_file Path to the captured treePL output.
#' @param label Run label, for the message.
#' @param min_improvement Numeric. Relative improvement below which the run is reported. The two
#'   groups are separated by more than two orders of magnitude: the incoherent runs improved by 0,
#'   0, 0, 0 and 3.4e-5, the coherent ones by 7.1e-3 and 9.0e-3. The default of 1e-4 sits three
#'   times above the largest improvement measured in an incoherent run and seventy times below the
#'   smallest measured in a coherent one.
#'
#'   Note that on a very small tree the objective is small enough that the printed digits, rather
#'   than the optimizer, set the floor on a measurable improvement, and annealing can legitimately
#'   land where the gradient phase has nothing to add. The package's own fixture trees trigger this
#'   warning for that reason. It is informative on trees of the size this pipeline is built for.
#' @return Invisibly the relative improvement, or `NA` when the log does not carry both numbers.
#' @keywords internal
#' @noRd
.check_treepl_convergence <- function(log_file, label, min_improvement = 1e-4) {
  if (!file.exists(log_file)) return(invisible(NA_real_))
  lg <- readLines(log_file, warn = FALSE)

  # treePL gives up on its own after ten attempts at a feasible starting point, and writes no tree.
  # Reported here because the message is buried in a log that a large run fills with other output.
  if (any(grepl("Failed setting feasible start rates/dates", lg, fixed = TRUE))) {
    stop("treePL could not find feasible starting rates and dates for '", label,
         "' and aborted without writing a chronogram. This is what it does when the configuration ",
         "carries no usable calibration, or when the calibrations it carries cannot all be ",
         "satisfied at once. See '", file.path(getwd(), log_file), "'.", call. = FALSE)
  }

  num <- function(pat) {
    hit <- grep(pat, lg, value = TRUE)
    if (length(hit) == 0L) return(NA_real_)
    suppressWarnings(as.numeric(sub(".*:\\s*", "", hit[length(hit)])))
  }
  siman <- num("^\\s*exit siman\\s*:")
  final <- num("^\\s*after opt calc2\\s*:")
  if (is.na(final)) final <- num("^\\s*after opt calc1\\s*:")
  if (is.na(siman) || is.na(final) || siman <= 0) return(invisible(NA_real_))

  improvement <- (siman - final) / siman
  if (improvement < min_improvement) {
    warning("treePL run '", label, "' left its gradient optimisation with nothing to do: the ",
            "objective went from ", format(siman), " after simulated annealing to ",
            format(final), " after optimisation, a relative change of ",
            format(improvement, digits = 3), ". Runs with this signature have returned node ages ",
            "that are not penalized-likelihood estimates but wherever annealing happened to stop. ",
            "Do not report ages from this chronogram without checking them against a run at a ",
            "different smoothing value: see report_smoothing_sensitivity(). Log: '",
            file.path(getwd(), log_file), "'.", call. = FALSE)
  }
  invisible(improvement)
}

#' Confirm that treePL used the smoothing value it was given
#'
#' treePL's configuration keyword is `smooth`. A line reading `smoothing = X` is not recognized,
#' is discarded without any message, and the run proceeds on the built-in default of 10.
#'
#' treePL's log prints the smoothing it actually uses. This compares that number against the
#' configuration and stops when they differ.
#'
#' @param log_file Path to the captured treePL output.
#' @param cfg_file Path to the configuration handed to treePL.
#' @param label Run label, for the message.
#' @return Invisibly `TRUE` when the two agree, or `NA` when either could not be read.
#' @keywords internal
#' @noRd
.verify_treepl_smoothing <- function(log_file, cfg_file, label) {
  if (!file.exists(log_file) || !file.exists(cfg_file)) return(invisible(NA))

  cfg <- readLines(cfg_file, warn = FALSE)
  # Anchored so that `smoothing =`, the old wrong keyword, is not read as a request.
  req <- grep("^\\s*smooth\\s*=", cfg, value = TRUE)
  if (length(req) == 0L) return(invisible(NA))
  requested <- suppressWarnings(as.numeric(sub(".*=\\s*", "", req[length(req)])))

  used_line <- grep("^\\s*smoothing\\s*:", readLines(log_file, warn = FALSE), value = TRUE)
  if (length(used_line) == 0L) return(invisible(NA))
  used <- suppressWarnings(as.numeric(sub(".*:\\s*", "", used_line[length(used_line)])))

  if (is.na(requested) || is.na(used)) return(invisible(NA))
  if (!isTRUE(all.equal(requested, used, tolerance = 1e-6))) {
    stop("treePL ran '", label, "' at smoothing ", used, " but the configuration asked for ",
         requested, ". The keyword treePL reads is `smooth`; a line it does not recognise is ",
         "discarded in silence and the run falls back to the default. Check the `smooth = ` line ",
         "in '", cfg_file, "'. Dates produced under a smoothing nobody selected cannot be ",
         "reported.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Automate treePL Divergence Time Estimation Pipeline Across Bootstrap Cohorts
#'
#' Automates cross-validation parameter optimization, rate smoothing selection, and chronogram estimation
#' across temporal bootstrap replicates using `treePL` (Sanderson, 2002; Smith & O'Meara, 2012).
#' Dating the bootstrap trees, which share the maximum-likelihood topology, gives confidence intervals on node
#' ages that reflect branch-length uncertainty. Every treePL output (maximum-likelihood chronogram and each bootstrap chronogram) is validated
#' after execution: the resulting tree must exist, be non-empty, parse as a valid Newick topology, and be ultrametric.
#' A run that fails silently (e.g., because the underlying `treePL` binary did not converge) is therefore reported as an
#' explicit error. The rate-smoothing parameter is selected once, by cross-validation on the maximum-likelihood tree,
#' and reused for all bootstrap replicates, as in the protocol of Maurin (2020); cross-validating each replicate would
#' multiply the run time by the number of replicates. The confidence intervals therefore do not include uncertainty
#' in the smoothing value.
#'
#' @param cfg_file Character. Path to primary `treePL` configuration file specifying calibration bounds and parameters.
#' @param treepl_bin Character. Name or path of the `treePL` binary, handed down to both stages,
#'   the cross-validation and the dating of the bootstrap replicates. Defaults to `"treePL"`, which
#'   is the name both stages used to run with written into the code.
#' @param wrapper_sh Ignored, with a warning. Priming, cross-validation and dating of the
#'   maximum-likelihood tree run through [run_treePL_cv()], which implements the protocol of
#'   Maurin (2020) in R.
#' @param n_prime Integer. Priming repeats on the maximum-likelihood tree. See [run_treePL_cv()].
#' @param prime_rule `"lowest"` (Maurin 2020) or `"modal"`. See [run_treePL_cv()].
#' @param cv_method `"randomcv"`, recommended by Maurin (2020) as faster and more stable, or `"cv"`
#'   for leave-one-out.
#' @param cvstart,cvstop Ends of the cross-validation smoothing grid, 1e+03 and 1e-14 by default.
#'   See [run_treePL_cv()] for how the shape of the resulting curve is classified and reported,
#'   and for the warning on failed random subsamples, which is repeated here when the
#'   maximum-likelihood stage is read from disk.
#' @param ml_tree_file Character. Path to input maximum-likelihood reference tree file.
#' @param bs_trees_file Character. Path to input temporal bootstrap trees file.
#' @param results_dir Character. Directory path to save intermediate optimization results. Results
#'   already in it are reused only when they were produced with the same inputs and parameters:
#'   each stage writes its seed, `rescale_factor`, scaled `numsites`, the md5 of `cfg_file` and of the
#'   rescaled maximum-likelihood tree, the priming and cross-validation settings and, for the
#'   replicates, the md5 of `bs_trees_file`, the number of replicates, the smoothing and the
#'   optimization lines, to `ML_tree/run_parameters_ML_tree.csv` and
#'   `BS_tree/run_parameters_BS_tree.csv`. A call whose values differ, or a folder with results and
#'   no such table (written before 0.5.5), stops, unless `reuse_unverified = TRUE`. Only the folders
#'   `BS_1` to `BS_<num_bs>` of the call are dated and collected.
#' @param reuse_unverified Logical. `TRUE` reuses results in `results_dir` that carry no record of
#'   the parameters they were produced with (written before 0.5.5), with a warning; results whose
#'   record differs from the call are never reused. Defaults to `FALSE`.
#' @param treePL_out Character. Destination directory path for final output chronograms.
#' @param num_bs Integer or NULL. Maximum number of temporal bootstrap trees to evaluate. If `NULL`, processes all available trees.
#' @param numsites Integer or NULL. Alignment length, in sites, of the supermatrix actually analyzed. If `NULL`, the `numsites` line already present in `cfg_file` is used. This must be the length of the matrix `RAxML-NG` analyzed (typically the `*.raxml.reduced.phy` produced by `preprocess_partitions()`), not a rounded figure: `treePL` uses it to convert branch lengths into expected substitution counts, so an incorrect value biases the rate smoothing. Declare the true alignment length here; the division by `rescale_factor` is applied internally.
#' @param rescale_factor Numeric. Multiplier applied to every branch length before dating, and the divisor applied to `numsites` in the configurations written for `treePL`. Defaults to `100`.
#'
#'   **Why the two are one argument.** `treePL` reads a branch as `edge.length * numsites` expected substitutions. Branch lengths are rescaled because a substantial fraction of a low-divergence plastid supermatrix falls below the internal minimum `treePL` imposes on a branch, and those branches would otherwise be clamped to a common value, erasing the rate signal across them. Rescaling without dividing `numsites` by the same factor leaves `treePL` reading a matrix it believes to be `rescale_factor` times more informative than it is. The likelihood term grows with the substitution counts while the roughness penalty does not, so the effective smoothing becomes weaker than the nominal value by that factor, rates vary almost freely between branches, and node ages stop being determined by the data and start being determined by the edges of the region the calibrations leave feasible. The symptom is a chronogram whose calibrated nodes sit exactly on their bounds. Coupling the two here makes the pair impossible to separate by accident.
#' @param outgroup Character vector of terminals used to root the maximum-likelihood tree and every bootstrap replicate before penalized-likelihood dating, or `NULL`. Defaults to `NULL`, in which case the set is derived from the maximum-likelihood tree with `resolve_rooting_outgroup()`. Adapt `outgroup` or specify `resolve_rooting_outgroup(pattern = ...)` to the outgroup lineage sampled in your dataset (for example `"^(Talinum|Talinella)_"` when Talinaceae roots the tree). No fixed default is offered because a clade-level rooting set depends on what the supermatrix sampled and cannot be a package constant.
#'
#'   **Which trees this roots.** A tree that arrives rooted is dated with its own root, and a message says that `outgroup` is not applied to it. The wrappers of `RAxML-NG` in this package pass their own `outgroup` to `--outgroup`, and `RAxML-NG` then writes the maximum-likelihood tree and every replicate rooted at the midpoint of the outgroup stem; so were the trees of the reference run written, and this argument was not applied to them. It roots the trees that arrive unrooted (written without `--outgroup`, or by another program), through `root_on_clade()`.
#'
#'   **Why a clade and not a terminal.** The root is an outgroup decision placed on a chosen edge of a topology the search has already chosen. Naming a single terminal of a sampled outgroup clade places the root *inside* that clade, leaving it paraphyletic in the final tree and collapsing its crown node onto the root. Any calibration addressed by the MRCA of that clade then lands on the root instead of on the node it was written for. Supplying the whole clade places the root on its stem edge, which is the intended edge. Rooting is performed by `root_on_clade()`, which also handles the basal polytomy of an unrooted `RAxML-NG` tree and places the root at the midpoint of the outgroup stem: each edge at the root gets half of the stem, as in the trees `RAxML-NG` writes with `--outgroup`. Up to 0.5.5 the outgroup side got length 0, and `treePL` then dated the outgroup crown at the age of the root, the collapse that rooting on a clade is meant to avoid.
#'
#'   Unrooted bootstrap replicates are rooted with the intersection of this set and each replicate's tip labels, so a replicate missing some terminals is still rooted; only a replicate missing all of them is an error.
#'
#'   **Topological assumption.** Placing the root on the outgroup lineage (Talinaceae or Portulacaceae) establishes the basal split for dating. In the reference dataset, Talinaceae roots the tree, placing the root on the stem of the ACP clade (Anacampserotaceae, Cactaceae, Portulacaceae) and allowing maximum-likelihood inference to test alternative topological resolutions among the three core families (Ramirez-Barahona et al., 2020; Zuntini et al., 2024). State this assumption in Methods, and treat the root age as conditional on it.
#' @param seed Integer or NULL. Seed for every stochastic step of the run: R's choice of which
#'   bootstrap replicates to date, and `treePL`'s own `seed` keyword, which is written into the
#'   maximum-likelihood configuration and, offset by the replicate index, into each replicate's.
#'   `treePL` seeds itself from the clock when the keyword is absent. A fixed `seed` reproduces the
#'   run when cross-validation uses one thread, which is the default of `cv_nthreads`. Defaults to
#'   `NULL`, which draws one and reports it; record the reported value, as it is required to
#'   reproduce the run. The random state of the session is restored on exit.
#' @param cv_nthreads Integer. Number of threads for the cross-validation stage. Defaults to `1L`,
#'   which makes the cross-validation curve reproducible for a given `seed`. See [run_treePL_cv()].
#' @param cv_outlier_factor One number above 1, or `NULL`. Random subsamples of the cross-validation that fail, or
#'   add more than this many times the median chi-square increment at a smoothing value of 0.1 or
#'   below, are left out of the selection of the smoothing. Defaults to `5`; `NULL` selects on every
#'   subsample. See the section on anomalous subsamples of [run_treePL_cv()].
#' @param notify Logical. Send an email when the run ends, whether it finished or failed. The
#'   message carries the status, the start and end times, the elapsed time, the host and the paths
#'   of the outputs. Intended for this step in particular, which runs on a local machine for hours
#'   and has no scheduler to mail on its behalf. A notification that cannot be sent is reported and
#'   ignored: it never fails the run. See [send_run_notification()] for what has to be configured.
#'   Defaults to `FALSE`.
#' @param notify_to,notify_credentials Passed to [send_run_notification()] as `to` and
#'   `credentials`. Both default to `NULL`, which reads the `MY_EMAIL` and `PHYLOCACTUS_SMTP_CREDS`
#'   environment variables.
#' @return Invisibly, the path of the dated maximum-likelihood chronogram written into
#'   `treePL_out`. The failed subsamples of the cross-validation per smoothing value (`cv_failures`)
#'   are returned by [run_treePL_cv()], not by this function, which repeats only their warning when
#'   the maximum-likelihood stage is read from disk.
#' @references
#' Sanderson, M. J. (2002). Estimating absolute rates of molecular evolution and divergence times:
#' a penalized likelihood approach. *Molecular Biology and Evolution*, 19(1), 101-109. \doi{10.1093/oxfordjournals.molbev.a003974}
#'
#' Smith, S. A., & O’Meara, B. C. (2012). treePL: divergence time estimation using penalized likelihood
#' for large phylogenies. *Bioinformatics*, 28(20), 2689-2690. \doi{10.1093/bioinformatics/bts492}
#'
#' Maurin, K. J. (2020). An empirical guide for producing a dated phylogeny with treePL in a maximum likelihood framework.
#' *arXiv preprint arXiv:2008.07054*. \doi{10.48550/arXiv.2008.07054}
#' @examples
#' \dontrun{
#' automate_treePL(
#'   cfg_file = "calibrations.cfg",
#'   ml_tree_file = "bestTree.tree",
#'   bs_trees_file = "temporal_bootstraps.tree",
#'   results_dir = "auto_results",
#'   treePL_out = "8_Dating",
#'   num_bs = 100
#' )
#' }
#' @export
automate_treePL <- function(cfg_file, ml_tree_file, bs_trees_file, results_dir, treePL_out,
                            num_bs = NULL, numsites = NULL, outgroup = NULL, seed = NULL,
                            rescale_factor = 100, n_prime = 10L,
                            prime_rule = c("lowest", "modal"),
                            cv_method = c("randomcv", "cv"),
                            cvstart = 1e3, cvstop = 1e-14, cv_nthreads = 1L, cv_outlier_factor = 5,
                            wrapper_sh = NULL, notify = FALSE, notify_to = NULL, notify_credentials = NULL,
                            treepl_bin = "treePL", reuse_unverified = FALSE) {

  .check_cv_outlier_factor(cv_outlier_factor)

  # The work itself is unchanged and lives in .automate_treePL_run(). This wrapper exists only to
  # time the run and to report its outcome, and it is deliberately thin: a notification is a
  # convenience, and no part of it may alter what the dating does or what it returns.
  started <- Sys.time()

  call_run <- function() {
    .automate_treePL_run(
      cfg_file = cfg_file, ml_tree_file = ml_tree_file, bs_trees_file = bs_trees_file,
      results_dir = results_dir, treePL_out = treePL_out, num_bs = num_bs,
      numsites = numsites, outgroup = outgroup, seed = seed,
      rescale_factor = rescale_factor, n_prime = n_prime, prime_rule = prime_rule,
      cv_method = cv_method, cvstart = cvstart, cvstop = cvstop, cv_nthreads = cv_nthreads,
      cv_outlier_factor = cv_outlier_factor, wrapper_sh = wrapper_sh, treepl_bin = treepl_bin,
      reuse_unverified = reuse_unverified
    )
  }

  if (!isTRUE(notify)) return(call_run())

  result <- tryCatch(call_run(), error = function(e) e)

  if (inherits(result, "error")) {
    note <- .compose_run_notification(
      analysis = "treePL divergence time estimation",
      status = "failed",
      started = started,
      outputs = c("Dating output directory" = treePL_out),
      error_message = conditionMessage(result)
    )
    send_run_notification(note$subject, note$body,
                          to = notify_to, credentials = notify_credentials)
    # Re-raised as the original condition, so the caller sees the same error it would have seen
    # with notify = FALSE, with its class and its call intact.
    stop(result)
  }

  note <- .compose_run_notification(
    analysis = "treePL divergence time estimation",
    status = "finished",
    started = started,
    outputs = c("Best maximum-likelihood chronogram" = as.character(result),
                "Dating output directory" = treePL_out)
  )
  send_run_notification(note$subject, note$body,
                        to = notify_to, credentials = notify_credentials)

  invisible(result)
}

#' Run parameters of a treePL stage, written beside its results and checked before they are reused
#'
#' `.automate_treePL_run()` writes one `key,value` table per stage (`run_parameters_ML_tree.csv` in
#' `ML_tree/`, `run_parameters_BS_tree.csv` in `BS_tree/`). A later call on the same `results_dir`
#' reuses the results only when every value is the same; otherwise, or when results exist without
#' the table (runs of 0.5.4 and earlier), it stops and says which values differ.
#' @noRd
.write_treepl_signature <- function(path, signature) {
  utils::write.csv(data.frame(key = names(signature),
                              value = vapply(signature, function(v) paste(as.character(v), collapse = "; "), ""),
                              stringsAsFactors = FALSE),
                   path, row.names = FALSE)
  invisible(path)
}

#' @noRd
.check_treepl_signature <- function(path, signature, what, dir, reuse_unverified = FALSE) {
  if (!file.exists(path) && isTRUE(reuse_unverified)) {
    warning(dir, " holds ", what, " with no record of the parameters it was produced with (results ",
            "written before PhyloCactus 0.5.5); reused because reuse_unverified = TRUE.", call. = FALSE)
    return(invisible(FALSE))
  }
  if (!file.exists(path)) {
    stop(dir, " already holds ", what, ", but no record of the parameters it was produced with (",
         basename(path), "; results written before PhyloCactus 0.5.5). It cannot be told apart from ",
         "a run with other calibrations, seed or settings. Give a new `results_dir`, or remove ", dir,
         " to date again.", call. = FALSE)
  }
  old <- utils::read.csv(path, stringsAsFactors = FALSE, colClasses = "character")
  new <- vapply(signature, function(v) paste(as.character(v), collapse = "; "), "")
  old_v <- stats::setNames(old$value, old$key)[names(new)]
  differ <- names(new)[is.na(old_v) | old_v != new]
  if (length(differ)) {
    stop(dir, " already holds ", what, " produced with other parameters (",
         paste(sprintf("%s: %s, now %s", differ, old_v[differ], new[differ]), collapse = "; "),
         "). Give a new `results_dir`, or remove ", dir, " to date again.", call. = FALSE)
  }
  message("Reusing ", what, " in ", dir, ": same parameters as the run that produced them.")
  invisible(TRUE)
}


#' Body of automate_treePL(), unchanged
#'
#' Separated from the exported function so that the notification wrapper can time the run and catch
#' its failure without wrapping three hundred lines of dating logic in a new block.
#' @noRd
.automate_treePL_run <- function(cfg_file, ml_tree_file, bs_trees_file, results_dir, treePL_out,
                            num_bs = NULL, numsites = NULL, outgroup = NULL, seed = NULL,
                            rescale_factor = 100, n_prime = 10L,
                            prime_rule = c("lowest", "modal"),
                            cv_method = c("randomcv", "cv"),
                            cvstart = 1e3, cvstop = 1e-14, cv_nthreads = 1L, cv_outlier_factor = 5,
                            wrapper_sh = NULL, treepl_bin = "treePL", reuse_unverified = FALSE) {

  prime_rule <- match.arg(prime_rule)
  cv_method <- match.arg(cv_method)

  # Retired on 2026-09-02. The shell script it pointed at carried no licence and wrote a smoothing
  # keyword treePL does not read; run_treePL_cv() replaces it. Accepted and ignored rather than
  # removed, so that a script written against the old signature still runs and says why.
  if (!is.null(wrapper_sh)) {
    warning("`wrapper_sh` is retired and ignored: priming, cross-validation and dating now run ",
            "through run_treePL_cv() in R. Remove the argument. See ?run_treePL_cv.",
            call. = FALSE)
  }

  # Convert inputs to absolute paths so they survive setwd()
  cfg_file_abs <- normalizePath(cfg_file, mustWork = TRUE)

  ml_dir       <- file.path(results_dir, "ML_tree")
  bs_out_dir   <- file.path(results_dir, "BS_tree")
  
  dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(ml_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(bs_out_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(treePL_out, recursive = TRUE, showWarnings = FALSE)
  
  if (!is.numeric(rescale_factor) || length(rescale_factor) != 1L || is.na(rescale_factor) || rescale_factor <= 0) {
    stop("`rescale_factor` must be a single positive number.", call. = FALSE)
  }

  # STEP 0: Fix and rescale maximum-likelihood tree
  ml_tree <- ape::read.tree(ml_tree_file)

  # An already rooted maximum-likelihood tree is dated with its own root, and a rooting set given
  # by the user is then not applied to it; the user is told (closure review of 0.5.4, AP-20). The
  # set is still used to root the bootstrap replicates that come unrooted.
  if (ape::is.rooted(ml_tree) && !is.null(outgroup)) {
    message("The maximum-likelihood tree is already rooted and is dated with its own root; ",
            "`outgroup` is not applied to it, only to unrooted bootstrap replicates.")
  }

  # A clade-level rooting set cannot be a package constant: it depends on what the supermatrix
  # actually sampled. With `outgroup = NULL` it is derived from the tree itself.
  if (is.null(outgroup)) {
    outgroup <- resolve_rooting_outgroup(ml_tree$tip.label)
    message("Rooting terminals derived from the maximum-likelihood tree (", length(outgroup), "): ",
            paste(outgroup, collapse = ", "))
  }

  # `outgroup` is a vector, so membership must be reduced with all()/any() rather than used as a
  # condition directly. Every terminal must be present in the maximum-likelihood tree: a partial
  # rooting set here would place the root on a different edge than intended, silently.
  ml_missing <- setdiff(outgroup, ml_tree$tip.label)
  if (!ape::is.rooted(ml_tree)) {
    if (length(ml_missing) > 0L) {
      stop("Maximum-likelihood tree is unrooted and ", length(ml_missing),
           " rooting terminal(s) are absent from its tip labels: ",
           paste(ml_missing, collapse = ", "),
           ". treePL strictly requires a rooted tree.", call. = FALSE)
    }
    ml_tree <- root_on_clade(ml_tree, outgroup)
  }

  # Resolved after the rooting checks and before the rescaling. Later than the bootstrap stage
  # would allow, because the configuration handed to the maximum-likelihood run needs the scaled
  # value and that run comes first; but after the rooting validation, so that a tree treePL could
  # never date still reports the rooting failure rather than a missing numsites.
  if (is.null(numsites)) {
    declared <- grep("^\\s*numsites\\s*=", readLines(cfg_file_abs), value = TRUE)
    if (length(declared) == 0L) {
      stop("numsites not found in treePL config and not provided. ",
           "Specify the alignment length via the numsites argument.", call. = FALSE)
    }
    numsites <- as.numeric(trimws(sub("^\\s*numsites\\s*=\\s*", "", declared[[1]])))
  }
  numsites <- as.numeric(numsites)
  if (is.na(numsites) || numsites <= 0) {
    stop("`numsites` must be a positive number of alignment sites.", call. = FALSE)
  }

  # The product edge.length * numsites is what treePL reads as a substitution count, so scaling
  # the branches up and this value down by the same factor leaves that count unchanged while
  # keeping every branch above the internal minimum treePL applies to a branch length.
  numsites_scaled <- round(numsites / rescale_factor)
  if (numsites_scaled < 1) {
    stop("rescale_factor = ", rescale_factor, " leaves numsites at ", numsites / rescale_factor,
         ", below one site. Lower the factor.", call. = FALSE)
  }
  numsites_line <- paste0("numsites = ", numsites_scaled)
  message("Branch lengths rescaled by ", rescale_factor, "; numsites written to the treePL ",
          "configurations as ", numsites_scaled, " (declared alignment length ", numsites, ").")

  # Resolved here, before any configuration is written, because it belongs in all of them.
  #
  # treePL has its own `seed` keyword, and when it is absent the program seeds itself from the
  # clock. Both stages that consume randomness are affected: the cross-validation, which partitions
  # sites, and the simulated annealing that precedes every gradient optimisation. Two runs of the
  # same configuration therefore need not select the same smoothing value or return the same ages,
  # and a result nobody can reproduce cannot be checked by a reviewer or by its own author. Until
  # 2026-09-02 this argument seeded only R's sampling of which bootstrap replicates to date, and
  # the treePL runs themselves were left to the clock.
  if (is.null(seed)) {
    # Bounded well below the integer maximum so that the per-replicate offsets below stay inside it.
    seed <- sample.int(1e8L, 1L)
    message("No seed supplied; using ", seed, ". Record it: it is written into every treePL ",
            "configuration and is required to reproduce this run.")
  }
  seed <- as.integer(seed)
  if (is.na(seed) || seed <= 0) {
    stop("`seed` must be a single positive integer.", call. = FALSE)
  }
  seed_line <- paste0("seed = ", format(seed, scientific = FALSE))

  ml_tree <- rescale_tree(ml_tree, factor = rescale_factor)
  ml_tree_fixed_file <- file.path(ml_dir, "supportTree_raxml-ng_fixed.tree")
  ape::write.tree(ml_tree, ml_tree_fixed_file)
  ml_tree_fixed_file_abs <- normalizePath(ml_tree_fixed_file, mustWork = TRUE)
  
  # The user configuration keeps declaring the true alignment length, which is what belongs in a
  # file meant to document the analysis. The value treePL is actually given is written here, into
  # a copy, so the two can never drift apart and the correction stays visible on disk.
  cfg_ml_scaled <- file.path(ml_dir, "calibrations_scaled.cfg")
  cfg_lines_ml <- readLines(cfg_file_abs, warn = FALSE)
  has_numsites <- grepl("^\\s*numsites\\s*=", cfg_lines_ml)
  if (any(has_numsites)) {
    cfg_lines_ml[has_numsites] <- numsites_line
  } else {
    cfg_lines_ml <- c(numsites_line, cfg_lines_ml)
  }
  # A seed already in the user configuration is replaced, not duplicated: treePL reads the last
  # assignment, so leaving both would make the effective seed depend on line order.
  has_seed <- grepl("^\\s*seed\\s*=", cfg_lines_ml)
  if (any(has_seed)) {
    cfg_lines_ml[has_seed] <- seed_line
  } else {
    cfg_lines_ml <- c(seed_line, cfg_lines_ml)
  }
  writeLines(cfg_lines_ml, cfg_ml_scaled)
  cfg_ml_scaled_abs <- normalizePath(cfg_ml_scaled, mustWork = TRUE)

  # STEP 1: Prime, cross-validate and date the maximum-likelihood tree.
  #
  # Carried out by run_treePL_cv(), which implements the protocol of Maurin (2020) in R. Until
  # 2026-09-02 this called out to a vendored copy of an unlicensed shell script; see the notes in
  # R/treepl_cv.R for why that had to go and what the shell script got wrong.
  # A chronogram already in results_dir is reused only if it was produced with the same inputs and
  # parameters (closure review of 0.5.4, AP-03): until 0.5.4 its mere presence was enough, so a call
  # with other calibrations or another seed returned the old chronogram.
  ml_signature <- list(
    seed = format(seed, scientific = FALSE), rescale_factor = rescale_factor,
    numsites_scaled = numsites_scaled, cfg_file_md5 = unname(tools::md5sum(cfg_file_abs)),
    ml_tree_md5 = unname(tools::md5sum(ml_tree_fixed_file_abs)), n_prime = n_prime,
    prime_rule = prime_rule, cv_method = cv_method, cvstart = cvstart, cvstop = cvstop,
    cv_outlier_factor = if (is.null(cv_outlier_factor)) "NULL" else cv_outlier_factor
  )
  ml_signature_file <- file.path(ml_dir, "run_parameters_ML_tree.csv")
  ml_cached <- file.exists(file.path(ml_dir, "treepl_ML_tree.tre"))
  if (ml_cached) {
    .check_treepl_signature(ml_signature_file, ml_signature, "the maximum-likelihood chronogram", ml_dir,
                            reuse_unverified = reuse_unverified)
  }
  if (!ml_cached) {
    run_treePL_cv(cfg_file = cfg_ml_scaled_abs,
                  tree_file = ml_tree_fixed_file_abs,
                  label = "ML_tree",
                  n_prime = n_prime,
                  prime_rule = prime_rule,
                  cv_method = cv_method,
                  cvstart = cvstart,
                  cvstop = cvstop,
                  cv_nthreads = cv_nthreads,
                  cv_outlier_factor = cv_outlier_factor,
                  treepl_bin = treepl_bin,
                  work_dir = ml_dir)
    .write_treepl_signature(ml_signature_file, ml_signature)
  } else {
    cat("treePL results for the maximum-likelihood tree already exist! Skipping treePL run.\n")
  }

  # Still checked after the fact, because the branch above is skipped whenever the chronogram is
  # already on disk, including one produced by the shell script before 2026-09-02.
  .validate_treepl_output(file.path(ml_dir, "treepl_ML_tree.tre"), "ML_tree")

  # STEP 2/3: Extract optimization parameters and smoothing from maximum-likelihood tree
  cfg_smooth_file <- file.path(ml_dir, "configure_smooth_ML_tree")
  cfg_lines <- readLines(cfg_smooth_file)
  opt_pattern <- "^(opt|optad|optcvad|moredetail|moredetailad|moredetailcvad)\\b"
  opt_lines <- grep(opt_pattern, cfg_lines, value = TRUE)
  
  best_smoothing <- NULL
  # The wrapper has already calculated the best smoothing and appended it, as `smooth = X`.
  # `smoothing` is accepted here as well, because run directories produced before 2026-09-02
  # carry the old, wrong keyword and should still be readable. The anchored `=` keeps the two
  # patterns from matching each other.
  smoothing_line <- grep("^(smooth|smoothing) *=", cfg_lines, value = TRUE)
  if (length(smoothing_line) > 0) {
    best_smoothing <- as.numeric(sub(".*=\\s*", "", smoothing_line[length(smoothing_line)]))
  } else {
    # Fallback to manual extraction if smoothing line is missing
    cv_file <- file.path(ml_dir, "cv_ML_tree")
    if (file.exists(cv_file)) {
      cv_raw <- readLines(cv_file)
      smooth_raw <- regmatches(cv_raw, regexpr("\\([0-9.eE+-]+\\)", cv_raw))
      smoothing <- as.numeric(gsub("[()]", "", smooth_raw))
      chisq <- as.numeric(sub(".*\\)\\s+", "", cv_raw))
      cv_data <- data.frame(smoothing = smoothing, chisq = chisq)
      if (nrow(cv_data) > 0) {
        best_smoothing <- cv_data$smoothing[which.min(cv_data$chisq)]
      }
    }
  }
  
  if (is.null(best_smoothing)) {
    stop("Failed to extract optimal smoothing parameter from treePL output.", call. = FALSE)
  }
  cat("Best smoothing strategy chosen:", best_smoothing, "\n")

  # The shape of the cross-validation curve (interior minimum, edge of the grid or plateau) is
  # reported by run_treePL_cv() when it runs. When the maximum-likelihood stage is read from disk
  # instead, the same classification is repeated here on the stored curve.
  cv_file <- file.path(ml_dir, "cv_ML_tree")
  if (ml_cached && file.exists(cv_file)) {
    cv_sel <- tryCatch(.select_cv_smoothing(cv_file),
                       error = function(e) {
                         message("The cross-validation curve on disk could not be ",
                                 "classified: ", conditionMessage(e))
                         NULL
                       })
    # The failed subsamples are counted from the log on disk as run_treePL_cv() counts them.
    if (!is.null(cv_sel)) {
      .check_cv_subsamples(.read_cv_subsamples(file.path(ml_dir, "cv_ML_tree.log")),
                           cv_sel$table, best_smoothing, "ML_tree")
    }
  }
  
  # STEP 4: Prepare and rescale Bootstrap Trees (from concatenated)
  bs_all <- ape::read.tree(bs_trees_file)
  message(length(bs_all), " BS trees found in concatenated file\n")
  
  if (is.null(num_bs)) {
    num_bs_to_use <- length(bs_all)
  } else {
    num_bs_to_use <- min(num_bs, length(bs_all))
  }
  
  # Resolved above, before the maximum-likelihood configuration was written. Used here for R's own
  # choice of which replicates to date, and written into each replicate's configuration below so
  # that treePL's annealing is seeded too.
  # The session's generator is given back on exit (AP-20), as Module 14 does.
  restore_rng <- .bc_rng_state()
  on.exit(restore_rng(), add = TRUE)
  set.seed(seed)
  bs_subset <- sample(bs_all, num_bs_to_use)

  # Replicates already dated in BS_tree/ are reused only if they come from the same maximum-
  # likelihood stage, replicate file, number of replicates and dating parameters (AP-03).
  bs_signature <- c(ml_signature, list(
    bs_trees_md5 = unname(tools::md5sum(normalizePath(bs_trees_file, mustWork = TRUE))),
    num_bs = num_bs_to_use, smoothing = format(best_smoothing, scientific = FALSE),
    opt_lines = paste(opt_lines, collapse = "; ")
  ))
  bs_signature_file <- file.path(bs_out_dir, "run_parameters_BS_tree.csv")
  bs_labels <- paste0("BS_", seq_len(num_bs_to_use))
  bs_done <- list.files(bs_out_dir, pattern = "^treepl_BS_[0-9]+\\.tre$", recursive = TRUE)
  if (length(bs_done)) {
    .check_treepl_signature(bs_signature_file, bs_signature, "the dated bootstrap replicates", bs_out_dir,
                            reuse_unverified = reuse_unverified)
  } else {
    .write_treepl_signature(bs_signature_file, bs_signature)
  }
  
  # Detect local Performance-core count once (constant across all bootstrap replicates) for
  # consistency with the dynamic P-core thread allocation used elsewhere for RAxML-NG steps,
  # instead of a hardcoded thread count.
  treepl_threads <- tryCatch(.detect_pcores(), error = function(e) 8L)

  for(i in seq_along(bs_subset)){
    label <- paste0("BS_", i)
    
    bs_folder <- file.path(bs_out_dir, label)
    dir.create(bs_folder, recursive = TRUE, showWarnings = FALSE)
    
    # Skip processing if tree PL output already exists
    if (file.exists(file.path(bs_folder, paste0("treepl_", label, ".tre")))) {
      cat("Skipping BS tree preparation:", label, "- already completed\n")
      next
    }
    
    cat("Processing BS tree:", label, "\n")
    
    # Bootstrap replicates are resampled from the same alignment, so a replicate may legitimately
    # lack some rooting terminals. The intersection is used rather than the full set, and only an
    # empty intersection is fatal.
    if (!ape::is.rooted(bs_subset[[i]])) {
      bs_outgroup <- intersect(outgroup, bs_subset[[i]]$tip.label)
      if (length(bs_outgroup) == 0L) {
        stop("Bootstrap tree '", label, "' is unrooted and none of the ", length(outgroup),
             " rooting terminals are present in its tip labels. ",
             "treePL strictly requires a rooted tree.", call. = FALSE)
      }
      bs_subset[[i]] <- root_on_clade(bs_subset[[i]], bs_outgroup)
    }

    tree <- rescale_tree(bs_subset[[i]], factor = rescale_factor)
    tree_fixed_file <- file.path(bs_folder, paste0(label, "_fixed.tree"))
    ape::write.tree(tree, tree_fixed_file)
    tree_fixed_file_abs <- normalizePath(tree_fixed_file, mustWork = TRUE)
    
    bs_cfg_file <- file.path(bs_folder, paste0("cfg_", label, ".cfg"))
    cfg_content <- c(
      paste0("treefile = ", tree_fixed_file_abs),
      numsites_line,
      # Every replicate gets a seed derived from the run's, not the same one: identical seeds
      # across replicates would correlate their annealing, and no seed at all would leave each to
      # the clock and make the confidence interval unreproducible.
      paste0("seed = ", format((as.numeric(seed) + i) %% 2147483647, scientific = FALSE)),
      # Calibration lines may be indented, as numsites and seed may (AP-20).
      trimws(grep("^\\s*(mrca|min|max)\\s*=", readLines(cfg_file_abs), value = TRUE)),
      paste0("nthreads = ", treepl_threads),
      "thorough",
      opt_lines,
      # `smooth`, not `smoothing`: see the notes at the top of R/treepl_cv.R. Written without
      # scientific notation because a value such as 1e-04 is not what treePL's parser expects,
      # and a smoothing silently reset to the default is exactly the failure being closed here.
      paste0("smooth = ", format(best_smoothing, scientific = FALSE)),
      paste0("outfile = treepl_", label, ".tre")
    )
    writeLines(cfg_content, bs_cfg_file)
  }
  
  # STEP 5: Execute treePL for each bootstrap tree. Only the folders of this call, BS_1 to
  # BS_<num_bs>, are run and collected; folders of an earlier, larger call are left out (AP-03).
  bs_folders <- file.path(bs_out_dir, bs_labels)
  for(bs_folder in bs_folders){
    label <- basename(bs_folder)
    out_tree <- file.path(bs_folder, paste0("treepl_", label, ".tre"))
    if (file.exists(out_tree)) {
       # A file existing on disk is not sufficient evidence of a successful run
       # (a prior crashed/killed job can leave a truncated or non-ultrametric tree).
       .validate_treepl_output(out_tree, label)
       message("Skipping ", label, " execution - already exists and validated")
       next
    }

    bs_cfg <- list.files(bs_folder, pattern="^cfg_.*\\.cfg$", full.names = TRUE)
    if(length(bs_cfg) == 1){
      label <- basename(bs_folder)
      bs_cfg_abs <- normalizePath(bs_cfg, mustWork = TRUE)
      run_treePL_direct(bs_cfg_abs, label, cwd = bs_folder, treepl_bin = treepl_bin)
      .validate_treepl_output(out_tree, label)
      message("Bootstrap treePL completed and validated. Results in:", bs_folder, "\n")
    } else {
      message("Skipping", bs_folder, "- CFG missing\n")
    }
  }
  
  # STEP 6: Collect treePL outputs
  ml_results_dir <- file.path(results_dir, "ML_tree_treePL")
  bs_results_dir <- file.path(results_dir, "BS_tree_treePL")
  
  dir.create(ml_results_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(bs_results_dir, recursive = TRUE, showWarnings = FALSE)
  
  ml_treepl_file <- list.files(ml_dir, pattern = "^treepl_.*\\.tre$", full.names = TRUE)
  if(length(ml_treepl_file) == 1){
    file.copy(ml_treepl_file, ml_results_dir, overwrite = TRUE)
    message(Sys.time(), " - treePL chronogram for maximum-likelihood tree copied to: ", ml_results_dir)
  }
  
  for(bs_folder in bs_folders){
    bs_treepl <- list.files(bs_folder, pattern = "^treepl_.*\\.tre$", full.names = TRUE)
    if(length(bs_treepl) == 1){
      file.copy(bs_treepl, bs_results_dir, overwrite = TRUE)
      message(Sys.time(), " - bootstrap treePL tree copied: ", basename(bs_treepl))
    }
  }
  
  bs_treepl_files <- list.files(
    bs_out_dir,
    pattern = "^treepl_.*\\.tre$",
    recursive = TRUE,
    full.names = TRUE
  )
  # Same order as before 0.5.5 (that of list.files()), restricted to the replicates of this call.
  bs_treepl_files <- bs_treepl_files[basename(dirname(bs_treepl_files)) %in% bs_labels]
  
  out_bs_all <- file.path(treePL_out, "bsTree_treePL.tree")
  file.create(out_bs_all)
  
  for(f in bs_treepl_files){
    cat(readLines(f), file = out_bs_all, sep = "\n", append = TRUE)
  }
  
  ml_treepl_file <- file.path(ml_dir, "treepl_ML_tree.tre")
  final_ml_dated <- file.path(treePL_out, "BestTree_treePL.tree")
  if (file.exists(ml_treepl_file)) {
    file.copy(
      ml_treepl_file,
      final_ml_dated,
      overwrite = TRUE
    )
  }

  cat("\n====================================================\n")
  cat("  treePL Divergence Time Estimation Complete \U0001f335\n")
  cat("====================================================\n")
  cat("  Best ML chronogram:     ", final_ml_dated, "\n")
  cat("  Bootstrap chronograms:  ", out_bs_all, " (", length(bs_treepl_files), " trees)\n")
  cat("  Dating outputs dir:     ", treePL_out, "\n")
  cat("====================================================\n\n")

  return(invisible(final_ml_dated))
}



#' Resolve the Terminals a Calibration Row Addresses
#'
#' `treePL` locates a calibrated node by the MRCA of the terminals declared for it, so the taxon
#' set, not the row label, is what determines where a bound lands. `value` accepts a
#' semicolon-separated list of names, which the two stem calibrations require: a stem node is
#' shared by the families it subtends and cannot be addressed by a single family name.
#'
#' @param constraints Data frame of the taxonomic table (`cactus_constraints.csv`), carrying a
#'   `Specie_name` column and one column per rank used by the calibration table.
#' @param column Character. Name of the rank column the calibration row keys on.
#' @param value Character. One name, or several separated by `;`.
#' @param tip_labels Character vector of terminals present in the tree.
#' @return Character vector of terminals, intersected with `tip_labels`.
#' @examples
#' constraints <- data.frame(
#'   Specie_name = c("Opuntia_stricta", "Pereskia_aculeata", "Anacampseros_retusa"),
#'   Family = c("Cactaceae", "Cactaceae", "Anacampserotaceae")
#' )
#' calibration_tips(constraints, "Family", "Cactaceae;Anacampserotaceae",
#'                  constraints$Specie_name)
#' @export
calibration_tips <- function(constraints, column, value, tip_labels) {
  vals <- trimws(strsplit(as.character(value), ";")[[1]])
  tips_all <- unique(constraints[constraints[[column]] %in% vals, "Specie_name"])
  tips_all[tips_all %in% tip_labels]
}

#' Check That a Set of Calibration Bounds Is Internally Satisfiable
#'
#' Bounds are declared per node, but the nodes are nested, and an ultrametric tree forces every
#' ancestor to be older than every one of its descendants. Two bounds taken from analyses on
#' different timescales routinely violate that ordering, and `treePL` does not report the
#' violation: it returns a chronogram with the offending node pinned to a bound, which reads as an
#' estimate.
#'
#' \describe{
#'   \item{Infeasible pair}{The ancestor's maximum is at or below the descendant's minimum. No
#'     assignment of ages satisfies both. Reported as an error.}
#'   \item{Non-binding ancestor floor}{The ancestor's minimum is younger than the descendant's
#'     minimum, so the ancestor's own lower bound constrains nothing and the effective floor is
#'     inherited from the descendant. The signature of two sources on incompatible timescales,
#'     reported as a warning because the run is still valid.}
#' }
#'
#' A descendant maximum below the ancestor minimum is not flagged: it only states
#' that the descendant is necessarily younger, which is the normal condition for nested bounds.
#'
#' Two further conditions are checked because they silently reassign bounds without stopping the
#' run: a row resolving to fewer than two terminals, which the configuration builder drops without
#' reporting, and two rows resolving to the same node, which makes the later `min`/`max` pair
#' overwrite the earlier one.
#'
#' @param calibs Data frame read from `calibrations_bounds.csv`. Rows with `used_in_analysis` not
#'   `TRUE` are ignored.
#' @param tree A rooted `phylo` object, typically the output of `root_on_clade()`.
#' @param constraints Data frame of the taxonomic table (`cactus_constraints.csv`).
#' @param strict Logical. When `TRUE`, the default, an infeasible pair raises an error.
#' @return Invisibly, a data frame with one row per active calibration: resolved node, terminals
#'   matched, and whether the set is monophyletic in `tree`.
#' @examples
#' \dontrun{
#' calibs <- read.csv(system.file("extdata", "calibrations_bounds.csv", package = "PhyloCactus"))
#' constraints <- read.csv(system.file("extdata", "cactus_constraints.csv", package = "PhyloCactus"))
#' rooted <- root_on_clade(ml_tree, resolve_rooting_outgroup(ml_tree$tip.label))
#' check_calibration_consistency(calibs, rooted, constraints)
#' }
#' @export
check_calibration_consistency <- function(calibs, tree, constraints, strict = TRUE) {
  if (!inherits(tree, "phylo")) stop("`tree` must be a phylo object.", call. = FALSE)
  if (!ape::is.rooted(tree)) {
    stop("`tree` must be rooted. The ancestor and descendant relations this check relies on are ",
         "undefined on an unrooted topology.", call. = FALSE)
  }

  active <- calibs[.is_true_col(calibs$used_in_analysis), , drop = FALSE]
  if (nrow(active) == 0L) stop("No calibration row is marked used_in_analysis = TRUE.", call. = FALSE)

  dup <- unique(active$mrca[duplicated(active$mrca)])
  if (length(dup) > 0L) {
    stop("Duplicated labels among active calibrations: ", paste(dup, collapse = ", "),
         ". treePL keys its mrca/min/max triplets by label, so the later bounds would silently ",
         "overwrite the earlier ones.", call. = FALSE)
  }

  tip_labels <- tree$tip.label
  resolved <- data.frame(mrca = character(0), node = integer(0), n_tips = integer(0),
                         min = numeric(0), max = numeric(0), monophyletic = logical(0),
                         stringsAsFactors = FALSE)

  for (i in seq_len(nrow(active))) {
    row <- active[i, ]
    tips <- calibration_tips(constraints, row$column, row$value, tip_labels)
    if (length(tips) < 2L) {
      warning("Calibration '", row$mrca, "' resolves to ", length(tips),
              " terminal(s) and will be dropped from the treePL configuration without further ",
              "notice. Its bound does not constrain the chronogram.", call. = FALSE)
      next
    }
    resolved <- rbind(resolved, data.frame(
      mrca = row$mrca, node = ape::getMRCA(tree, tips), n_tips = length(tips),
      min = as.numeric(row$min), max = as.numeric(row$max),
      monophyletic = ape::is.monophyletic(tree, tips), stringsAsFactors = FALSE))
  }
  if (nrow(resolved) == 0L) {
    stop("No active calibration resolved to two or more terminals of this tree.", call. = FALSE)
  }

  same_node <- unique(resolved$node[duplicated(resolved$node)])
  if (length(same_node) > 0L) {
    stop("Distinct calibration labels resolve to the same node of this tree: ",
         paste(resolved$mrca[resolved$node %in% same_node], collapse = ", "),
         ". The bounds of one are silently replaced by those of the other.", call. = FALSE)
  }
  for (i in seq_len(nrow(resolved))) {
    if (!resolved$monophyletic[i]) {
      warning("The terminals of calibration '", resolved$mrca[i],
              "' are not monophyletic in this tree, so their MRCA subtends additional terminals ",
              "and the bound lands on a node older than the one it was written for.",
              call. = FALSE)
    }
  }

  # Ancestry is read off the tree rather than assumed from the taxonomic hierarchy, because a
  # non-monophyletic set moves its MRCA and the two can disagree.
  clade_tips <- lapply(resolved$node, function(nd) ape::extract.clade(tree, nd)$tip.label)
  problems <- character(0)
  for (a in seq_len(nrow(resolved))) {
    for (d in seq_len(nrow(resolved))) {
      if (a == d) next
      if (!all(clade_tips[[d]] %in% clade_tips[[a]])) next
      anc <- resolved[a, ]; des <- resolved[d, ]
      if (anc$max <= des$min) {
        problems <- c(problems, sprintf(
          "'%s' (max %.3f) is an ancestor of '%s' (min %.3f): no ultrametric tree satisfies both.",
          anc$mrca, anc$max, des$mrca, des$min))
      }
      if (anc$min < des$min) {
        warning(sprintf(
          "Calibration '%s' (min %.3f) is an ancestor of '%s' (min %.3f). The ancestor's floor is ",
          anc$mrca, anc$min, des$mrca, des$min),
          "younger than the descendant's, so it constrains nothing and the effective floor is ",
          "inherited from the descendant. The two bounds come from analyses on different ",
          "timescales.", call. = FALSE)
      }
    }
  }
  if (length(problems) > 0L) {
    msg <- paste0("Calibration bounds are not jointly satisfiable:\n  ",
                  paste(problems, collapse = "\n  "))
    if (isTRUE(strict)) stop(msg, call. = FALSE) else warning(msg, call. = FALSE)
  }

  message("Calibration consistency check passed for ", nrow(resolved), " active node(s).")
  invisible(resolved)
}

#' Report Which Calibrated Nodes Came Back Sitting on a Bound
#'
#' A node whose estimated age equals one of its own bounds was not estimated. Penalized likelihood
#' returned the constraint, and the number reflects the prior, not the data. This is
#' invisible in the output chronogram, which looks like any other, so it has to be checked
#' explicitly before a date is reported or interpreted.
#'
#' A node fixed by `min = max` sits on its bound by construction and is not a finding. Every other
#' calibrated node is expected to be estimated, and one that returns its bound instead is reporting
#' the constraint.
#'
#' **A single chronogram is not enough to answer this.** A point estimate can land just inside a
#' bound while the underlying age is unidentifiable, in which case this function calls the node
#' interior and the constraint goes unreported. Supplying `bootstraps` takes the verdict from the
#' fraction of replicates sitting on a bound, which is what distinguishes a node that was estimated
#' from one that is unidentifiable and collapsed onto its nearest constraint.
#'
#' @param chronogram An ultrametric, rooted `phylo` object, typically `BestTree_treePL.tree`.
#' @param calibs Data frame read from `calibrations_bounds.csv`.
#' @param constraints Data frame of the taxonomic table (`cactus_constraints.csv`).
#' @param tol Numeric. Absolute tolerance, in millions of years, within which an age counts as
#'   sitting on a bound. Defaults to `0.05`.
#' @param bootstraps Optional. The bootstrap chronograms, as a `multiPhylo`, a list of `phylo`, or
#'   a path to a Newick file with one tree per line (`bsTree_treePL.tree`). When supplied, the
#'   verdict is taken from the fraction of replicates sitting on a bound, not from the single
#'   point estimate, and a node pinned in most replicates is reported even when the
#'   maximum-likelihood tree alone would have called it interior. Defaults to `NULL`.
#' @return Invisibly, a data frame with one row per calibrated node: its age in the
#'   maximum-likelihood chronogram, its bounds, a `status` of `"at_min"`, `"at_max"` or
#'   `"interior"`, and, when `bootstraps` is supplied, the number of replicates evaluated, their
#'   median and 95% interval, and the percentage of them sitting on a bound.
#' @examples
#' \dontrun{
#' chrono <- ape::read.tree(file.path("8_Dating", "BestTree_treePL.tree"))
#' calibs <- read.csv(system.file("extdata", "calibrations_bounds.csv", package = "PhyloCactus"))
#' constraints <- read.csv(system.file("extdata", "cactus_constraints.csv", package = "PhyloCactus"))
#' report_bound_adherence(chrono, calibs, constraints,
#'                        bootstraps = file.path("8_Dating", "bsTree_treePL.tree"))
#' }
#' @export
report_bound_adherence <- function(chronogram, calibs, constraints, tol = 0.05,
                                   bootstraps = NULL) {
  if (!inherits(chronogram, "phylo") || !ape::is.rooted(chronogram)) {
    stop("`chronogram` must be a rooted phylo object.", call. = FALSE)
  }

  # Node ages by node number. branching.times() names its result with node.label when the tree
  # carries them, and treePL chronograms inherit those from the support tree, so indexing by node
  # number against that vector returns NA.
  node_ages <- function(tr) {
    d <- ape::node.depth.edgelength(tr)
    max(d[seq_len(ape::Ntip(tr))]) - d
  }
  age_of <- function(tr, tips) {
    t2 <- intersect(tips, tr$tip.label)
    if (length(t2) < 2L) return(NA_real_)
    nd <- ape::getMRCA(tr, t2)
    if (is.null(nd)) return(NA_real_)
    node_ages(tr)[nd]
  }

  bs <- NULL
  if (!is.null(bootstraps)) {
    if (is.character(bootstraps) && length(bootstraps) == 1L) {
      if (!file.exists(bootstraps)) {
        stop("`bootstraps` names a file that does not exist: '", bootstraps, "'.", call. = FALSE)
      }
      bs <- ape::read.tree(bootstraps)
    } else {
      bs <- bootstraps
    }
    if (inherits(bs, "phylo")) bs <- list(bs)
    bs <- Filter(function(x) inherits(x, "phylo"), as.list(bs))
    if (length(bs) == 0L) {
      stop("`bootstraps` contained no readable trees.", call. = FALSE)
    }
  }

  active <- calibs[.is_true_col(calibs$used_in_analysis), , drop = FALSE]
  tip_labels <- chronogram$tip.label
  rows <- list()

  for (i in seq_len(nrow(active))) {
    row <- active[i, ]
    tips <- calibration_tips(constraints, row$column, row$value, tip_labels)
    if (length(tips) < 2L) next
    age <- age_of(chronogram, tips)
    lo <- as.numeric(row$min); hi <- as.numeric(row$max)
    at_bound <- function(a) !is.na(a) && (abs(a - lo) <= tol || abs(a - hi) <= tol)
    status <- if (is.na(age)) "not_found"
              else if (abs(age - lo) <= tol) "at_min"
              else if (abs(age - hi) <= tol) "at_max"
              else "interior"

    n_bs <- NA_integer_; pct <- NA_real_
    med <- NA_real_; q_lo <- NA_real_; q_hi <- NA_real_
    if (!is.null(bs)) {
      a <- vapply(bs, age_of, numeric(1), tips = tips)
      a <- a[!is.na(a)]
      n_bs <- length(a)
      if (n_bs > 0L) {
        pct <- 100 * mean(vapply(a, at_bound, logical(1)))
        s <- sort(a); med <- stats::median(s)
        q_lo <- s[max(1L, floor(0.025 * n_bs))]
        q_hi <- s[max(1L, ceiling(0.975 * n_bs))]
      }
    }
    rows[[length(rows) + 1L]] <- data.frame(
      mrca = row$mrca, age = age, min = lo, max = hi, status = status,
      n_bs = n_bs, bs_median = med, bs_lo = q_lo, bs_hi = q_hi, bs_pct_at_bound = pct,
      stringsAsFactors = FALSE)
  }
  out <- if (length(rows)) do.call(rbind, rows) else
    data.frame(mrca = character(0), age = numeric(0), min = numeric(0), max = numeric(0),
               status = character(0), n_bs = integer(0), bs_median = numeric(0),
               bs_lo = numeric(0), bs_hi = numeric(0), bs_pct_at_bound = numeric(0),
               stringsAsFactors = FALSE)

  if (is.null(bs)) {
    pinned <- out[out$status %in% c("at_min", "at_max"), , drop = FALSE]
    if (nrow(pinned) > 0L) {
      warning("These calibrated nodes returned their own bound, not an estimate: ",
              paste(sprintf("%s (%.2f Ma, %s)", pinned$mrca, pinned$age, pinned$status),
                    collapse = "; "),
              ". Their ages are dictated by the calibration and must not be reported as inferred ",
              "divergence times.", call. = FALSE)
    }
    message("No bootstrap chronograms supplied, so this verdict rests on a single point ",
            "estimate. An age that lands just inside a bound is reported as interior even when ",
            "the node is unidentifiable and pinned to that bound across replicates. Pass ",
            "`bootstraps` to see that.")
  } else {
    # The replicates decide, not the point. A node whose age is not identifiable from the data
    # collapses onto whatever constraint is nearest, and one realisation of that can land a
    # fraction of a million years inside the bound purely by chance.
    heavy <- out[!is.na(out$bs_pct_at_bound) & out$bs_pct_at_bound >= 50, , drop = FALSE]
    if (nrow(heavy) > 0L) {
      warning("These calibrated nodes return their own bound in most bootstrap replicates: ",
              paste(sprintf("%s (%.0f%% of %d replicates; ML point %.2f Ma, %s)",
                            heavy$mrca, heavy$bs_pct_at_bound, heavy$n_bs, heavy$age,
                            heavy$status), collapse = "; "),
              ". Their ages are set by the calibration and cannot be reported as inferred ",
              "divergence times, whatever the maximum-likelihood tree alone suggests.",
              call. = FALSE)
    }
    misleading <- heavy[heavy$status == "interior", , drop = FALSE]
    if (nrow(misleading) > 0L) {
      warning("And for these the maximum-likelihood tree alone would have said otherwise: ",
              paste(misleading$mrca, collapse = ", "),
              ". A point estimate cannot distinguish a node that was estimated from one that is ",
              "unidentifiable and happened to land just inside its bound.", call. = FALSE)
    }
  }
  invisible(out)
}

#' Coerce a used_in_analysis Column to Logical
#'
#' `read.csv()` returns the column as logical, character or factor depending on how the file was
#' written, and a factor compares unequal to `TRUE` without warning, which would silently
#' deactivate every calibration.
#'
#' @param x The column as read from the calibration table.
#' @return Logical vector, `NA` treated as `FALSE`.
#' @noRd
.is_true_col <- function(x) {
  if (is.logical(x)) return(!is.na(x) & x)
  v <- toupper(trimws(as.character(x)))
  !is.na(v) & v %in% c("TRUE", "T", "YES", "1")
}

# ---------------------------------------------------------------------------------------------
# Smoothing sensitivity
# ---------------------------------------------------------------------------------------------

#' The calibrated nodes declared in a treePL configuration, as sets of terminals
#'
#' treePL addresses a node by the MRCA of the terminals listed on its `mrca` line, so those lines
#' are the definition of which nodes an analysis is making claims about. Reading them back is how
#' a report can cover exactly the nodes that were calibrated, without a second list to keep in
#' step with the first.
#'
#' @param cfg_file Path to a treePL configuration file.
#' @return A named list of character vectors, one per `mrca` line; empty if there are none.
#' @keywords internal
#' @noRd
.mrca_sets_from_cfg <- function(cfg_file) {
  lines <- grep("^\\s*mrca\\s*=", readLines(cfg_file, warn = FALSE), value = TRUE)
  if (length(lines) == 0L) return(list())
  parts <- strsplit(trimws(sub("^\\s*mrca\\s*=\\s*", "", lines)), "\\s+")
  keep <- vapply(parts, function(p) length(p) >= 3L, logical(1))
  parts <- parts[keep]
  stats::setNames(lapply(parts, function(p) p[-1]), vapply(parts, `[`, character(1), 1))
}

#' A treePL configuration identical to another except for its smoothing and output
#'
#' Both spellings of the keyword (`smooth` and `smoothing`) are stripped, so the file never carries
#' two smoothing lines. The value is formatted without scientific notation because `1e-04` is not what
#' treePL's parser expects, and a smoothing silently reset to the default is the failure this
#' whole report exists to make visible.
#'
#' @param cfg_lines Lines of the source configuration.
#' @param smoothing Numeric smoothing value.
#' @param outfile Name of the chronogram treePL should write.
#' @return A character vector of configuration lines.
#' @keywords internal
#' @noRd
.smoothing_cfg <- function(cfg_lines, smoothing, outfile) {
  keep <- cfg_lines[!grepl("^\\s*(smooth|smoothing|outfile)\\s*=", cfg_lines)]
  c(keep,
    paste0("smooth = ", format(smoothing, scientific = FALSE, trim = TRUE)),
    paste0("outfile = ", outfile))
}

#' Age of Every Calibrated Node Across a Range of Rate-Smoothing Values
#'
#' Penalized likelihood requires a rate-smoothing parameter, and treePL selects one by
#' cross-validation. When the cross-validation curve has no interior minimum, because the minimum
#' falls on the edge of the grid or on a plateau where several values fit about equally well, the
#' selected value is not an optimum, and the reported ages may depend on that choice. This
#' function tests that dependence: it dates the same tree, under the same calibrations, at
#' each smoothing value given, and reports the age of every calibrated node in each run.
#'
#' The calibrated nodes come from the `mrca` lines of the configuration itself, so the table covers
#' exactly the nodes the analysis constrains and cannot drift out of step with them. Under a single
#' fixed-age calibration (`min` equal to `max`) that is one node whose age cannot move, and the table
#' says nothing about the ages the chronogram estimates. `nodes` adds those nodes: each is a set of
#' terminals, and its age is that of their most recent common ancestor in each chronogram. A set
#' holding every terminal gives the root.
#'
#' Each run is checked as the chronograms of [automate_treePL()] are: the chronogram must exist, be
#' read as a tree and be ultrametric (`.validate_treepl_output()`), the gradient stage is read from the
#' log (`.check_treepl_convergence()`), and the smoothing treePL reports in its log must be the
#' smoothing requested. A run that fails any of these is kept in the table as a row with
#' `verified = FALSE`, no age (`age_ma` is `NA`) and the reason in `note`, and a warning names it
#' (from 0.5.6; up to 0.5.5 a smoothing that differed from the request only warned and its ages
#' were tabulated, a log without a smoothing line was tabulated without a word, and an error or a
#' timeout of treePL was dropped).
#'
#' @param cfg_file Character. A treePL configuration carrying the tree, `numsites`, the
#'   optimization parameters and the calibrations. The configuration written for the
#'   maximum-likelihood chronogram is the natural input.
#' @param out_csv Character or `NULL`. Where to write the table. Defaults to
#'   `TABLE_smoothing_sensitivity.csv` beside `cfg_file`.
#' @param smoothing_values Numeric vector of smoothing values to test. Defaults to five values
#'   spanning six orders of magnitude, which is wide enough that stability across them is
#'   informative.
#' @param treepl_bin Character. The treePL executable. Defaults to `"treePL"`.
#' @param timeout Numeric. Seconds allowed per run before it is abandoned and recorded as
#'   unconverged. Defaults to 1800.
#' @param work_dir Character or `NULL`. Directory for the intermediate configurations, logs and
#'   chronograms. Defaults to a `smoothing_sensitivity` directory beside `cfg_file`, so the
#'   evidence behind the table survives alongside it.
#' @param nodes Named list of character vectors, or `NULL` (the default). Each element is a set of
#'   terminal labels, and the age of their most recent common ancestor is reported under its name,
#'   after the calibrated nodes. Names must differ from the labels of the `mrca` lines. A set with
#'   fewer than two terminals in the chronogram gets no age, with a warning. With `nodes`, a
#'   configuration without `mrca` lines is accepted.
#' @return Invisibly, a data frame with one row per smoothing value and node (calibrated, then those
#'   of `nodes`):
#'   `smoothing`, `smoothing_used` (read from the treePL log; `NA` when the log has no smoothing
#'   line), `node`, `age_ma` (`NA` unless `verified`), `seconds`, `converged` (a chronogram was
#'   written, read and found ultrametric), `verified` (`converged` and `smoothing_used` equal to
#'   `smoothing`) and `note` (why a row is not verified, and any warning of treePL or of the gradient
#'   check; empty otherwise).
#' @examples
#' \dontrun{
#' report_smoothing_sensitivity(
#'   cfg_file = "8_Dating/auto_results/ML_tree/configure_smooth_ML_tree"
#' )
#' # Under one fixed-age calibration, the ages of uncalibrated crowns
#' constraints <- read.csv(system.file("extdata", "cactus_constraints.csv", package = "PhyloCactus"))
#' tips <- ape::read.tree("ml_tree.tree")$tip.label  # the maximum-likelihood tree that was dated
#' report_smoothing_sensitivity(
#'   cfg_file = "8_Dating/auto_results/ML_tree/configure_smooth_ML_tree",
#'   nodes = list(Cactaceae_crown = calibration_tips(constraints, "Family", "Cactaceae", tips),
#'                root = tips)
#' )
#' }
#' @export
report_smoothing_sensitivity <- function(cfg_file,
                                         out_csv = NULL,
                                         smoothing_values = c(1e-4, 1e-2, 1, 10, 100),
                                         treepl_bin = "treePL",
                                         timeout = 1800,
                                         work_dir = NULL,
                                         nodes = NULL) {
  if (!file.exists(cfg_file)) {
    stop("`cfg_file` does not exist: '", cfg_file, "'.", call. = FALSE)
  }
  if (!is.numeric(smoothing_values) || length(smoothing_values) < 2L ||
      any(!is.finite(smoothing_values)) || any(smoothing_values <= 0)) {
    stop("`smoothing_values` must be two or more finite positive numbers; a sensitivity ",
         "analysis over one value is not one.", call. = FALSE)
  }

  cfg_file <- normalizePath(cfg_file, mustWork = TRUE)
  cfg_lines <- readLines(cfg_file, warn = FALSE)
  extra <- nodes
  if (!is.null(extra)) {
    if (!is.list(extra) || is.null(names(extra)) || any(!nzchar(names(extra))) || anyDuplicated(names(extra))) {
      stop("`nodes` must be a named list of terminal sets, with distinct names.", call. = FALSE)
    }
    if (!all(vapply(extra, is.character, logical(1)))) {
      stop("Each element of `nodes` must be a character vector of terminal labels.", call. = FALSE)
    }
  }
  nodes <- .mrca_sets_from_cfg(cfg_file)
  taken <- intersect(names(extra), names(nodes))
  if (length(taken)) {
    stop("`nodes` repeats the name of an `mrca` line of the configuration: ",
         paste(taken, collapse = ", "), ".", call. = FALSE)
  }
  if (length(nodes) == 0L && length(extra) == 0L) {
    stop("No `mrca` lines found in '", cfg_file, "' and no `nodes` given. Without them there are no ",
         "nodes to report, and the table would be empty.", call. = FALSE)
  }
  nodes <- c(nodes, extra)
  missing_tips <- character(0)

  if (is.null(work_dir)) work_dir <- file.path(dirname(cfg_file), "smoothing_sensitivity")
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  if (is.null(out_csv)) {
    out_csv <- file.path(dirname(cfg_file), "TABLE_smoothing_sensitivity.csv")
  }

  old <- setwd(work_dir); on.exit(setwd(old), add = TRUE)

  rows <- list()
  for (lam in smoothing_values) {
    tag <- paste0("smooth_", format(lam, scientific = FALSE, trim = TRUE))
    out_tree <- paste0("chronogram_", tag, ".tre")
    log_file <- paste0(tag, ".log")
    this_cfg <- paste0("cfg_", tag)
    writeLines(.smoothing_cfg(cfg_lines, lam, out_tree), this_cfg)

    t0 <- Sys.time()
    notes <- character(0)
    # Errors, warnings and a timeout of system2() are recorded, not dropped (P1-05).
    status <- tryCatch(
      withCallingHandlers(
        system2(treepl_bin, args = shQuote(this_cfg),
                stdout = log_file, stderr = log_file, timeout = timeout),
        warning = function(w) {
          notes <<- c(notes, paste("treePL:", conditionMessage(w)))
          invokeRestart("muffleWarning")
        }),
      error = function(e) {
        notes <<- c(notes, paste("treePL did not run:", conditionMessage(e)))
        NA_integer_
      })
    if (!is.na(status) && !identical(as.integer(status), 0L)) {
      notes <- c(notes, paste("treePL exit status", status))
    }
    secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    # A chronogram counts only when it exists, is read as a tree and is ultrametric, the checks of
    # automate_treePL().
    tr <- tryCatch(.validate_treepl_output(out_tree, tag),
                   error = function(e) { notes <<- c(notes, conditionMessage(e)); NULL })
    converged <- !is.null(tr)
    if (converged) {
      tryCatch(
        withCallingHandlers(.check_treepl_convergence(log_file, tag),
                            warning = function(w) {
                              notes <<- c(notes, conditionMessage(w))
                              invokeRestart("muffleWarning")
                            }),
        error = function(e) notes <<- c(notes, conditionMessage(e)))
    }

    used <- NA_real_
    used_line <- if (file.exists(log_file)) {
      grep("^\\s*smoothing\\s*:", readLines(log_file, warn = FALSE), value = TRUE)
    } else character(0)
    if (length(used_line)) {
      used <- suppressWarnings(as.numeric(sub(".*:\\s*", "", used_line[length(used_line)])))
    }
    verified <- converged && !is.na(used) && isTRUE(all.equal(lam, used, tolerance = 1e-6))
    if (converged && is.na(used)) {
      notes <- c(notes, "the treePL log gives no smoothing line, so the smoothing used cannot be confirmed")
    } else if (converged && !verified) {
      notes <- c(notes, paste0("treePL ran at smoothing ", used, " when ", lam, " was requested ",
                               "(the configuration keyword treePL reads is `smooth`)"))
    }
    if (!verified) {
      warning("Smoothing ", lam, ": not verified, no ages tabulated (",
              if (length(notes)) paste(notes, collapse = "; ") else "no chronogram", ").", call. = FALSE)
    }

    ages <- stats::setNames(rep(NA_real_, length(nodes)), names(nodes))
    if (verified) {
      if (!is.null(tr)) {
        depth <- ape::node.depth.edgelength(tr)
        tip_max <- max(depth[seq_len(ape::Ntip(tr))])
        for (nm in names(nodes)) {
          tips <- intersect(nodes[[nm]], tr$tip.label)
          if (length(tips) >= 2L) {
            nd <- ape::getMRCA(tr, tips)
            if (!is.null(nd)) ages[[nm]] <- tip_max - depth[nd]
          } else if (nm %in% names(extra)) {
            missing_tips <- union(missing_tips, nm)
          }
        }
      }
    }

    rows[[length(rows) + 1L]] <- data.frame(
      smoothing = lam, smoothing_used = used, node = names(nodes),
      age_ma = round(unname(ages), 4), seconds = round(secs, 1),
      converged = converged, verified = verified, note = paste(notes, collapse = "; "),
      stringsAsFactors = FALSE
    )
  }

  out <- do.call(rbind, rows)
  utils::write.csv(out, out_csv, row.names = FALSE)
  message("Smoothing sensitivity written to: ", out_csv)

  done <- out[out$verified & !is.na(out$age_ma), , drop = FALSE]
  if (nrow(done) > 0L) {
    spread <- stats::aggregate(age_ma ~ node, data = done,
                               FUN = function(v) round(diff(range(v)), 2))
    for (i in seq_len(nrow(spread))) {
      message(sprintf("  %-34s varies %.2f Ma across the smoothing values tested",
                      spread$node[i], spread$age_ma[i]))
    }
  }
  if (length(missing_tips)) {
    warning("Fewer than two terminals of `nodes` are in the chronogram for: ",
            paste(missing_tips, collapse = ", "), ". Those rows carry no ages.", call. = FALSE)
  }
  failed <- unique(out$smoothing[!out$verified])
  if (length(failed)) {
    warning("No verified chronogram at smoothing: ", paste(failed, collapse = ", "),
            ". Those rows carry no ages; see the column `note`.", call. = FALSE)
  }
  invisible(out)
}

# ---------------------------------------------------------------------------------------------
# Secondary calibration schemes across ACP_root
# ---------------------------------------------------------------------------------------------

#' Date and Summarize Chronograms Across Secondary Calibration Schemes
#'
#' @title Evaluate Secondary Calibration Schemes on the ACP Crown
#' @description
#' Dates or summarizes the maximum-likelihood phylogeny and temporal bootstrap replicates across
#' the three published secondary calibration schemes stored in `calibrations_bounds.csv`, returning
#' node ages and replicate intervals for five focal divergences.
#'
#' @details
#' Cactaceae lack an internal macrofossil record that can be assigned unambiguously to a crown
#' clade inside the family, so `PhyloCactus` anchors the temporal scale of its chronogram with a
#' single fixed secondary age (`min` equal to `max` in `treePL`) on `ACP_root`, the crown node
#' uniting Anacampserotaceae, Cactaceae and Portulacaceae, while leaving every node inside
#' Cactaceae uncalibrated. Each scheme is identified in `calibrations_file` by the suffix
#' `_calibration_scheme_<k>` in its `reference` column:
#'
#' 1. Scheme 1 (`Zuntini2024_young`, `53.22 Ma`): stem age of Cactaceae on the `treePL`-dated
#'    Angiosperms353 young chronogram (maximum `154 Ma` at the angiosperm crown) of Zuntini
#'    *et al*. (2024, Supplementary Table 3). On topologies where Cactaceae is sister to
#'    Anacampserotaceae plus Portulacaceae, the stem of Cactaceae coincides with the `ACP_root`
#'    crown. This is the primary configuration of the distributed reference chronogram.
#' 2. Scheme 2 (`RamirezBarahona2020`, `41.82 Ma`): stem age of Portulacaceae on the `BEAST`
#'    maximum clade credibility chronogram `RC_complete` of Ramirez-Barahona *et al*. (2020,
#'    `Data4_Ages.xlsx`, column `Stem_BEAST`), where Cactaceae groups with Anacampserotaceae and
#'    the stem of Portulacaceae marks `ACP_root`.
#' 3. Scheme 3 (`Arakaki2011`, `37.0 Ma`): point estimate for the ACP crown from Arakaki *et al*.
#'    (2011, Table S4), applied as a fixed point age without its `31.90` to `42.10 Ma` interval.
#'
#' When `overwrite = FALSE` and every scheme folder `file.path(dating_dir, scheme_dirs[k])` already
#' holds `BestTree_treePL.tree` and `bsTree_treePL.tree`, the function reads those chronograms
#' directly without calling `treePL`. When `overwrite = TRUE` or a scheme folder lacks
#' `BestTree_treePL.tree`, it resolves the analysed supermatrix header and input trees with
#' [resolve_run_paths()], writes `calibrations_used.csv` and `calibrations_treePL_fulltips.cfg`,
#' executes [automate_treePL()], and runs [report_smoothing_sensitivity()] over `smoothing_values`.
#'
#' Across all schemes, node ages are tabulated for five nested divergences defined from
#' `constraints_file`: `root` (the crown of the ACPT clade when rooted on Talinaceae),
#' `Cactaceae_crown`, `Cactoideae_without_Blossfeldia_crown` (Cacteae plus core Cactoideae),
#' `Cacteae_crown` and `Opuntioideae_crown`. Whenever `TreeAnnotator` (`BEAST` 2.7) output
#' `dated_summary_hpd.tree` is present inside a scheme folder and `treeio` is installed, mean node
#' heights and `height_0.95_HPD` bounds are extracted alongside the maximum-likelihood chronogram
#' ages and the `2.5%` and `97.5%` quantiles of the dated replicates.
#'
#' Because penalized likelihood is not strictly scale-invariant under its rate-roughness penalty,
#' ages across schemes depart slightly from exact proportionality and remain conditional on each
#' fixed anchor. As an external paleobotanical check, tricolpate fossil pollen recovered from
#' `15.6 Ma` evaporites of the Tehuacan Formation by Ramirez-Arriaga *et al*. (2026) and compared
#' by those authors with *Cephalocereus* and *Mammillaria* implies an exploratory minimum of
#' `15.6 Ma` on `Cactoideae_without_Blossfeldia_crown` (the most recent common ancestor uniting
#' Pachycereeae and Cacteae on this topology); any calibration scheme returning that crown younger
#' than `15.6 Ma` would conflict with that placement assumption.
#'
#' @param output_dir Character. Directory containing the Module 7 to 9 phylogenetic outputs passed
#'   to [resolve_run_paths()] whenever `treePL` dating must be executed. Defaults to
#'   `"7_Phylogenetics"`.
#' @param run_prefix Character. Filename prefix of the phylogenetic run passed to
#'   [resolve_run_paths()]. Defaults to `"cactus"`.
#' @param supermatrix_file Character. Path to the concatenated PHYLIP supermatrix passed to
#'   [resolve_run_paths()]. Defaults to
#'   `file.path("6_Concatenated", "concatenated_alignments", "ALIGNMENT_supermatrix.phy")`.
#' @param dating_dir Character. Parent directory holding one subfolder per calibration scheme.
#'   Defaults to `"8_Dating"`.
#' @param scheme_dirs Character vector. Subfolder names inside `dating_dir`, ordered to match
#'   `_calibration_scheme_1` through `_calibration_scheme_<k>` in `calibrations_file`. Defaults to
#'   `c("Zuntini2024_young", "RamirezBarahona2020", "Arakaki2011")`.
#' @param calibrations_file Character. Path to the calibration bounds CSV table. Defaults to
#'   `system.file("extdata", "calibrations_bounds.csv", package = "PhyloCactus")`.
#' @param constraints_file Character. Path to the taxonomic constraint mapping CSV table used to
#'   resolve clade terminal sets via [calibration_tips()]. Defaults to
#'   `system.file("extdata", "cactus_constraints.csv", package = "PhyloCactus")`.
#' @param outgroup_pattern Character. Regular expression passed to [resolve_rooting_outgroup()]
#'   when dating runs. Defaults to `"^(Talinum|Talinella)_"`.
#' @param treepl_bin Character. Name or path of the `treePL` executable. Defaults to
#'   `Sys.getenv("PATH_TREEPL", "treePL")`.
#' @param num_bs Integer or `NULL`. Number of temporal bootstrap replicates dated per scheme by
#'   [automate_treePL()]. Defaults to `100L`.
#' @param seed Integer. Random seed passed to [automate_treePL()]. Defaults to `79992967L` (the
#'   seed of the reference run).
#' @param nthreads Integer. Thread count written to `nthreads =` in each generated `treePL`
#'   configuration file. Defaults to `8L`.
#' @param smoothing_values Numeric vector or `NULL`. Smoothing grid evaluated by
#'   [report_smoothing_sensitivity()] after dating a scheme; `NULL` skips the sensitivity sweep.
#'   Defaults to `c(1e-14, 1e-12, 1e-10, 1e-8, 1e-6, 1e-5, 1e-4, 1e-2, 1, 10, 100)`.
#' @param write_table Logical. If `TRUE` (the default), writes the summary data frame to
#'   `table_file`.
#' @param table_file Character. Destination CSV path written when `write_table = TRUE`. Defaults to
#'   `file.path(dating_dir, "TABLE_ages_calibration_schemes.csv")`.
#' @param verify_bundled_scheme1 Logical. If `TRUE` (the default) and Scheme 1 holds
#'   `dated_summary_hpd.tree` while `treeio` is installed, verifies that its extracted node heights
#'   match the bundled `phylocactus_chronogram_hpd.tree` within `1e-12`.
#' @param overwrite Logical. If `FALSE` (the default), reuses existing `BestTree_treePL.tree` and
#'   `bsTree_treePL.tree` files in each scheme directory without re-running `treePL`. If `TRUE`,
#'   removes prior chronograms and `auto_results` in each scheme directory and re-executes dating.
#' @return A `data.frame` with `5 * length(scheme_dirs)` rows and 11 columns: `scheme`,
#'   `scheme_dir`, `fixed_age`, `node`, `age_ml`, `lo95`, `hi95`, `n_replicates`, `age_ta_mean`,
#'   `ta_lo95` and `ta_hi95`.
#' @references
#' Arakaki, M., Christin, P.-A., Nyffeler, R., Lendel, A., Eggli, U., Ogburn, R. M., Spriggs, E.,
#' Moore, M. J., & Edwards, E. J. (2011). Contemporaneous and recent radiations of the world's
#' major succulent plant lineages. *Proceedings of the National Academy of Sciences of the United
#' States of America*, 108(20), 8379-8384. \doi{10.1073/pnas.1100628108}
#'
#' Ramirez-Arriaga, E., Martinez-Hernandez, E., Valiente-Banuet, A., *et al*. (2026). Cactaceae
#' fossil pollen grains recovered from 15.6-Ma evaporites in south-central Mexico. *Review of
#' Palaeobotany and Palynology*, 344, 105463. \doi{10.1016/j.revpalbo.2025.105463}
#'
#' Ramirez-Barahona, S., Sauquet, H., & Magallon, S. (2020). The delayed and geographically
#' heterogeneous diversification of flowering plant families. *Nature Ecology & Evolution*, 4(9),
#' 1232-1238. \doi{10.1038/s41559-020-1241-3}
#'
#' Zuntini, A. R., Carruthers, T., Maurin, O., *et al*. (2024). Phylogenomics and the rise of the
#' angiosperms. *Nature*, 629(8013), 843-850. \doi{10.1038/s41586-024-07324-0}
#' @seealso [automate_treePL()], [report_smoothing_sensitivity()], [calibration_tips()].
#' @examples
#' tmp_dating <- file.path(tempdir(), "phylocactus_cal_schemes_example")
#' unlink(tmp_dating, recursive = TRUE)
#' nwk <- paste0(
#'   "((Talinum_afrum:1,Talinum_arnottii:1):0.4,",
#'   "(Leuenbergeria_bleo:1.2,((Airampoa_corrugata:0.5,Airampoa_erectoclada:0.5):0.5,",
#'   "((Acharagma_aguirreanum:0.4,Acharagma_roseanum:0.4):0.3,",
#'   "(Acanthocalycium_leucanthum:0.4,Acanthocalycium_spiniflorum:0.4):0.3):0.3):0.2):0.2);"
#' )
#' base_tr <- ape::read.tree(text = nwk)
#' schemes <- c("Zuntini2024_young", "RamirezBarahona2020", "Arakaki2011")
#' scales <- c(53.22 / 1.2, 41.82 / 1.2, 37.0 / 1.2)
#' for (i in seq_along(schemes)) {
#'   d <- file.path(tmp_dating, schemes[i])
#'   dir.create(d, recursive = TRUE, showWarnings = FALSE)
#'   tr_ml <- base_tr
#'   tr_ml$edge.length <- tr_ml$edge.length * scales[i]
#'   ape::write.tree(tr_ml, file.path(d, "BestTree_treePL.tree"))
#'   reps <- list(tr_ml, tr_ml)
#'   class(reps) <- "multiPhylo"
#'   ape::write.tree(reps, file.path(d, "bsTree_treePL.tree"))
#' }
#' tab <- evaluate_calibration_schemes(
#'   dating_dir = tmp_dating,
#'   write_table = FALSE,
#'   verify_bundled_scheme1 = FALSE
#' )
#' head(tab)
#' unlink(tmp_dating, recursive = TRUE)
#' @export
evaluate_calibration_schemes <- function(
  output_dir = "7_Phylogenetics",
  run_prefix = "cactus",
  supermatrix_file = file.path("6_Concatenated", "concatenated_alignments", "ALIGNMENT_supermatrix.phy"),
  dating_dir = "8_Dating",
  scheme_dirs = c("Zuntini2024_young", "RamirezBarahona2020", "Arakaki2011"),
  calibrations_file = system.file("extdata", "calibrations_bounds.csv", package = "PhyloCactus"),
  constraints_file = system.file("extdata", "cactus_constraints.csv", package = "PhyloCactus"),
  outgroup_pattern = "^(Talinum|Talinella)_",
  treepl_bin = Sys.getenv("PATH_TREEPL", "treePL"),
  num_bs = 100L,
  seed = 79992967L,
  nthreads = 8L,
  smoothing_values = c(1e-14, 1e-12, 1e-10, 1e-8, 1e-6, 1e-5, 1e-4, 1e-2, 1, 10, 100),
  write_table = TRUE,
  table_file = file.path(dating_dir, "TABLE_ages_calibration_schemes.csv"),
  verify_bundled_scheme1 = TRUE,
  overwrite = FALSE
) {
  if (!is.character(scheme_dirs) || length(scheme_dirs) == 0L || any(!nzchar(scheme_dirs))) {
    stop("`scheme_dirs` must be a non-empty character vector of scheme directory names.", call. = FALSE)
  }
  if (!is.character(calibrations_file) || length(calibrations_file) != 1L ||
      !nzchar(calibrations_file) || !file.exists(calibrations_file)) {
    stop("`calibrations_file` does not exist: ", calibrations_file, call. = FALSE)
  }
  if (!is.character(constraints_file) || length(constraints_file) != 1L ||
      !nzchar(constraints_file) || !file.exists(constraints_file)) {
    stop("`constraints_file` does not exist: ", constraints_file, call. = FALSE)
  }

  calibs_all  <- utils::read.csv(calibrations_file, stringsAsFactors = FALSE)
  constraints <- utils::read.csv(constraints_file, stringsAsFactors = FALSE)

  scheme_paths <- file.path(dating_dir, scheme_dirs)
  need_dating  <- isTRUE(overwrite) || any(!file.exists(file.path(scheme_paths, "BestTree_treePL.tree")))

  paths <- NULL
  num_sites <- NULL
  rooting_outgroup <- NULL

  if (need_dating) {
    paths <- resolve_run_paths(output_dir, run_prefix, supermatrix_file,
                               require = c("analysed_phy", "best_tree", "temporal_bs"))
    phy_header <- strsplit(trimws(readLines(paths$analysed_phy, n = 1L, warn = FALSE)), "\\s+")[[1L]]
    num_sites  <- as.integer(phy_header[2L])
    message("Matrix analysed: ", paths$analysed_phy, " - ", phy_header[1L], " taxa x ", num_sites, " sites")
    tip_labels <- ape::read.tree(paths$best_tree)$tip.label
    rooting_outgroup <- resolve_rooting_outgroup(tip_labels, pattern = outgroup_pattern)
  } else {
    tip_labels <- ape::read.tree(file.path(scheme_paths[1L], "BestTree_treePL.tree"))$tip.label
  }

  tips_for <- function(column, value) calibration_tips(constraints, column, value, tip_labels)

  nodes <- list(
    root = tip_labels,
    Cactaceae_crown = tips_for("Family", "Cactaceae"),
    Cactoideae_without_Blossfeldia_crown = tips_for("Subfam", "Cactoideae"),
    Cacteae_crown = tips_for("Clade", "Cacteae"),
    Opuntioideae_crown = tips_for("Subfam", "Opuntioideae")
  )

  age_of <- function(tree, tips) {
    present <- intersect(tips, tree$tip.label)
    if (length(present) < 2L) return(NA_real_)
    d <- ape::node.depth.edgelength(tree)
    max(d[seq_len(ape::Ntip(tree))]) - d[ape::getMRCA(tree, present)]
  }

  extract_ta_ages <- function(hpd_file, node_sets) {
    if (!file.exists(hpd_file) || !requireNamespace("treeio", quietly = TRUE)) {
      return(lapply(node_sets, function(...) c(mean = NA_real_, lo95 = NA_real_, hi95 = NA_real_)))
    }
    ta_obj <- treeio::read.beast(hpd_file)
    ta_phy <- ape::as.phylo(ta_obj)
    ta_dat <- as.data.frame(ta_obj@data)
    ta_dat$node <- as.integer(ta_dat$node)
    lapply(node_sets, function(tips) {
      present <- intersect(tips, ta_phy$tip.label)
      if (length(present) < 2L) return(c(mean = NA_real_, lo95 = NA_real_, hi95 = NA_real_))
      nd <- ape::getMRCA(ta_phy, present)
      idx <- match(nd, ta_dat$node)
      if (is.na(idx)) return(c(mean = NA_real_, lo95 = NA_real_, hi95 = NA_real_))
      hpd <- ta_dat$height_0.95_HPD[[idx]]
      c(
        mean = as.numeric(ta_dat$height[idx]),
        lo95 = if (length(hpd) >= 2L) as.numeric(hpd[1L]) else NA_real_,
        hi95 = if (length(hpd) >= 2L) as.numeric(hpd[2L]) else NA_real_
      )
    })
  }

  age_rows <- list()
  for (k in seq_along(scheme_dirs)) {
    calibs <- calibs_all[grepl(paste0("_calibration_scheme_", k, "$"), calibs_all$reference), , drop = FALSE]
    if (nrow(calibs) != 1L) {
      stop("Scheme ", k, " matches ", nrow(calibs), " rows of calibrations_bounds.csv, not 1.", call. = FALSE)
    }
    scheme_path <- scheme_paths[k]
    message("\n=== Scheme ", k, ": ", calibs$reference, " ===")

    best_file <- file.path(scheme_path, "BestTree_treePL.tree")
    bs_file   <- file.path(scheme_path, "bsTree_treePL.tree")

    if (isTRUE(overwrite) || !file.exists(best_file)) {
      if (isTRUE(overwrite)) {
        unlink(c(best_file, bs_file, file.path(scheme_path, "auto_results")), recursive = TRUE)
      }
      dir.create(scheme_path, recursive = TRUE, showWarnings = FALSE)
      utils::write.csv(calibs, file.path(scheme_path, "calibrations_used.csv"), row.names = FALSE)
      cfg_file <- file.path(scheme_path, "calibrations_treePL_fulltips.cfg")
      writeLines(c(
        paste0("numsites = ", num_sites),
        paste("mrca =", calibs$mrca, paste(tips_for(calibs$column, calibs$value), collapse = " ")),
        sprintf("min = %s %f", calibs$mrca, calibs$min),
        sprintf("max = %s %f", calibs$mrca, calibs$max),
        paste0("nthreads = ", as.integer(nthreads)),
        "thorough"
      ), cfg_file)
      automate_treePL(
        cfg_file      = cfg_file,
        ml_tree_file  = paths$best_tree,
        bs_trees_file = paths$temporal_bs,
        numsites      = num_sites,
        outgroup      = rooting_outgroup,
        results_dir   = file.path(scheme_path, "auto_results"),
        treePL_out    = scheme_path,
        num_bs        = num_bs,
        seed          = seed,
        treepl_bin    = treepl_bin
      )
      if (!is.null(smoothing_values)) {
        report_smoothing_sensitivity(
          cfg_file         = file.path(scheme_path, "auto_results", "ML_tree", "configure_smooth_ML_tree"),
          smoothing_values = smoothing_values,
          treepl_bin       = treepl_bin,
          nodes            = nodes
        )
      }
    } else {
      message(scheme_path, " already holds BestTree_treePL.tree: not dated again")
    }

    if (!file.exists(bs_file)) {
      stop("Bootstrap chronograms file does not exist: ", bs_file, call. = FALSE)
    }

    chrono <- ape::read.tree(best_file)
    reps   <- ape::read.tree(bs_file)
    if (inherits(reps, "phylo")) reps <- list(reps)
    hpd_file <- file.path(scheme_path, "dated_summary_hpd.tree")
    ta_ages  <- extract_ta_ages(hpd_file, nodes)

    if (isTRUE(verify_bundled_scheme1) && k == 1L && file.exists(hpd_file) &&
        requireNamespace("treeio", quietly = TRUE)) {
      ext_hpd <- system.file("extdata", "phylocactus_chronogram_hpd.tree", package = "PhyloCactus")
      if (nzchar(ext_hpd) && file.exists(ext_hpd)) {
        ext_ta <- extract_ta_ages(ext_hpd, nodes)
        if (!isTRUE(all.equal(ta_ages, ext_ta, tolerance = 1e-12))) {
          stop("Scheme 1 dated_summary_hpd.tree ages differ from bundled phylocactus_chronogram_hpd.tree",
               call. = FALSE)
        }
      }
    }

    for (nm in names(nodes)) {
      rep_ages <- vapply(reps, age_of, numeric(1L), tips = nodes[[nm]])
      ta_nm    <- ta_ages[[nm]]
      lo_val   <- if (all(is.na(rep_ages))) NA_real_ else unname(stats::quantile(rep_ages, 0.025, na.rm = TRUE))
      hi_val   <- if (all(is.na(rep_ages))) NA_real_ else unname(stats::quantile(rep_ages, 0.975, na.rm = TRUE))
      age_rows[[length(age_rows) + 1L]] <- data.frame(
        scheme       = as.integer(k),
        scheme_dir   = scheme_dirs[k],
        fixed_age    = calibs$min,
        node         = nm,
        age_ml       = age_of(chrono, nodes[[nm]]),
        lo95         = lo_val,
        hi95         = hi_val,
        n_replicates = length(rep_ages),
        age_ta_mean  = unname(ta_nm["mean"]),
        ta_lo95      = unname(ta_nm["lo95"]),
        ta_hi95      = unname(ta_nm["hi95"]),
        stringsAsFactors = FALSE
      )
    }
  }

  age_table <- do.call(rbind, age_rows)
  rownames(age_table) <- NULL
  if (isTRUE(write_table)) {
    dir.create(dirname(table_file), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(age_table, table_file, row.names = FALSE)
  }
  age_table
}
