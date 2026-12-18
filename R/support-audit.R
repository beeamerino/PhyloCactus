# -------------------------------------------------------------
# Separating imposed topology from estimated topology
# -------------------------------------------------------------
# A topological constraint is reproduced by every bootstrap replicate that was run under it, so the
# support value returned for a constrained bipartition is the constraint restated, not a measurement.
# The distinction matters twice in this package: once when tabulating support for a manuscript, and
# again when placing a calibration, because a bound addressed to a node whose existence was imposed
# dates a node the analysis assumed rather than one it recovered.
#
# The functions here recompute bipartitions from the Newick files rather than trusting node labels or
# clade names, because a calibration is resolved by the MRCA of its terminals and a correct label
# guarantees nothing about which node that is.

# Unrooted bipartitions of `tree`, keyed as a canonical string over `tip_universe`.
#
# A bipartition splits the terminals into two sets, and rooting decides only which of the two is
# written as the clade. Both sides are therefore reduced to one key by always keeping the side that
# excludes `ref_tip`. Comparing rooted clade sets instead is the error that made two earlier audits
# report a difference where the topologies agreed.
.bipartition_keys <- function(tree, tip_universe, ref_tip) {
  parts <- ape::prop.part(tree)
  labels <- attr(parts, "labels")
  vapply(parts, function(idx) {
    side <- labels[idx]
    side <- side[side %in% tip_universe]
    if (ref_tip %in% side) side <- setdiff(tip_universe, side)
    if (length(side) < 2L || length(side) > length(tip_universe) - 2L) return(NA_character_)
    paste(sort(side), collapse = "\r")
  }, character(1))
}

.bipartition_key_of <- function(tips, tip_universe, ref_tip) {
  side <- intersect(tips, tip_universe)
  if (ref_tip %in% side) side <- setdiff(tip_universe, side)
  if (length(side) < 2L || length(side) > length(tip_universe) - 2L) return(NA_character_)
  paste(sort(side), collapse = "\r")
}

#' Classify Every Internal Node as Constrained or Estimated
#'
#' Compares the bipartitions of a reference topology against those of the topological constraint it
#' was inferred under, and reports for each internal node whether the split was imposed or estimated.
#' Support values attached to imposed splits are returned unchanged but must not be reported as
#' support: when the bootstrap replicates were themselves run with `--tree-constraint`, every
#' replicate reproduces those splits and the value is 1 by construction.
#'
#' @param tree An `ape` `phylo` object, or a path to a Newick file. Pass the annotated support tree
#'   (`.raxml.support`) to carry support values through into the result.
#' @param constraint_tree An `ape` `phylo` object, or a path to a Newick file, holding the topology
#'   passed to `RAxML-NG --tree-constraint`. Terminals absent from `tree` (collapsed as identical
#'   during parsing) are dropped before comparison.
#' @return A `data.frame` with one row per internal node: `node` (index in the `ape` numbering),
#'   `n_tips` (size of the smaller side of the bipartition), `constrained` (logical) and `support`
#'   (numeric, `NA` when the tree carries no node labels).
#' @examples
#' \dontrun{
#' nodes <- classify_constrained_nodes(
#'   tree            = "7_Phylogenetics/cactus_support_fbp.raxml.support",
#'   constraint_tree = "7_Phylogenetics/cactus_constraints.tree"
#' )
#' table(nodes$constrained)
#' summary(nodes$support[!nodes$constrained])
#' }
#' @export
classify_constrained_nodes <- function(tree, constraint_tree) {
  if (is.character(tree)) tree <- ape::read.tree(tree)
  if (is.character(constraint_tree)) constraint_tree <- ape::read.tree(constraint_tree)

  tip_universe <- tree$tip.label
  ref_tip <- sort(tip_universe)[[1L]]

  constrained_keys <- stats::na.omit(.bipartition_keys(constraint_tree, tip_universe, ref_tip))
  parts <- ape::prop.part(tree)
  if (length(parts) != tree$Nnode) {
    stop("prop.part() returned ", length(parts), " clades for ", tree$Nnode,
         " internal nodes; node indexing cannot be assumed.", call. = FALSE)
  }
  keys <- .bipartition_keys(tree, tip_universe, ref_tip)

  support <- rep(NA_real_, tree$Nnode)
  if (!is.null(tree$node.label)) {
    support <- suppressWarnings(as.numeric(tree$node.label))
  }

  n_tips <- vapply(parts, function(idx) {
    k <- length(idx)
    min(k, length(tip_universe) - k)
  }, numeric(1))

  data.frame(
    node        = seq_len(tree$Nnode) + ape::Ntip(tree),
    n_tips      = n_tips,
    constrained = !is.na(keys) & keys %in% constrained_keys,
    support     = support,
    stringsAsFactors = FALSE
  )
}

#' Audit the Nodes a Calibration Table Addresses
#'
#' For every row of a calibration table, resolves the node its terminals address in the reference
#' topology and reports whether that node was imposed by the topological constraint and what support
#' it carries. This is the check that has to pass before a chronogram is interpreted: a bound placed
#' on a constrained node dates a node the analysis assumed, and a bound placed on a weakly supported
#' node propagates that uncertainty into every age downstream of it without recording that it did.
#'
#' @param calibrations A `data.frame` in the format of `inst/extdata/calibrations_bounds.csv`, with
#'   columns `mrca`, `column`, `value`, `min`, `max` and `used_in_analysis`.
#' @param constraints A `data.frame` in the format of `inst/extdata/cactus_constraints.csv`, used to
#'   translate a taxon-set name into terminals.
#' @param tree An `ape` `phylo` object, or a path to a Newick file, holding the reference topology.
#' @param constraint_tree An `ape` `phylo` object, or a path to a Newick file, holding the topology
#'   passed to `RAxML-NG --tree-constraint`.
#' @param support_trees Named list of annotated support trees (`phylo` objects or paths), one per
#'   metric, for example `list(fbp = "cactus_support_fbp.raxml.support", tbe = "...")`. One column is
#'   added per element. Defaults to an empty list.
#' @param active_only Logical. Restrict to rows with `used_in_analysis == TRUE`. Defaults to `TRUE`.
#' @return A `data.frame` with one row per calibration: `mrca`, `n_tips`, `node`, `constrained`,
#'   `is_root`, one support column per entry of `support_trees`, and `min` and `max`.
#' @examples
#' \dontrun{
#' audit_calibration_support(
#'   calibrations    = read.csv(system.file("extdata", "calibrations_bounds.csv",
#'                                          package = "PhyloCactus")),
#'   constraints     = read.csv(system.file("extdata", "cactus_constraints.csv",
#'                                          package = "PhyloCactus")),
#'   tree            = "7_Phylogenetics/ml_search/cactus_search.raxml.bestTree",
#'   constraint_tree = "7_Phylogenetics/cactus_constraints.tree",
#'   support_trees   = list(fbp = "7_Phylogenetics/cactus_support_fbp.raxml.support",
#'                          tbe = "7_Phylogenetics/cactus_support_tbe.raxml.support")
#' )
#' }
#' @export
audit_calibration_support <- function(calibrations, constraints, tree, constraint_tree,
                                      support_trees = list(), active_only = TRUE) {
  if (is.character(tree)) tree <- ape::read.tree(tree)
  if (is.character(constraint_tree)) constraint_tree <- ape::read.tree(constraint_tree)

  tip_universe <- tree$tip.label
  ref_tip <- sort(tip_universe)[[1L]]
  constrained_keys <- stats::na.omit(.bipartition_keys(constraint_tree, tip_universe, ref_tip))
  root_node <- ape::Ntip(tree) + 1L

  rows <- if (isTRUE(active_only)) {
    calibrations[calibrations$used_in_analysis == TRUE, , drop = FALSE]
  } else {
    calibrations
  }

  support_lookup <- lapply(support_trees, function(st) {
    if (is.character(st)) st <- ape::read.tree(st)
    keys <- .bipartition_keys(st, tip_universe, ref_tip)
    vals <- suppressWarnings(as.numeric(st$node.label))
    stats::setNames(vals, keys)
  })

  out <- lapply(seq_len(nrow(rows)), function(i) {
    row <- rows[i, ]
    tips <- calibration_tips(constraints, row$column, row$value, tip_universe)
    if (length(tips) < 2L) {
      base <- data.frame(mrca = row$mrca, n_tips = length(tips), node = NA_integer_,
                         constrained = NA, is_root = NA, stringsAsFactors = FALSE)
    } else {
      key <- .bipartition_key_of(tips, tip_universe, ref_tip)
      node <- ape::getMRCA(tree, tips)
      base <- data.frame(
        mrca        = row$mrca,
        n_tips      = length(tips),
        node        = node,
        constrained = !is.na(key) && key %in% constrained_keys,
        is_root     = identical(as.integer(node), as.integer(root_node)),
        stringsAsFactors = FALSE
      )
    }
    for (m in names(support_lookup)) {
      key <- if (length(tips) >= 2L) .bipartition_key_of(tips, tip_universe, ref_tip) else NA_character_
      base[[m]] <- if (is.na(key)) NA_real_ else unname(support_lookup[[m]][key])
    }
    base$min <- row$min
    base$max <- row$max
    base
  })

  do.call(rbind, out)
}

#' Summarise Free-Node Bootstrap Support by Clade Size
#'
#' Partitions the internal nodes of an annotated maximum-likelihood topology into constrained and
#' unconstrained splits via [classify_constrained_nodes()], optionally pairs each node with its
#' transfer bootstrap expectation (`TBE`) score matched by unrooted bipartition, excludes imposed
#' nodes and trivial zero-tip root splits, and tabulates median support and `FBP` frequency classes
#' across clade-size intervals.
#'
#' @param tree An `ape` `phylo` object, or a path to a Newick file carrying `FBP` support values
#'   (in percent, `0` to `100`) as internal node labels.
#' @param constraint_tree An `ape` `phylo` object, or a path to a Newick file holding the topology
#'   passed to `RAxML-NG --tree-constraint`.
#' @param tbe_tree Optional `ape` `phylo` object, or path to a Newick file carrying `TBE` node
#'   labels (as proportions, `0` to `1`) on the same topology. Matched to `tree` by canonical
#'   unrooted bipartition key. Defaults to `NULL`.
#' @param size_breaks Numeric vector of break points passed to [base::cut()] (`right = TRUE`,
#'   `include.lowest = TRUE`) on `n_tips` (the smaller side of each unrooted bipartition). Defaults
#'   to `c(2, 10, 50, 200, Inf)`.
#' @param size_labels Character vector of interval labels of length `length(size_breaks) - 1L`.
#'   Defaults to `c("2\u201310", "11\u201350", "51\u2013200", "> 200")`.
#' @return A `data.frame` with one row per size class followed by `"All free nodes"`, containing
#'   columns `size_class`, `nodes`, `median_fbp`, `n_fbp_ge90`, `n_fbp_70_89`, `n_fbp_lt70`,
#'   `median_tbe_raw`, and `median_tbe` (`median_tbe_raw` rounded half-up to three decimal places).
#' @examples
#' ml_file <- system.file("extdata", "phylocactus_ml_tree.tree", package = "PhyloCactus")
#' con_file <- system.file("extdata", "phylocactus_constraint_tree.tree", package = "PhyloCactus")
#' if (nzchar(ml_file) && nzchar(con_file)) {
#'   summarise_free_node_support(ml_file, con_file)
#' }
#' @export
summarise_free_node_support <- function(tree,
                                        constraint_tree,
                                        tbe_tree = NULL,
                                        size_breaks = c(2, 10, 50, 200, Inf),
                                        size_labels = c("2\u201310", "11\u201350", "51\u2013200", "> 200")) {
  if (is.character(tree)) tree <- ape::read.tree(tree)
  if (is.character(constraint_tree)) constraint_tree <- ape::read.tree(constraint_tree)

  cls <- classify_constrained_nodes(tree, constraint_tree)

  if (!is.null(tbe_tree)) {
    if (is.character(tbe_tree)) tbe_tree <- ape::read.tree(tbe_tree)
    tip_universe <- tree$tip.label
    ref_tip <- sort(tip_universe)[[1L]]
    ml_keys <- .bipartition_keys(tree, tip_universe, ref_tip)
    tbe_keys <- .bipartition_keys(tbe_tree, tip_universe, ref_tip)
    tbe_vals <- suppressWarnings(as.numeric(tbe_tree$node.label))
    idx <- match(ml_keys, tbe_keys)
    idx[is.na(ml_keys)] <- NA_integer_
    cls$tbe <- tbe_vals[idx]
  } else {
    cls$tbe <- rep(NA_real_, nrow(cls))
  }

  free <- cls[!cls$constrained & cls$n_tips > 0, , drop = FALSE]
  free$size_class <- cut(free$n_tips, breaks = size_breaks, labels = size_labels,
                         right = TRUE, include.lowest = TRUE)

  round_half_up3 <- function(x) {
    ifelse(is.na(x), NA_real_, floor(x * 1000 + 0.5 + 1e-9) / 1000)
  }

  summ_one <- function(d, label) {
    med_fbp <- if (nrow(d) == 0L || all(is.na(d$support))) NA_real_ else stats::median(d$support, na.rm = TRUE)
    med_tbe <- if (nrow(d) == 0L || all(is.na(d$tbe))) NA_real_ else stats::median(d$tbe, na.rm = TRUE)
    data.frame(
      size_class     = label,
      nodes          = nrow(d),
      median_fbp     = med_fbp,
      n_fbp_ge90     = sum(!is.na(d$support) & d$support >= 90),
      n_fbp_70_89    = sum(!is.na(d$support) & d$support >= 70 & d$support < 90),
      n_fbp_lt70     = sum(!is.na(d$support) & d$support < 70),
      median_tbe_raw = med_tbe,
      median_tbe     = round_half_up3(med_tbe),
      stringsAsFactors = FALSE
    )
  }

  rows <- c(
    lapply(size_labels, function(s) summ_one(free[!is.na(free$size_class) & free$size_class == s, , drop = FALSE], s)),
    list(summ_one(free, "All free nodes"))
  )
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Audit Non-Monophyletic Ingroup Genera on a Rooted Support Tree
#'
#' Roots a maximum-likelihood support topology on the designated outgroup clade via
#' [root_on_clade()], classifies internal splits against the topological constraint via
#' [classify_constrained_nodes()], identifies every ingroup genus sampled by two or more terminals
#' that does not form a clade, and distinguishes supported topological conflict (`FBP >= 70` on an
#' unconstrained contradicting node) from weakly supported bifurcations (`FBP < 70`) that collapse
#' into soft polytomies.
#'
#' @param tree An `ape` `phylo` object, or a path to a Newick file carrying `FBP` support values
#'   as internal node labels.
#' @param constraint_tree An `ape` `phylo` object, or a path to a Newick file holding the topology
#'   passed to `RAxML-NG --tree-constraint`.
#' @param single_locus_species Character vector of terminal names sampled by a single locus, used to
#'   re-evaluate monophyly after dropping single-locus terminals. Defaults to `character(0)`.
#' @param rooting_pattern Regular expression identifying the rooting outgroup terminals passed to
#'   [root_on_clade()]. Defaults to `"^(Talinum|Talinella)_"`.
#' @param outgroup_pattern Regular expression matching all non-ingroup terminals excluded from the
#'   genus audit. Defaults to `"^(Talinum|Talinella|Anacampseros|Grahamia|Talinopsis|Portulaca)_"`.
#' @param support_threshold Numeric `FBP` cutoff separating supported contradicting clades from
#'   weakly supported splits. Defaults to `70`.
#' @return A `data.frame` with one row per non-monophyletic ingroup genus and 12 columns: `genus`,
#'   `species_in_tree`, `fragments`, `single_locus`, `contradicting_clades`,
#'   `contradicting_FBP70_unconstrained`, `contradicting_constrained`, `max_FBP_contradicting`,
#'   `best_clade_size`, `best_clade_other_genera`, `without_single_locus`, and `reading`.
#' @examples
#' ml_file <- system.file("extdata", "phylocactus_ml_tree.tree", package = "PhyloCactus")
#' con_file <- system.file("extdata", "phylocactus_constraint_tree.tree", package = "PhyloCactus")
#' if (nzchar(ml_file) && nzchar(con_file)) {
#'   head(audit_nonmonophyletic_genera(ml_file, con_file))
#' }
#' @export
audit_nonmonophyletic_genera <- function(tree,
                                         constraint_tree,
                                         single_locus_species = character(0),
                                         rooting_pattern = "^(Talinum|Talinella)_",
                                         outgroup_pattern = "^(Talinum|Talinella|Anacampseros|Grahamia|Talinopsis|Portulaca)_",
                                         support_threshold = 70) {
  if (is.character(tree)) tree <- ape::read.tree(tree)
  if (is.character(constraint_tree)) constraint_tree <- ape::read.tree(constraint_tree)

  root_tips <- grep(rooting_pattern, tree$tip.label, value = TRUE)
  if (length(root_tips) == 0L) {
    stop("No terminals in `tree` matched `rooting_pattern` ('", rooting_pattern, "').", call. = FALSE)
  }
  rt <- root_on_clade(tree, root_tips)
  cls <- classify_constrained_nodes(rt, constraint_tree)
  sup <- suppressWarnings(as.numeric(rt$node.label))
  constrained <- cls$constrained

  n <- ape::Ntip(rt)
  outgroup <- union(root_tips, grep(outgroup_pattern, rt$tip.label, value = TRUE))
  ing <- setdiff(rt$tip.label, outgroup)
  genus_of <- function(x) sub("_.*$", "", x)
  gen <- genus_of(ing)
  tg <- table(gen)
  g2 <- names(tg[tg >= 2L])
  nonmono <- g2[!vapply(g2, function(g) ape::is.monophyletic(rt, ing[gen == g]), logical(1))]

  if (length(nonmono) == 0L) {
    return(data.frame(
      genus = character(0), species_in_tree = integer(0), fragments = integer(0),
      single_locus = integer(0), contradicting_clades = integer(0),
      contradicting_FBP70_unconstrained = integer(0), contradicting_constrained = integer(0),
      max_FBP_contradicting = numeric(0), best_clade_size = integer(0),
      best_clade_other_genera = character(0), without_single_locus = character(0),
      reading = character(0), stringsAsFactors = FALSE
    ))
  }

  single <- intersect(as.character(single_locus_species), rt$tip.label)
  rt_no_single <- if (length(single) > 0L) ape::drop.tip(rt, single) else rt

  clades <- lapply(seq_len(rt$Nnode) + n, function(nd) ape::extract.clade(rt, nd)$tip.label)
  size <- lengths(clades)
  contradicts <- function(G, C) any(G %in% C) && !all(G %in% C) && !all(C %in% G)
  fragments <- function(G) {
    pure <- which(vapply(clades, function(C) all(C %in% G), logical(1)))
    covered <- unique(unlist(clades[pure]))
    top <- pure[!vapply(pure, function(i) {
      any(vapply(pure, function(j) j != i && all(clades[[i]] %in% clades[[j]]), logical(1)))
    }, logical(1))]
    length(top) + length(setdiff(G, covered))
  }

  res <- do.call(rbind, lapply(nonmono, function(g) {
    G <- ing[gen == g]
    k <- which(vapply(clades, function(C) contradicts(G, C), logical(1)))
    ks <- k[!constrained[k] & !is.na(sup[k]) & sup[k] >= support_threshold]
    ku <- k[!constrained[k] & !is.na(sup[k])]
    b <- if (length(ku) > 0L) ku[order(-sup[ku], size[ku])][1L] else NA_integer_
    Gs <- setdiff(G, single)
    other_gen <- if (is.na(b)) {
      ""
    } else {
      paste(names(sort(table(genus_of(setdiff(clades[[b]], G))), decreasing = TRUE)), collapse = ";")
    }
    no_single_status <- if (length(Gs) < 2L) {
      "fewer than 2 species"
    } else if (ape::is.monophyletic(rt_no_single, Gs)) {
      "monophyletic"
    } else {
      "not monophyletic"
    }
    data.frame(
      genus                             = g,
      species_in_tree                   = length(G),
      fragments                         = fragments(G),
      single_locus                      = sum(G %in% single),
      contradicting_clades              = length(k),
      contradicting_FBP70_unconstrained = length(ks),
      contradicting_constrained         = sum(constrained[k]),
      max_FBP_contradicting             = if (is.na(b)) NA_real_ else sup[b],
      best_clade_size                   = if (is.na(b)) NA_integer_ else size[b],
      best_clade_other_genera           = other_gen,
      without_single_locus              = no_single_status,
      stringsAsFactors                  = FALSE
    )
  }))

  thr_lbl <- format(support_threshold, trim = TRUE)
  res$reading <- ifelse(
    res$contradicting_constrained > 0L,
    "contradicted by a constrained clade",
    ifelse(
      res$contradicting_FBP70_unconstrained > 0L,
      paste0("contradicted by a supported clade (FBP >= ", thr_lbl, ")"),
      paste0("only by nodes under FBP ", thr_lbl, " (compatible once they are collapsed)")
    )
  )
  res <- res[order(res$reading, -res$species_in_tree, res$genus), ]
  rownames(res) <- NULL
  res
}
