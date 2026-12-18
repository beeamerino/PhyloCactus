#' Collapse Weakly Supported Nodes into Soft Polytomies
#'
#' Internal helper used by `integrate_publication_tree()`. Normalizes node support labels to a
#' 0-1 scale (support values stored as 0-100 percentages, e.g. RAxML-NG's default TBE/FBP output,
#' are detected and divided by 100; values already on a 0-1 scale are left unchanged), then collapses
#' every internal node whose support falls below `collapse_cutoff` into a soft polytomy by zeroing its
#' incident edge length and applying `ape::di2multi()`. Extracted as a standalone, independently
#' testable package-internal function (previously inline code inside `integrate_publication_tree()`).
#'
#' @param ml_tree A `phylo` object with numeric (or percentage) support values in `node.label`.
#' @param collapse_cutoff Numeric. Support threshold (0-1 scale) below which a node is collapsed. Defaults to `0.70`.
#' @return A `phylo` object with weakly supported nodes collapsed into soft polytomies.
#' @noRd
.collapse_weak_support_nodes <- function(ml_tree, collapse_cutoff = 0.70) {
  # Set supports numeric
  supp_vals <- suppressWarnings(as.numeric(ml_tree$node.label))
  if (any(!is.na(supp_vals)) && max(supp_vals, na.rm = TRUE) > 1.0) {
    supp_vals <- supp_vals / 100
  }

  # Nodes with a missing or non-numeric support label must not be silently treated as
  # well-supported: `which(NA < collapse_cutoff)` would otherwise exclude them from
  # collapsing by default. Flag them explicitly instead.
  if (any(is.na(supp_vals))) {
    warning(sum(is.na(supp_vals)), " internal node(s) have a missing or non-numeric support ",
            "label and cannot be evaluated against collapse_cutoff = ", collapse_cutoff,
            "; these nodes will NOT be collapsed regardless of their true support.", call. = FALSE)
  }

  # Identify nodes below cutoff support (FBP)
  nodes_to_collapse <- which(supp_vals < collapse_cutoff) + ape::Ntip(ml_tree)

  # Dynamic editorial collapse (collapses weak nodes)
  collapse_tree <- ml_tree
  for (nd in nodes_to_collapse) {
    edge_idx <- which(collapse_tree$edge[, 2] == nd)
    if (length(edge_idx) == 1 && !is.null(collapse_tree$edge.length)) {
      collapse_tree$edge.length[edge_idx] <- 0
    }
  }

  collapsed_ml <- ape::di2multi(collapse_tree, tol = 1e-10)
  collapsed_ml <- ape::collapse.singles(collapsed_ml)

  # ape::is.rooted() infers rootedness from the root's out-degree: a root left with
  # exactly 2 children reads as rooted, but collapsing a node that sits directly under
  # the root (as above) can leave the root with 3+ children. ape then reinterprets that
  # as an ordinary unrooted trichotomy rather than a soft polytomy, so ape::is.binary()
  # silently reports the tree as still fully resolved. An explicit (zero-length)
  # root.edge keeps the tree's rootedness (and therefore the polytomy) unambiguous.
  if (!ape::is.rooted(collapsed_ml)) {
    collapsed_ml$root.edge <- 0
  }

  collapsed_ml
}

#' Read a Tree Written Either in Newick or in NEXUS
#'
#' `TreeAnnotator` writes the summary chronogram in NEXUS, and `ape::read.tree()` does not read
#' NEXUS. The same fall-through already exists in `publish_run_outputs.R`; it is kept here so that
#' any function reading a pipeline tree accepts both formats, including the one the pipeline itself
#' distributes.
#'
#' @param path Character. Path to a tree file in either format.
#' @return An object of class `phylo`.
#' @noRd
.read_tree_any <- function(path) {
  tr <- tryCatch(ape::read.tree(path), error = function(e) NULL)
  if (is.null(tr) || !inherits(tr, "phylo")) tr <- ape::read.nexus(path)
  tr
}

#' Format a clade bar label with italicized genus names and terminal count (n) as plotmath
#' @noRd
.integrator_clade_label_expr <- function(label_str, n_tips) {
  quote_text <- function(s) paste0('"', gsub('"', '\\"', s, fixed = TRUE), '"')
  is_genus_tok <- function(tok) {
    !(tok %in% c("Outgroup")) && !grepl("(aceae|oideae|eae|inae| clade)$|^[A-Z]{2,}$|^[Cc]ore ", tok)
  }
  toks <- trimws(strsplit(as.character(label_str), ",", fixed = TRUE)[[1]])
  pieces <- vapply(toks, function(tk) {
    if (is_genus_tok(tk)) paste0("italic(", quote_text(tk), ")") else quote_text(tk)
  }, character(1))
  joined <- pieces[1]
  if (length(pieces) > 1L) {
    for (j in 2:length(pieces)) joined <- paste0(joined, ' * ", " * ', pieces[j])
  }
  paste0(joined, " * ", quote_text(paste0(" (", n_tips, ")")))
}

#' Deterministic minimum-spacing solver for right-hand clade labels
#' @noRd
.integrator_solve_label_spacing <- function(y_orig, min_gap, anchor_idx = integer(0), lo = 1, hi = 100) {
  n <- length(y_orig)
  if (n <= 1L) return(y_orig)
  y <- y_orig
  has_anchor <- length(anchor_idx) == 1L && !is.na(anchor_idx) && anchor_idx >= 1L && anchor_idx <= n
  for (iter in seq_len(250L)) {
    moved <- FALSE
    if (has_anchor) {
      y[anchor_idx] <- y_orig[anchor_idx]
      if (anchor_idx < n) {
        for (k in anchor_idx:(n - 1L)) {
          if (y[k + 1L] - y[k] < min_gap) { y[k + 1L] <- y[k] + min_gap; moved <- TRUE }
        }
      }
      if (anchor_idx > 1L) {
        for (k in anchor_idx:2L) {
          if (y[k] - y[k - 1L] < min_gap) { y[k - 1L] <- y[k] - min_gap; moved <- TRUE }
        }
      }
    }
    for (k in seq_len(n - 1L)) {
      if (y[k + 1L] - y[k] < min_gap) {
        mid <- (y[k + 1L] + y[k]) / 2
        if (has_anchor && k == anchor_idx) {
          y[k + 1L] <- y[k] + min_gap
        } else if (has_anchor && k + 1L == anchor_idx) {
          y[k] <- y[k + 1L] - min_gap
        } else {
          y[k] <- mid - min_gap / 2
          y[k + 1L] <- mid + min_gap / 2
        }
        moved <- TRUE
      }
    }
    if (y[1L] < lo) {
      y[1L] <- lo
      for (k in 2:n) y[k] <- max(y[k], y[k - 1L] + min_gap)
    }
    if (y[n] > hi) {
      y[n] <- hi
      for (k in (n - 1L):1L) y[k] <- min(y[k], y[k + 1L] - min_gap)
    }
    if (!moved) break
  }
  y
}

#' Map support and constraint classes onto internal nodes of a target topology
#' @noRd
.integrator_node_classes <- function(target_phy, ml_tree, constraint_tree = NULL, node_min_tips = 10L) {
  sup_levels <- c("FBP >= 90", "FBP 70 to 89", "FBP < 70", "Fixed by constraint tree")
  if (ape::Nnode(target_phy) == 0L || ape::Ntip(target_phy) < 4L) {
    return(data.frame(node = integer(0), class = factor(character(0), levels = sup_levels)))
  }

  ml_norm <- ml_tree
  if (!is.null(ml_norm$node.label)) {
    sv <- suppressWarnings(as.numeric(ml_norm$node.label))
    if (any(!is.na(sv)) && max(sv, na.rm = TRUE) <= 1.0) sv <- sv * 100
    ml_norm$node.label <- as.character(sv)
  }

  cls <- if (!is.null(constraint_tree) && inherits(constraint_tree, "phylo") &&
             length(intersect(ml_norm$tip.label, constraint_tree$tip.label)) >= 4L) {
    tryCatch(classify_constrained_nodes(ml_norm, constraint_tree), error = function(e) NULL)
  } else {
    NULL
  }

  ref <- sort(target_phy$tip.label)[1L]
  canon <- function(s, all_tips) {
    s <- intersect(s, all_tips)
    if (ref %in% s) s <- setdiff(all_tips, s)
    if (length(s) < 2L || length(s) > length(all_tips) - 2L) return(NA_character_)
    paste(sort(s), collapse = "|")
  }

  if (is.null(cls)) {
    ml_sets <- ape::prop.part(ml_norm)
    ml_lab <- attr(ml_sets, "labels")
    sv <- if (!is.null(ml_norm$node.label)) suppressWarnings(as.numeric(ml_norm$node.label)) else rep(NA_real_, ml_norm$Nnode)
    cls <- data.frame(
      node = seq_len(ml_norm$Nnode) + ape::Ntip(ml_norm),
      constrained = FALSE,
      support = sv,
      key = vapply(ml_sets, function(ix) canon(ml_lab[ix], target_phy$tip.label), character(1)),
      stringsAsFactors = FALSE
    )
  } else {
    ml_sets <- ape::prop.part(ml_norm)
    ml_lab <- attr(ml_sets, "labels")
    cls$key <- vapply(ml_sets, function(ix) canon(ml_lab[ix], target_phy$tip.label), character(1))
  }

  t_sets <- ape::prop.part(target_phy)
  t_lab <- attr(t_sets, "labels")
  ch_nodes <- seq_len(target_phy$Nnode) + ape::Ntip(target_phy)
  n_desc <- lengths(t_sets)
  t_keys <- vapply(t_sets, function(ix) canon(t_lab[ix], target_phy$tip.label), character(1))

  m <- match(t_keys, cls$key)
  cl_chr <- ifelse(
    is.na(m), NA_character_,
    ifelse(cls$constrained[m], "Fixed by constraint tree",
    ifelse(is.na(cls$support[m]), NA_character_,
    ifelse(cls$support[m] >= 90, "FBP >= 90",
    ifelse(cls$support[m] >= 70, "FBP 70 to 89", "FBP < 70"))))
  )
  eff_min <- if (ape::Ntip(target_phy) >= 30L) as.integer(node_min_tips) else 2L
  cl_chr[n_desc < eff_min] <- NA_character_

  data.frame(
    node = ch_nodes,
    class = factor(cl_chr, levels = sup_levels),
    stringsAsFactors = FALSE
  )
}

#' Compute collision-free right-hand clade bars and labels for a ggtree plot
#' @noRd
.integrator_clade_bars <- function(p_base, phy, constraints_tbl, group_min_tips = 10L) {
  if (is.null(constraints_tbl) || !is.data.frame(constraints_tbl)) return(NULL)
  req_cols <- c("Genus", "Specie_name", "Clade", "Subfam", "Family",
                "Annot_level_1", "Annot_level_2", "Annot_level_3", "Annot_level_4")
  if (!all(req_cols %in% names(constraints_tbl))) return(NULL)
  matched_tips <- intersect(phy$tip.label, standardize_taxon(constraints_tbl$Specie_name))
  if (length(matched_tips) < 4L) return(NULL)

  eff_min <- if (ape::Ntip(phy) >= 50L) as.integer(group_min_tips) else 2L
  reg <- tryCatch(
    build_annotation_registry(tree = phy, constraints_tbl = constraints_tbl, supp_level4_min_tips = min(3L, eff_min)),
    error = function(e) NULL
  )
  if (is.null(reg)) return(NULL)

  groups <- as.data.frame(reg$level_4_supp)
  if (nrow(groups) > 0L) {
    groups <- groups[groups$n_tips_target >= eff_min, c("label", "node", "n_tips_target"), drop = FALSE]
  } else {
    groups <- data.frame(label = character(0), node = integer(0), n_tips_target = integer(0), stringsAsFactors = FALSE)
  }

  extra_groups <- c(Blossfeldia = "Blossfeldia", Maihuenioideae = "Maihuenia")
  for (g in names(extra_groups)) {
    if (!(g %in% groups$label)) {
      tips_g <- grep(paste0("^", extra_groups[[g]], "_"), phy$tip.label, value = TRUE)
      if (length(tips_g) >= 1L) {
        is_mono_g <- length(tips_g) == 1L || ape::is.monophyletic(phy, tips_g)
        if (is_mono_g) {
          node_g <- if (length(tips_g) == 1L) match(tips_g, phy$tip.label) else ape::getMRCA(phy, tips_g)
          groups <- rbind(groups, data.frame(label = g, node = node_g, n_tips_target = length(tips_g), stringsAsFactors = FALSE))
        }
      }
    }
  }

  bar_rows <- list()
  for (i in seq_len(nrow(groups))) {
    nd <- groups$node[i]
    tips_i <- if (nd <= ape::Ntip(phy)) phy$tip.label[nd] else ape::extract.clade(phy, nd)$tip.label
    y_i <- p_base$data$y[p_base$data$isTip & p_base$data$label %in% tips_i]
    if (length(y_i) > 0L) {
      bar_rows[[length(bar_rows) + 1L]] <- data.frame(
        y0 = min(y_i),
        y1 = max(y_i),
        expr = .integrator_clade_label_expr(groups$label[i], groups$n_tips_target[i]),
        group = groups$label[i],
        stringsAsFactors = FALSE
      )
    }
  }

  groups_all <- do.call(rbind, lapply(c("level_1", "level_2", "level_3"), function(l) {
    df_l <- as.data.frame(reg[[l]])
    if (nrow(df_l) > 0L) df_l[, c("label", "node"), drop = FALSE] else NULL
  }))
  if (!is.null(groups_all) && "Cactaceae" %in% groups_all$label) {
    cact_node <- groups_all$node[groups_all$label == "Cactaceae"][1L]
    out_tips <- setdiff(phy$tip.label, ape::extract.clade(phy, cact_node)$tip.label)
    if (length(out_tips) > 0L) {
      yo <- sort(p_base$data$y[p_base$data$isTip & p_base$data$label %in% out_tips])
      if (length(yo) > 0L) {
        runs <- split(yo, cumsum(c(1, diff(yo) != 1)))
        for (r in runs) {
          bar_rows[[length(bar_rows) + 1L]] <- data.frame(
            y0 = min(r),
            y1 = max(r),
            expr = .integrator_clade_label_expr("Outgroup", length(r)),
            group = "Outgroup",
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }

  if (length(bar_rows) == 0L) return(NULL)
  gd <- do.call(rbind, bar_rows)
  gd$ymid <- (gd$y0 + gd$y1) / 2
  gd <- gd[order(gd$ymid), , drop = FALSE]
  gd$bar_y0 <- gd$y0
  gd$bar_y1 <- gd$y1

  i_op <- which(gd$group == "Opuntieae")
  i_ma <- which(gd$group == "Maihuenioideae")
  i_bl <- which(gd$group == "Blossfeldia")
  if (length(i_op) == 1L && length(i_ma) == 1L && length(i_bl) == 1L) {
    gd$bar_y1[i_op] <- gd$y1[i_op] - 0.7
    gd$bar_y0[i_ma] <- gd$bar_y1[i_op] + 1.1
    gd$bar_y1[i_ma] <- gd$bar_y0[i_ma] + 1.8
    gd$bar_y0[i_bl] <- gd$bar_y1[i_ma] + 1.0
    gd$bar_y1[i_bl] <- gd$bar_y0[i_bl] + 1.8
  } else {
    tiny <- which((gd$bar_y1 - gd$bar_y0) < 0.8)
    for (idx in tiny) {
      gd$bar_y0[idx] <- gd$ymid[idx] - 0.5
      gd$bar_y1[idx] <- gd$ymid[idx] + 0.5
    }
  }

  n_tips <- ape::Ntip(phy)
  min_dy <- max(1.2, n_tips * 0.0145)
  anchor <- which(gd$group == "Blossfeldia")
  gd$ylab <- .integrator_solve_label_spacing(
    gd$ymid,
    min_gap = min_dy,
    anchor_idx = if (length(anchor) == 1L) anchor else integer(0),
    lo = max(1, n_tips * 0.008),
    hi = max(2, n_tips * 0.995)
  )
  rownames(gd) <- NULL
  gd
}

#' Render Final Publication Figures and Registry
#'
#' Maps statistical support values (Felsenstein Bootstrap Proportions, FBP) and topological
#' constraint status onto internal nodes of the maximum-likelihood phylogeny and the dated summary
#' chronogram. Weakly supported nodes below `collapse_cutoff` are collapsed into soft polytomies in
#' the maximum-likelihood tree, right-hand clade bars display non-overlapping group names with
#' italicized genus names and `(n)` terminal counts when taxonomic annotations are available, and
#' the chronogram includes an uncoloured geological epoch strip above an `Age (Ma)` axis every `5 Ma`.
#'
#' @param ml_support_tree_path Character. Best ML support tree path.
#' @param summary_chronogram_path Character. Chronogram path (Newick or `TreeAnnotator` NEXUS with HPD annotations).
#' @param constraints_path Optional character path (or data frame) for `cactus_constraints.csv`
#'   (or a constraint tree file if a `.tree`/`.tre` path is supplied). When `NULL`, uses the
#'   distributed `cactus_constraints.csv` if its terminals match the input phylogeny.
#' @param out_dir Character. Publication figures directory.
#' @param collapse_cutoff Numeric. Felsenstein Bootstrap Proportion (FBP) threshold below which weakly
#'   supported nodes are collapsed into soft polytomies (`0.0` to `1.0`; default `0.70`, collapsing
#'   `840` of `1,171` free nodes in the reference dataset).
#' @param constraint_tree_path Optional character path to the topological constraint tree
#'   (`cactus_constraints.tree`) used to distinguish constrained nodes (`Fixed by constraint tree`)
#'   from estimated bootstrap support classes.
#' @param node_min_tips Integer. Minimum descendant terminal count for plotting internal node support
#'   circles on large trees (`>= 30` tips). Defaults to `10L`.
#' @param group_min_tips Integer. Minimum terminal count for level-4 right-hand clade bars on large
#'   trees (`>= 50` tips). Defaults to `10L`.
#' @return A data frame listing exported figure files and threshold parameters.
#' @examples
#' # Needs the folders of a run
#' \dontrun{
#' integrate_publication_tree("cactus_support.raxml.support", "dated_summary_hpd.tree",
#'                            out_dir = "9_Visualization")
#' }
#' @export
integrate_publication_tree <- function(ml_support_tree_path,
                                       summary_chronogram_path,
                                       constraints_path = NULL,
                                       out_dir,
                                       collapse_cutoff = 0.70,
                                       constraint_tree_path = NULL,
                                       node_min_tips = 10L,
                                       group_min_tips = 10L) {
  ml_tree <- .read_tree_any(ml_support_tree_path)
  chrono_phy <- .read_tree_any(summary_chronogram_path)

  chrono_td <- NULL
  has_hpd <- FALSE
  if (requireNamespace("treeio", quietly = TRUE)) {
    hdr_lines <- tryCatch(readLines(summary_chronogram_path, n = 25L, warn = FALSE), error = function(e) character(0))
    if (any(grepl("(?i)^#NEXUS", trimws(hdr_lines)))) {
      chrono_td <- tryCatch(treeio::read.beast(summary_chronogram_path), error = function(e) NULL)
      if (!is.null(chrono_td)) {
        td_tbl <- tryCatch(tidytree::as_tibble(chrono_td), error = function(e) NULL)
        has_hpd <- !is.null(td_tbl) && ("height_0.95_HPD" %in% names(td_tbl))
      }
    }
  }

  constraints_tbl <- NULL
  if (is.data.frame(constraints_path)) {
    constraints_tbl <- constraints_path
  } else if (is.character(constraints_path) && length(constraints_path) == 1L && nzchar(constraints_path) && file.exists(constraints_path)) {
    if (grepl("\\.csv$", constraints_path, ignore.case = TRUE)) {
      constraints_tbl <- tryCatch(utils::read.csv(constraints_path, stringsAsFactors = FALSE), error = function(e) NULL)
    } else if (is.null(constraint_tree_path)) {
      constraint_tree_path <- constraints_path
    }
  }
  if (is.null(constraints_tbl)) {
    ext_csv <- system.file("extdata", "cactus_constraints.csv", package = "PhyloCactus")
    if (nzchar(ext_csv) && file.exists(ext_csv)) {
      cand_tbl <- tryCatch(utils::read.csv(ext_csv, stringsAsFactors = FALSE), error = function(e) NULL)
      if (!is.null(cand_tbl) && "Specie_name" %in% names(cand_tbl) &&
          length(intersect(chrono_phy$tip.label, standardize_taxon(cand_tbl$Specie_name))) >= 4L) {
        constraints_tbl <- cand_tbl
      }
    }
  }

  constraint_tree <- NULL
  if (is.character(constraint_tree_path) && length(constraint_tree_path) == 1L &&
      nzchar(constraint_tree_path) && file.exists(constraint_tree_path)) {
    constraint_tree <- tryCatch(.read_tree_any(constraint_tree_path), error = function(e) NULL)
  } else {
    sibling_con <- file.path(dirname(ml_support_tree_path), "cactus_constraints.tree")
    ext_con <- system.file("extdata", "phylocactus_constraint_tree.tree", package = "PhyloCactus")
    for (cp in c(sibling_con, ext_con)) {
      if (nzchar(cp) && file.exists(cp)) {
        cand_tr <- tryCatch(.read_tree_any(cp), error = function(e) NULL)
        if (!is.null(cand_tr) && length(intersect(ml_tree$tip.label, cand_tr$tip.label)) >= 4L) {
          constraint_tree <- cand_tr
          break
        }
      }
    }
  }

  collapsed_ml <- .collapse_weak_support_nodes(ml_tree, collapse_cutoff = collapse_cutoff)

  sup_pal <- phylocactus_colours("support")
  support_cols <- c(
    "FBP >= 90"                = sup_pal[[">= 90"]],
    "FBP 70 to 89"             = sup_pal[["70-89"]],
    "FBP < 70"                 = sup_pal[["< 70"]],
    "Fixed by constraint tree" = sup_pal[["Constrained"]]
  )
  col_text <- phylocactus_colours("neutral")[["text"]]
  col_hpd <- phylocactus_colours("neutral")[["line"]]
  support_title <- "Node support and constraint"

  leg_dummy <- data.frame(
    x = rep(NA_real_, length(support_cols)),
    y = rep(NA_real_, length(support_cols)),
    class = factor(names(support_cols), levels = names(support_cols))
  )

  # ---- 1. Maximum-likelihood phylogeny (weak nodes collapsed into soft polytomies) ----
  ml_ch <- .integrator_node_classes(collapsed_ml, ml_tree, constraint_tree = constraint_tree, node_min_tips = node_min_tips)
  p_ml_base <- ggtree::ggtree(collapsed_ml, layout = "rectangular", linewidth = 0.22, colour = col_text)
  p_ml_base$data$class <- ml_ch$class[match(p_ml_base$data$node, ml_ch$node)]
  xmax_ml <- max(p_ml_base$data$x, na.rm = TRUE)
  if (!is.finite(xmax_ml) || xmax_ml <= 0) xmax_ml <- 1
  gd_ml <- .integrator_clade_bars(p_ml_base, collapsed_ml, constraints_tbl, group_min_tips = group_min_tips)

  p_ml <- p_ml_base +
    ggplot2::geom_point(
      data = function(d) d[!d$isTip & !is.na(d$class), , drop = FALSE],
      ggplot2::aes(x = .data$x, y = .data$y, fill = .data$class),
      shape = 21, colour = col_text, size = 1.4, stroke = 0.28, inherit.aes = FALSE
    ) +
    ggplot2::geom_point(
      data = leg_dummy,
      ggplot2::aes(x = .data$x, y = .data$y, fill = .data$class),
      shape = 21, colour = col_text, size = 2.4, stroke = 0.35, na.rm = TRUE, inherit.aes = FALSE
    ) +
    ggplot2::scale_fill_manual(
      values = support_cols,
      breaks = names(support_cols),
      limits = names(support_cols),
      name = support_title,
      drop = FALSE,
      guide = ggplot2::guide_legend(override.aes = list(size = 2.5, stroke = 0.35))
    )

  if (!is.null(gd_ml) && nrow(gd_ml) > 0L) {
    bar_off_ml <- xmax_ml * 0.018
    lab_off_ml <- xmax_ml * 0.032
    p_ml <- p_ml +
      ggplot2::geom_segment(
        data = gd_ml,
        ggplot2::aes(x = xmax_ml + bar_off_ml, xend = xmax_ml + bar_off_ml,
                     y = .data$bar_y0, yend = .data$bar_y1),
        colour = col_text, linewidth = 0.55, inherit.aes = FALSE
      ) +
      ggplot2::geom_text(
        data = gd_ml,
        ggplot2::aes(x = xmax_ml + lab_off_ml, y = .data$ylab, label = .data$expr),
        hjust = 0, size = 2.55, colour = col_text, parse = TRUE, inherit.aes = FALSE
      ) +
      ggplot2::coord_cartesian(
        xlim = c(0, xmax_ml),
        ylim = c(0, ape::Ntip(collapsed_ml) + max(2, ape::Ntip(collapsed_ml) * 0.012)),
        clip = "off"
      )
    right_margin_ml <- 45
  } else if (ape::Ntip(collapsed_ml) <= 120L) {
    p_ml <- p_ml + ggtree::geom_tiplab(size = 2.2, colour = col_text, fontface = "italic")
    right_margin_ml <- 25
  } else {
    right_margin_ml <- 12
  }

  p_ml <- p_ml +
    ggtree::theme_tree() +
    ggplot2::theme(
      legend.position = c(0.015, 0.99),
      legend.justification = c(0, 1),
      legend.background = ggplot2::element_rect(fill = "white", colour = NA),
      legend.title = ggplot2::element_text(face = "bold", size = 8.5, colour = col_text),
      legend.text = ggplot2::element_text(size = 8.2, colour = col_text),
      plot.margin = ggplot2::margin(4, right_margin_ml, 4, 6, "mm")
    )

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  pdf_file <- file.path(out_dir, "Figure_1_ML_Collapsed.pdf")
  ggplot2::ggsave(
    filename = pdf_file,
    plot = p_ml,
    width = 8.5,
    height = 11,
    device = grDevices::pdf,
    bg = "white"
  )

  # ---- 2. Dated summary chronogram with geological epochs strip and Age (Ma) axis ----
  ch_classes <- .integrator_node_classes(chrono_phy, ml_tree, constraint_tree = constraint_tree, node_min_tips = node_min_tips)
  chrono_input <- if (!is.null(chrono_td)) chrono_td else chrono_phy
  p_ch_base <- ggtree::ggtree(chrono_input, layout = "rectangular", linewidth = 0.22, colour = col_text)
  p_ch_base$data$class <- ch_classes$class[match(p_ch_base$data$node, ch_classes$node)]

  xmax <- max(p_ch_base$data$x, na.rm = TRUE)
  if (!is.finite(xmax) || xmax <= 0) xmax <- 1
  n_tips_ch <- ape::Ntip(chrono_phy)
  gd_ch <- .integrator_clade_bars(p_ch_base, chrono_phy, constraints_tbl, group_min_tips = group_min_tips)

  x_left_ma <- max(5, ceiling((xmax + 0.5) / 5) * 5, xmax + 0.5)
  if (xmax >= 58 && xmax <= 61) x_left_ma <- 61.0
  x_min <- xmax - x_left_ma

  epochs_all <- data.frame(
    name = c("Cretaceous", "Paleoc.", "Eocene", "Oligocene", "Miocene", "Plio.-Pleis."),
    a_hi = c(145.0, 66.0, 56.0, 33.9, 23.03, 5.33),
    a_lo = c(66.0,  56.0, 33.9, 23.03, 5.33, 0.0),
    stringsAsFactors = FALSE
  )
  epochs <- epochs_all[epochs_all$a_lo < x_left_ma, , drop = FALSE]
  epochs$a_hi <- pmin(epochs$a_hi, x_left_ma)
  epochs <- epochs[(epochs$a_hi - epochs$a_lo) > 0.2, , drop = FALSE]
  epochs$xmin <- xmax - epochs$a_hi
  epochs$xmax <- xmax - epochs$a_lo
  epochs$xmid <- (epochs$xmin + epochs$xmax) / 2

  ep_gap <- max(0.5, n_tips_ch * 0.0115)
  ep_h <- max(1.0, n_tips_ch * 0.0345)
  ep_y1 <- -ep_gap
  ep_y0 <- ep_y1 - ep_h

  p_chrono <- p_ch_base
  if (isTRUE(has_hpd)) {
    p_chrono <- p_chrono + ggtree::geom_range(
      range = "height_0.95_HPD",
      colour = col_hpd,
      alpha = 0.40,
      linewidth = 0.55
    )
  }
  p_chrono <- p_chrono +
    ggplot2::geom_point(
      data = function(d) d[!d$isTip & !is.na(d$class), , drop = FALSE],
      ggplot2::aes(x = .data$x, y = .data$y, fill = .data$class),
      shape = 21, colour = col_text, size = 1.4, stroke = 0.28, inherit.aes = FALSE
    ) +
    ggplot2::geom_point(
      data = leg_dummy,
      ggplot2::aes(x = .data$x, y = .data$y, fill = .data$class),
      shape = 21, colour = col_text, size = 2.4, stroke = 0.35, na.rm = TRUE, inherit.aes = FALSE
    ) +
    ggplot2::scale_fill_manual(
      values = support_cols,
      breaks = names(support_cols),
      limits = names(support_cols),
      name = support_title,
      drop = FALSE,
      guide = ggplot2::guide_legend(override.aes = list(size = 2.5, stroke = 0.35))
    )

  if (!is.null(gd_ch) && nrow(gd_ch) > 0L) {
    bar_off <- max(0.2, xmax * 0.0165)
    lab_off <- max(0.35, xmax * 0.030)
    p_chrono <- p_chrono +
      ggplot2::geom_segment(
        data = gd_ch,
        ggplot2::aes(x = xmax + bar_off, xend = xmax + bar_off,
                     y = .data$bar_y0, yend = .data$bar_y1),
        colour = col_text, linewidth = 0.55, inherit.aes = FALSE
      ) +
      ggplot2::geom_text(
        data = gd_ch,
        ggplot2::aes(x = xmax + lab_off, y = .data$ylab, label = .data$expr),
        hjust = 0, size = 2.55, colour = col_text, parse = TRUE, inherit.aes = FALSE
      )
    right_margin_ch <- 45
  } else if (n_tips_ch <= 120L) {
    p_chrono <- p_chrono + ggtree::geom_tiplab(size = 2.2, colour = col_text, fontface = "italic")
    right_margin_ch <- 25
  } else {
    right_margin_ch <- 12
  }

  if (nrow(epochs) > 0L) {
    p_chrono <- p_chrono +
      ggplot2::geom_rect(
        data = epochs,
        ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax, ymin = ep_y0, ymax = ep_y1),
        fill = "white", colour = col_text, linewidth = 0.25, inherit.aes = FALSE
      ) +
      ggplot2::geom_text(
        data = epochs,
        ggplot2::aes(x = .data$xmid, y = (ep_y0 + ep_y1) / 2, label = .data$name),
        size = 2.4, colour = col_text, inherit.aes = FALSE
      )
  }

  brk_age <- seq(0, floor(x_left_ma / 5) * 5, by = 5)
  p_chrono <- p_chrono +
    ggplot2::scale_x_continuous(
      name = "Age (Ma)",
      breaks = xmax - brk_age,
      labels = brk_age,
      expand = ggplot2::expansion(mult = c(0, 0))
    ) +
    ggplot2::coord_cartesian(
      xlim = c(x_min, xmax),
      ylim = c(ep_y0 - max(0.3, n_tips_ch * 0.004), n_tips_ch + max(2, n_tips_ch * 0.012)),
      clip = "off"
    ) +
    ggtree::theme_tree2() +
    ggplot2::theme(
      axis.line.x = ggplot2::element_line(colour = col_text, linewidth = 0.3),
      axis.ticks.x = ggplot2::element_line(colour = col_text, linewidth = 0.3),
      axis.text.x = ggplot2::element_text(size = 8.0, colour = col_text),
      axis.title.x = ggplot2::element_text(size = 9.0, face = "italic", colour = col_text,
                                           margin = ggplot2::margin(t = 4)),
      legend.position = c(0.015, 0.99),
      legend.justification = c(0, 1),
      legend.background = ggplot2::element_rect(fill = "white", colour = NA),
      legend.title = ggplot2::element_text(face = "bold", size = 8.5, colour = col_text),
      legend.text = ggplot2::element_text(size = 8.2, colour = col_text),
      plot.margin = ggplot2::margin(4, right_margin_ch, 4, 6, "mm")
    )

  pdf_chrono <- file.path(out_dir, "Figure_2_Chronogram_Dating.pdf")
  ggplot2::ggsave(
    filename = pdf_chrono,
    plot = p_chrono,
    width = 8.5,
    height = 11,
    device = grDevices::pdf,
    bg = "white"
  )

  return(data.frame(
    figure = c("Figure_1_ML", "Figure_2_Chrono"),
    path = c(pdf_file, pdf_chrono),
    cutoff_used = collapse_cutoff,
    stringsAsFactors = FALSE
  ))
}
