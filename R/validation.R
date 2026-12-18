#' @noRd
safe_drop_tip <- function(tree, tips_to_remove) {
  tips_to_remove <- intersect(tips_to_remove, tree$tip.label)
  if (length(tips_to_remove) == 0) return(tree)
  if (length(tips_to_remove) >= length(tree$tip.label)) {
    stop("Attempted to drop all tips from a tree. Check filtering logic.")
  }
  # Fix for ape::drop.tip bug with empty node labels
  if (length(tree$node.label) == 0) tree$node.label <- NULL

  ape::drop.tip(tree, tips_to_remove)
}

#' @noRd
safe_keep_tip <- function(tree, tips_to_keep) {
  tips_to_keep <- intersect(tips_to_keep, tree$tip.label)
  if (length(tips_to_keep) < 2) {
    stop("Fewer than 2 tips retained. Check filtering logic.")
  }
  safe_drop_tip(tree, setdiff(tree$tip.label, tips_to_keep))
}

#' Canonical non-trivial internal bipartitions of an unrooted tree
#' @noRd
.internal_bipartitions <- function(tr) {
  tr <- ape::unroot(tr)
  n <- length(tr$tip.label)
  if (n < 4L) return(character(0))
  pp <- ape::prop.part(tr)
  lab <- attr(pp, "labels")
  ref <- sort(lab)[1]
  k <- vapply(pp, function(i) {
    s <- lab[i]
    if (ref %in% s) s <- setdiff(lab, s)
    if (length(s) < 2L || length(s) > n - 2L) NA_character_ else paste(sort(s), collapse = "|")
  }, character(1))
  unique(stats::na.omit(k))
}

#' Compute Pairwise Tree-Distance Metric Across a List of Trees
#'
#' Internal helper used by `validate_phylogenies()`. For every pair of trees in `tree_list`,
#' prunes both trees down to their shared taxon set (skipping pairs sharing fewer than
#' `min_tips` taxa) and evaluates `FUN` on the pruned pair.
#'
#' @param tree_list Named list of `phylo` objects to compare pairwise.
#' @param FUN Function accepting two pruned `phylo` objects and a `normalize` argument
#'   (e.g. `phangorn::RF.dist`, `TreeDist::DifferentPhylogeneticInfo`).
#' @param min_tips Integer. Minimum number of shared tips required to evaluate a pair. Defaults to `4L`.
#' @return A list with `distance` (numeric distance matrix) and `common_n` (shared-taxon-count matrix).
#' @noRd
compute_pairwise_metric <- function(tree_list, FUN, min_tips = 4L) {
  n <- length(tree_list)
  out_dist <- matrix(NA_real_, n, n)
  out_n    <- matrix(NA_integer_, n, n)

  rownames(out_dist) <- colnames(out_dist) <- names(tree_list)
  rownames(out_n)    <- colnames(out_n)    <- names(tree_list)

  diag(out_dist) <- 0
  diag(out_n) <- sapply(tree_list, function(x) length(x$tip.label))

  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {
      t1 <- tree_list[[i]]
      t2 <- tree_list[[j]]
      common <- intersect(t1$tip.label, t2$tip.label)
      out_n[i, j] <- out_n[j, i] <- length(common)

      if (length(common) < min_tips) {
        out_dist[i, j] <- out_dist[j, i] <- NA_real_
      } else {
        t1p <- safe_keep_tip(t1, common)
        t2p <- safe_keep_tip(t2, common)
        if (length(common) < 4L) {
          out_dist[i, j] <- out_dist[j, i] <- FUN(t1p, t2p, normalize = FALSE)
        } else {
          out_dist[i, j] <- out_dist[j, i] <- FUN(t1p, t2p, normalize = TRUE)
        }
      }
    }
  }

  list(distance = out_dist, common_n = out_n)
}

#' Extended full-tree total-split Robinson-Foulds distance without pruning unshared species
#'
#' Compares all internal bipartitions and all terminal species branches of each full tree,
#' so unshared or non-checklist species as well as topological conflict contribute to the distance.
#' @noRd
compute_full_tree_rf <- function(tree_list, min_tips = 4L) {
  n <- length(tree_list)
  out_dist <- matrix(NA_real_, n, n)
  out_n    <- matrix(NA_integer_, n, n)
  rownames(out_dist) <- colnames(out_dist) <- names(tree_list)
  rownames(out_n)    <- colnames(out_n)    <- names(tree_list)
  diag(out_dist) <- 0
  full_tips <- vapply(tree_list, function(x) length(x$tip.label), integer(1))
  full_ints <- vapply(tree_list, function(x) length(.internal_bipartitions(x)), integer(1))
  tot_splits <- full_ints + full_tips
  diag(out_n) <- full_tips

  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {
      t1 <- tree_list[[i]]
      t2 <- tree_list[[j]]
      common <- intersect(t1$tip.label, t2$tip.label)
      out_n[i, j] <- out_n[j, i] <- length(common)
      if (length(common) < min_tips) {
        out_dist[i, j] <- out_dist[j, i] <- NA_real_
      } else {
        b1 <- if (length(common) >= 4L) .internal_bipartitions(safe_keep_tip(t1, common)) else character(0)
        b2 <- if (length(common) >= 4L) .internal_bipartitions(safe_keep_tip(t2, common)) else character(0)
        shared_int <- sum(b1 %in% b2)
        shared_tot <- shared_int + length(common)
        out_dist[i, j] <- out_dist[j, i] <- 1 - (2 * shared_tot) / (tot_splits[i] + tot_splits[j])
      }
    }
  }

  list(distance = out_dist, common_n = out_n)
}

#' Extended full-tree Different Phylogenetic Information distance without pruning unshared species
#' @noRd
compute_full_tree_dpi <- function(tree_list, min_tips = 4L) {
  n <- length(tree_list)
  out_dist <- matrix(NA_real_, n, n)
  out_n    <- matrix(NA_integer_, n, n)
  rownames(out_dist) <- colnames(out_dist) <- names(tree_list)
  rownames(out_n)    <- colnames(out_n)    <- names(tree_list)
  diag(out_dist) <- 0
  diag(out_n) <- vapply(tree_list, function(x) length(x$tip.label), integer(1))
  info_full <- vapply(tree_list, function(x) as.numeric(TreeDist::SplitwiseInfo(x)), numeric(1))

  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {
      t1 <- tree_list[[i]]
      t2 <- tree_list[[j]]
      common <- intersect(t1$tip.label, t2$tip.label)
      out_n[i, j] <- out_n[j, i] <- length(common)
      if (length(common) < min_tips) {
        out_dist[i, j] <- out_dist[j, i] <- NA_real_
      } else {
        spi <- as.numeric(TreeDist::SharedPhylogeneticInfo(t1, t2))
        tot <- info_full[i] + info_full[j]
        out_dist[i, j] <- out_dist[j, i] <- if (tot > 0) max(0, (tot - 2 * spi) / tot) else 0
      }
    }
  }

  list(distance = out_dist, common_n = out_n)
}

#' Extract the clade of the target family by removing only non-family outgroup terminals
#' @noRd
.extract_family_clade <- function(tr, acc_family_genera, other_family_genera) {
  g <- sub("_.*", "", tr$tip.label)
  in_acc <- tr$tip.label[g %in% acc_family_genera]
  out_cand <- tr$tip.label[g %in% other_family_genera]
  if (length(out_cand) == 0L) return(tr)
  if (length(in_acc) >= 2L && length(tr$tip.label) >= 4L) {
    utr <- ape::unroot(tr)
    pp <- ape::prop.part(utr)
    lab <- attr(pp, "labels")
    best <- NULL
    for (ix in pp) {
      for (side in list(lab[ix], setdiff(lab, lab[ix]))) {
        if (all(in_acc %in% side) && !any(out_cand %in% side)) {
          if (is.null(best) || length(side) < length(best)) best <- side
        }
      }
    }
    if (!is.null(best)) return(safe_keep_tip(tr, best))
  }
  safe_keep_tip(tr, setdiff(tr$tip.label, out_cand))
}

#' Accepted species binomials of `family` in a checklist (normalising the hybrid multiplication sign)
#' @noRd
.checklist_accepted_species <- function(checklist, family = "Cactaceae") {
  if (grepl("\\.xlsx?$", checklist, ignore.case = TRUE)) {
    sheets <- readxl::excel_sheets(checklist)
    if (!family %in% sheets) stop("The checklist has no sheet named '", family, "'.", call. = FALSE)
    d <- readxl::read_excel(checklist, sheet = family)
  } else {
    d <- utils::read.csv(checklist, stringsAsFactors = FALSE)
    fc <- intersect(c("Family", "family"), names(d))
    if (!length(fc)) stop("The CSV checklist needs a Family column for the family filter.", call. = FALSE)
    d <- d[d[[fc[1]]] %in% family, , drop = FALSE]
  }
  if (!"pureName" %in% names(d)) stop("The checklist has no pureName column.", call. = FALSE)
  vals <- if ("RANK" %in% names(d)) d$pureName[d$RANK == "Species"] else d$pureName
  vals <- gsub("\u00d7 *", "", vals[!is.na(vals)])
  unique(sort(standardize_taxon(vals)))
}

#' Names of sheets or rows belonging to families other than `family` in a checklist
#' @noRd
.checklist_other_family_names <- function(checklist, family = "Cactaceae") {
  if (grepl("\\.xlsx?$", checklist, ignore.case = TRUE)) {
    sheets <- readxl::excel_sheets(checklist)
    other <- setdiff(sheets[!grepl("^facts", sheets, ignore.case = TRUE)], family)
    if (!length(other)) return(character(0))
    vals <- unlist(lapply(other, function(sh) {
      d <- readxl::read_excel(checklist, sheet = sh)
      if ("pureName" %in% names(d)) d$pureName else character(0)
    }))
    return(unique(sort(standardize_taxon(vals[!is.na(vals)]))))
  }
  d <- utils::read.csv(checklist, stringsAsFactors = FALSE)
  fc <- intersect(c("Family", "family"), names(d))
  if (!length(fc)) return(character(0))
  nm_col <- intersect(c("pureName", "scientificName", "species", "name", "taxon"), names(d))
  if (!length(nm_col)) return(character(0))
  vals <- d[[nm_col[1]]][!(d[[fc[1]]] %in% family)]
  unique(sort(standardize_taxon(vals[!is.na(vals)])))
}

#' Resolve Default or Fallback Comparative Reference Tree Paths
#' @noRd
.resolve_reference_tree_paths <- function(trees_mapping_list) {
  if (is.null(trees_mapping_list) || (is.character(trees_mapping_list) && length(trees_mapping_list) == 1L && dir.exists(trees_mapping_list))) {
    ref_dir <- if (is.null(trees_mapping_list)) Sys.getenv("PHYLOCACTUS_REFERENCE_TREES") else trees_mapping_list
    if (!nzchar(ref_dir) || !dir.exists(ref_dir)) {
      stop("Set `PHYLOCACTUS_REFERENCE_TREES` or pass `trees_mapping_list` with paths to the comparative trees.", call. = FALSE)
    }
    focal_default <- file.path("8_Dating", "Zuntini2024_young", "dated_summary_hpd.tree")
    if (!file.exists(focal_default)) {
      focal_default <- system.file("extdata", "phylocactus_chronogram_hpd.tree", package = "PhyloCactus")
    }
    th_2026 <- file.path(ref_dir, "reference_thompson_2026.tree")
    th_2024 <- file.path(ref_dir, "reference_thompson_2024.tree")
    th_pick <- if (file.exists(th_2026) || !file.exists(th_2024)) th_2026 else th_2024
    cand <- list(
      FocalTree  = focal_default,
      Amaral     = file.path(ref_dir, "reference_amaral_2022.tree"),
      Zuntini    = file.path(ref_dir, "reference_zuntini_2024.tree"),
      deVos      = file.path(ref_dir, "reference_devos_2025_astral.tree"),
      Thompson   = th_pick,
      Carruthers = file.path(ref_dir, "reference_carruthers_2026.tree")
    )
    return(cand[vapply(cand, function(p) nzchar(p) && file.exists(p), logical(1))])
  }
  if ("Thompson" %in% names(trees_mapping_list)) {
    tp <- trees_mapping_list[["Thompson"]]
    if (is.character(tp) && length(tp) == 1L && nzchar(tp) && !file.exists(tp)) {
      alt_2026 <- file.path(dirname(tp), "reference_thompson_2026.tree")
      alt_2024 <- file.path(dirname(tp), "reference_thompson_2024.tree")
      if (basename(tp) == "reference_thompson_2024.tree" && file.exists(alt_2026)) {
        trees_mapping_list[["Thompson"]] <- alt_2026
      } else if (basename(tp) == "reference_thompson_2026.tree" && file.exists(alt_2024)) {
        trees_mapping_list[["Thompson"]] <- alt_2024
      }
    }
  }
  trees_mapping_list
}

#' Comparative Tree-Space Projection and Topological Validation Pipeline
#'
#' Compares the focal tree produced by `PhyloCactus` with published phylogenies (Amaral *et al*. 2022,
#' Zuntini *et al*. 2024, de Vos *et al*. 2025, Thompson *et al*. 2026, Carruthers *et al*. 2026).
#' Outgroup terminals outside `family` are dropped without pre-pruning published trees against the
#' species checklist: because the focal tree is already curated against the checklist (Korotkova *et al*., 2021),
#' any species shared with the focal tree is accepted in the checklist, while retaining non-checklist
#' names inside `family` preserves shared genera and allows evaluating taxonomic and sampling differences
#' across the full trees.
#'
#' Pairwise distances are computed on unrooted trees across four comparison sets and projected into
#' tree space by classical multidimensional scaling (MDS):
#' `A1_shared_species_all` (species shared across all trees),
#' `A2_shared_species_mined` (species shared across the GenBank-mined species-level trees `mined_trees`),
#' `A3_shared_genera` (one representative species per genus shared across all trees), and
#' `A4_all_present_species` (all present species across the full `family` trees, evaluated with the
#' extended full-tree total-split Robinson-Foulds distance and normalized Different Phylogenetic Information).
#'
#' @param trees_mapping_list Named list of file paths pointing to Newick/Nexus reference trees and focal tree.
#' @param checklist_csv Character. Path to the taxonomic checklist CSV or Excel file,
#'   used to identify accepted genera and species of `family` and to audit non-checklist names without pruning them.
#' @param constraints_map Character. Path to the taxonomy mapping CSV file (`cactus_constraints.csv`).
#' @param out_dir Character. Destination directory path to save validation output tables, tree-space plots, and logs.
#' @param min_tips Integer. Minimum number of shared tips for comparisons. Defaults to `4L`.
#' @param pruning_strategy Character. Retained for backward compatibility (`"common_set"` or `"pairwise"`).
#'   Sets `A1` to `A3` have identical terminal sets across their trees by construction, and `A4` compares
#'   all present species of the full `family` trees without pruning unshared terminals.
#' @param rooting_genus Character. Genus whose terminals root every exported `family` tree. Defaults to `"Leuenbergeria"`.
#'   Distances and tree-space projections are computed on unrooted trees and do not depend on this rooting.
#' @param tree_labels Named character vector or `NULL`. Legend labels for the trees in the tree-space figure.
#' @param family Character. Target family isolated before comparison. Defaults to `"Cactaceae"`.
#' @param mined_trees Character vector naming the GenBank-mined species-level trees compared in set `A2`.
#'   Defaults to `c("FocalTree", "Thompson", "Amaral", "Carruthers")`.
#' @return A named list containing file paths for generated tables (`tables`), figures (`figures`), trees (`trees`), and the combined ggplot object (`plot`).
#' @references
#' Korotkova, N., Aquino, D., Arias, S., Eggli, U., Franck, A., Gómez-Hinostrosa, C., Guerrero, P. C., Hernández, H. M.,
#' Kohlbecker, A., Köhler, M., Luther, K., Majure, L. C., Müller, A., Metzing, D., Nyffeler, R., Sánchez, D., Schlumpberger, B. O.,
#' & Berendsohn, W. G. (2021). Cactaceae at Caryophyllales.org, a dynamic online species-level taxonomic backbone for the family.
#' *Willdenowia*, 51(2), 251-270. \doi{10.3372/wi.51.51208}
#'
#' Robinson, D. F., & Foulds, L. R. (1981). Comparison of phylogenetic trees. *Mathematical Biosciences*, 53(1-2), 131-147.
#' \doi{10.1016/0025-5564(81)90043-2}
#'
#' Smith, M. R. (2020). Information theoretic generalized Robinson-Foulds metrics for comparing phylogenetic trees.
#' *Bioinformatics*, 36(20), 5007-5013. \doi{10.1093/bioinformatics/btaa614}
#' @examples
#' \dontrun{
#' validate_phylogenies(
#'   trees_mapping_list = list(
#'     FocalTree = "bestTree.tree",
#'     Amaral = "Tree_80MD.tre"
#'   ),
#'   checklist_csv = "checklist.csv",
#'   constraints_map = "taxonomy.csv",
#'   out_dir = "10_Validation"
#' )
#' }
#' @export
validate_phylogenies <- function(trees_mapping_list, checklist_csv, constraints_map, out_dir,
                                 min_tips = 4L,
                                 pruning_strategy = c("common_set", "pairwise"),
                                 rooting_genus = "Leuenbergeria",
                                 tree_labels = NULL,
                                 family = "Cactaceae",
                                 mined_trees = c("FocalTree", "Thompson", "Amaral", "Carruthers")) {
  pruning_strategy <- match.arg(pruning_strategy)
  trees_mapping_list <- .resolve_reference_tree_paths(trees_mapping_list)

  OUT_TABLES  <- file.path(out_dir, "tables")
  OUT_FIGURES <- file.path(out_dir, "figures")
  OUT_TREES   <- file.path(out_dir, "trees")
  OUT_LOGS    <- file.path(out_dir, "logs")

  dir.create(OUT_TABLES, recursive = TRUE, showWarnings = FALSE)
  dir.create(OUT_FIGURES, recursive = TRUE, showWarnings = FALSE)
  dir.create(OUT_TREES, recursive = TRUE, showWarnings = FALSE)
  dir.create(OUT_LOGS, recursive = TRUE, showWarnings = FALSE)

  .tree_space_style(tree_labels)
  extract_genus <- function(x) sub("_.*", "", x)

  species_stage_table <- function(tr, tree_name, stage_name) {
    tibble::tibble(tree = tree_name, stage = stage_name, species = sort(tr$tip.label))
  }

  genus_stage_table <- function(tr, tree_name, stage_name) {
    tibble::tibble(tree = tree_name, stage = stage_name, genus = sort(unique(extract_genus(tr$tip.label))))
  }

  species_removed_table <- function(before_tree, after_tree, tree_name, stage_name) {
    tibble::tibble(
      tree = tree_name,
      stage = stage_name,
      species_removed = sort(setdiff(before_tree$tip.label, after_tree$tip.label))
    ) |>
      dplyr::filter(!is.na(species_removed))
  }

  genus_removed_table <- function(before_tree, after_tree, tree_name, stage_name) {
    tibble::tibble(
      tree = tree_name,
      stage = stage_name,
      genus_removed = sort(setdiff(unique(extract_genus(before_tree$tip.label)),
                                   unique(extract_genus(after_tree$tip.label))))
    ) |>
      dplyr::filter(!is.na(genus_removed))
  }

  matrix_to_long <- function(mat, analysis_id, metric_name) {
    df <- as.data.frame(as.table(mat), stringsAsFactors = FALSE)
    colnames(df) <- c("tree_1", "tree_2", "distance")
    df |>
      dplyr::filter(tree_1 != tree_2) |>
      dplyr::rowwise() |>
      dplyr::mutate(pair_id = paste(sort(c(tree_1, tree_2)), collapse = "___")) |>
      dplyr::ungroup() |>
      dplyr::distinct(pair_id, .keep_all = TRUE) |>
      dplyr::select(-pair_id) |>
      dplyr::mutate(analysis_id = analysis_id, metric = metric_name) |>
      dplyr::select(analysis_id, metric, tree_1, tree_2, distance)
  }

  common_count_to_long <- function(mat, analysis_id) {
    df <- as.data.frame(as.table(mat), stringsAsFactors = FALSE)
    colnames(df) <- c("tree_1", "tree_2", "n_common_tips")
    df |>
      dplyr::filter(tree_1 != tree_2) |>
      dplyr::rowwise() |>
      dplyr::mutate(pair_id = paste(sort(c(tree_1, tree_2)), collapse = "___")) |>
      dplyr::ungroup() |>
      dplyr::distinct(pair_id, .keep_all = TRUE) |>
      dplyr::select(-pair_id) |>
      dplyr::mutate(analysis_id = analysis_id) |>
      dplyr::select(analysis_id, tree_1, tree_2, n_common_tips)
  }

  run_tree_space <- function(dist_mat, analysis_id) {
    if (is.null(rownames(dist_mat)) || is.null(colnames(dist_mat))) {
      stop(paste("Distance matrix lacks row/column names for:", analysis_id))
    }
    off_diag <- dist_mat[row(dist_mat) != col(dist_mat)]
    if (length(off_diag) == 0 || all(is.na(off_diag))) {
      return(tibble::tibble(
        analysis_id = character(),
        tree = character(),
        Dimension_1 = numeric(),
        Dimension_2 = numeric(),
        var_axis1_pct = numeric(),
        var_axis2_pct = numeric()
      ))
    }
    if (any(is.na(off_diag))) {
      stop(paste("NA distances detected in tree-space input for:", analysis_id))
    }
    mds <- stats::cmdscale(stats::as.dist(dist_mat), k = min(2, nrow(dist_mat) - 1), eig = TRUE)
    coords <- as.matrix(mds$points)
    if (ncol(coords) == 0) {
      coords <- matrix(0, nrow = nrow(dist_mat), ncol = 2, dimnames = list(rownames(dist_mat), NULL))
    } else if (ncol(coords) == 1) {
      coords <- cbind(coords[, 1], 0)
    }
    eig <- as.numeric(mds$eig)
    pos_sum <- sum(eig[eig > 0], na.rm = TRUE)
    v1_pct <- if (pos_sum > 0 && length(eig) >= 1L) 100 * max(0, eig[1]) / pos_sum else NA_real_
    v2_pct <- if (pos_sum > 0 && length(eig) >= 2L) 100 * max(0, eig[2]) / pos_sum else NA_real_
    tibble::tibble(
      analysis_id = rep(as.character(analysis_id), nrow(coords)),
      tree = rownames(coords),
      Dimension_1 = as.numeric(coords[, 1]),
      Dimension_2 = as.numeric(coords[, 2]),
      var_axis1_pct = rep(v1_pct, nrow(coords)),
      var_axis2_pct = rep(v2_pct, nrow(coords))
    )
  }

  choose_representative_tip <- function(tree, shared_genera, common_species_pool = NULL) {
    keep <- tree$tip.label[extract_genus(tree$tip.label) %in% shared_genera]
    tr <- safe_keep_tip(tree, keep)
    genus_groups <- split(tr$tip.label, extract_genus(tr$tip.label))
    reps <- vapply(genus_groups, function(species_in_genus) {
      if (!is.null(common_species_pool)) {
        shared_cand <- intersect(species_in_genus, common_species_pool)
        if (length(shared_cand) > 0) return(shared_cand[1])
      }
      sort(species_in_genus)[1]
    }, character(1))
    safe_keep_tip(tr, reps)
  }

  rename_tips_to_genus <- function(tree) {
    new_labels <- extract_genus(tree$tip.label)
    if (anyDuplicated(new_labels) > 0) {
      stop("Duplicated genus names after tip renaming. Check representative selection.")
    }
    tree$tip.label <- new_labels
    tree
  }

  message("Loading trees...")
  trees <- lapply(trees_mapping_list, function(path) {
    lines <- readLines(path, n = 5, warn = FALSE)
    is_nexus <- any(grepl("(?i)^#NEXUS", trimws(lines)))
    if (is_nexus) ape::read.nexus(path) else ape::read.tree(path)
  })
  names(trees) <- names(trees_mapping_list)

  trees <- lapply(trees, function(tr) {
    tr$tip.label <- standardize_taxon(tr$tip.label)
    tr
  })

  # Read accepted species and genera of the target family from the checklist, plus known outgroup
  # genera of other families so outgroup terminals are dropped without pruning non-checklist species
  # inside the target family.
  family_tips <- .checklist_family_names(checklist_csv, family = family)
  accepted_family_pool <- .checklist_accepted_species(checklist_csv, family = family)
  other_family_tips <- .checklist_other_family_names(checklist_csv, family = family)
  constraints <- readr::read_csv(constraints_map, show_col_types = FALSE)
  cactaceae_tips <- constraints$Specie_name[constraints$Family %in% family] |>
    standardize_taxon() |>
    unique() |>
    sort()
  other_constraint_tips <- constraints$Specie_name[!(constraints$Family %in% family)] |>
    standardize_taxon() |>
    unique() |>
    sort()

  acc_family_genera <- unique(sort(extract_genus(c(family_tips, accepted_family_pool))))
  other_family_genera <- setdiff(unique(sort(extract_genus(c(other_family_tips, other_constraint_tips)))),
                                 acc_family_genera)

  species_by_stage <- dplyr::bind_rows(lapply(names(trees), function(nm) {
    species_stage_table(trees[[nm]], nm, "initial")
  }))
  genera_by_stage <- dplyr::bind_rows(lapply(names(trees), function(nm) {
    genus_stage_table(trees[[nm]], nm, "initial")
  }))

  outgroup_genus <- stats::setNames(rep(rooting_genus, length(trees)), names(trees))

  trees_root <- list()
  rooting_summary <- list()
  checklist_audit <- list()
  species_not_in_checklist_list <- list()
  species_removed_family <- list()
  genera_removed_family  <- list()

  message("Isolating ", family, " clade without checklist pruning, and rooting...")
  for (nm in names(trees)) {
    tr_before <- trees[[nm]]
    tr_family <- .extract_family_clade(tr_before, acc_family_genera, other_family_genera)
    not_in_family <- setdiff(tr_before$tip.label, tr_family$tip.label)

    genus_out <- outgroup_genus[[nm]]
    if (is.null(genus_out)) genus_out <- rooting_genus
    genus_tips <- tr_family$tip.label[grepl(paste0("^", genus_out, "_"), tr_family$tip.label)]

    rooted_successfully <- FALSE
    root_notes <- NA_character_
    tr_after <- tr_family

    if (length(genus_tips) == 0) {
      root_notes <- paste0("No outgroup tips found for genus ", genus_out, "; tree left as-is")
    } else {
      root_error <- FALSE
      tr_after <- tryCatch(
        root_on_clade(tr_family, genus_tips),
        error = function(e) {
          root_notes <<- paste("Rooting failed:", e$message)
          root_error <<- TRUE
          tr_family
        }
      )
      rooted_successfully <- !root_error && ape::is.rooted(tr_after)
      if (is.na(root_notes)) root_notes <- "Rooted with all available outgroup tips"
    }

    trees_root[[nm]] <- tr_after

    in_chk_sp  <- intersect(tr_family$tip.label, accepted_family_pool)
    non_chk_sp <- sort(setdiff(tr_family$tip.label, accepted_family_pool))
    fam_gen    <- unique(extract_genus(tr_family$tip.label))
    in_chk_gen <- intersect(fam_gen, acc_family_genera)
    non_chk_gen <- sort(setdiff(fam_gen, acc_family_genera))

    checklist_audit[[nm]] <- tibble::tibble(
      tree = nm,
      species_initial = length(tr_before$tip.label),
      species_outgroup_removed = length(not_in_family),
      species_family_retained = length(tr_family$tip.label),
      species_in_checklist = length(in_chk_sp),
      species_not_in_checklist = length(non_chk_sp),
      genera_family_retained = length(fam_gen),
      genera_in_checklist = length(in_chk_gen),
      genera_not_in_checklist = length(non_chk_gen)
    )

    species_not_in_checklist_list[[nm]] <- tibble::tibble(
      tree = nm,
      species_not_in_checklist = non_chk_sp,
      genus = extract_genus(non_chk_sp)
    )

    rooting_summary[[nm]] <- tibble::tibble(
      tree = nm,
      outgroup_genus = genus_out,
      n_outgroup_tips = length(genus_tips),
      species_before_family = length(tr_before$tip.label),
      species_after_family = length(tr_family$tip.label),
      species_removed_family = length(not_in_family),
      genera_before_family = length(unique(extract_genus(tr_before$tip.label))),
      genera_after_family = length(fam_gen),
      genera_removed_family = length(setdiff(unique(extract_genus(tr_before$tip.label)), fam_gen)),
      rooted_successfully = rooted_successfully,
      rooting_notes = root_notes
    )

    species_removed_family[[nm]] <- species_removed_table(tr_before, tr_family, nm, "removed_by_family_filter")
    genera_removed_family[[nm]]  <- genus_removed_table(tr_before, tr_family, nm, "removed_by_family_filter")
  }

  SUPP_checklist_audit_summary <- dplyr::bind_rows(checklist_audit)
  SUPP_species_not_in_checklist <- dplyr::bind_rows(species_not_in_checklist_list)
  SUPP_rooting_summary <- dplyr::bind_rows(rooting_summary)

  species_by_stage <- dplyr::bind_rows(
    species_by_stage,
    dplyr::bind_rows(lapply(names(trees_root), function(nm) {
      species_stage_table(trees_root[[nm]], nm, "after_family_filter")
    }))
  )

  genera_by_stage <- dplyr::bind_rows(
    genera_by_stage,
    dplyr::bind_rows(lapply(names(trees_root), function(nm) {
      genus_stage_table(trees_root[[nm]], nm, "after_family_filter")
    }))
  )

  SUPP_species_removed_by_family_filter <- dplyr::bind_rows(species_removed_family)
  SUPP_genera_removed_by_family_filter  <- dplyr::bind_rows(genera_removed_family)

  SUPP_taxonomic_crosswalk_clean <- dplyr::bind_rows(lapply(names(trees_root), function(nm) {
    tibble::tibble(
      tree = nm,
      taxon = sort(trees_root[[nm]]$tip.label),
      genus = extract_genus(sort(trees_root[[nm]]$tip.label)),
      in_checklist = sort(trees_root[[nm]]$tip.label) %in% accepted_family_pool
    )
  }))

  SUPP_missing_species_constraints <- dplyr::bind_rows(lapply(names(trees_root), function(nm) {
    tibble::tibble(
      tree = nm,
      species_not_in_constraints = sort(setdiff(trees_root[[nm]]$tip.label, cactaceae_tips))
    ) |>
      dplyr::filter(!is.na(species_not_in_constraints))
  }))

  TABLE_phylogeny_summary_main <- dplyr::bind_rows(lapply(names(trees_root), function(nm) {
    tr_initial <- trees[[nm]]
    tr_final   <- trees_root[[nm]]
    in_chk_sp  <- intersect(tr_final$tip.label, accepted_family_pool)
    tibble::tibble(
      tree = nm,
      species_initial = length(tr_initial$tip.label),
      species_final = length(tr_final$tip.label),
      species_in_checklist = length(in_chk_sp),
      species_not_in_checklist = length(tr_final$tip.label) - length(in_chk_sp),
      genera_initial = length(unique(extract_genus(tr_initial$tip.label))),
      genera_final = length(unique(extract_genus(tr_final$tip.label))),
      nodes_final = tr_final$Nnode,
      species_in_checklist_pct = round(100 * length(in_chk_sp) / length(tr_final$tip.label), 2)
    )
  }))

  SUPP_taxon_counts_by_stage <- dplyr::bind_rows(lapply(names(trees_root), function(nm) {
    tr_initial <- trees[[nm]]
    tr_final   <- trees_root[[nm]]
    tibble::tibble(
      tree = nm,
      stage = c("initial", "after_family_filter"),
      n_species = c(length(tr_initial$tip.label), length(tr_final$tip.label)),
      n_genera = c(length(unique(extract_genus(tr_initial$tip.label))),
                   length(unique(extract_genus(tr_final$tip.label))))
    )
  }))

  message("Defining comparison sets A1 to A4...")
  common_species_all <- Reduce(intersect, lapply(trees_root, function(x) x$tip.label))

  species_tree_names_mined <- intersect(names(trees_root), mined_trees)
  if (length(species_tree_names_mined) < 2L) species_tree_names_mined <- names(trees_root)
  common_species_mined <- Reduce(intersect, lapply(trees_root[species_tree_names_mined], function(x) x$tip.label))

  shared_genera_all <- Reduce(intersect, lapply(trees_root, function(x) unique(extract_genus(x$tip.label))))
  all_present_union <- Reduce(union, lapply(trees_root, function(x) x$tip.label))

  trees_shared_genera_rep <- lapply(trees_root, function(tr) {
    rep_tree <- choose_representative_tip(tr, shared_genera_all, common_species_all)
    rename_tips_to_genus(rep_tree)
  })

  SUPP_species_shared_set_all <- tibble::tibble(
    species = sort(common_species_all),
    genus = extract_genus(sort(common_species_all))
  )

  SUPP_species_shared_set_mined <- tibble::tibble(
    species = sort(common_species_mined),
    genus = extract_genus(sort(common_species_mined))
  )

  SUPP_shared_genera_all <- tibble::tibble(
    genus = sort(shared_genera_all)
  )

  SUPP_genus_representatives <- dplyr::bind_rows(lapply(names(trees_shared_genera_rep), function(nm) {
    tibble::tibble(
      tree = nm,
      representative_species_original = sort(choose_representative_tip(trees_root[[nm]], shared_genera_all, common_species_all)$tip.label),
      genus = sort(trees_shared_genera_rep[[nm]]$tip.label),
      criterion = "shared_pool_first_else_alphabetically_first_within_shared_genus"
    )
  }))

  analysis_trees <- list(
    A1_shared_species_all   = lapply(trees_root, function(tr) safe_keep_tip(tr, common_species_all)),
    A2_shared_species_mined = lapply(trees_root[species_tree_names_mined], function(tr) safe_keep_tip(tr, common_species_mined)),
    A3_shared_genera        = trees_shared_genera_rep,
    A4_all_present_species  = trees_root
  )

  fmt_n <- function(k) format(as.integer(k), big.mark = ",", trim = TRUE)
  n_tr_a1 <- length(analysis_trees$A1_shared_species_all)
  n_tr_a2 <- length(analysis_trees$A2_shared_species_mined)
  n_tr_a3 <- length(analysis_trees$A3_shared_genera)
  n_tr_a4 <- length(analysis_trees$A4_all_present_species)

  analysis_labels <- c(
    A1_shared_species_all   = sprintf("%s shared species (%d %s)", fmt_n(length(common_species_all)), n_tr_a1, if (n_tr_a1 == 1L) "tree" else "trees"),
    A2_shared_species_mined = sprintf("%s shared species (%d mined %s)", fmt_n(length(common_species_mined)), n_tr_a2, if (n_tr_a2 == 1L) "tree" else "trees"),
    A3_shared_genera        = sprintf("%s shared genera (%d %s)", fmt_n(length(shared_genera_all)), n_tr_a3, if (n_tr_a3 == 1L) "tree" else "trees"),
    A4_all_present_species  = sprintf("%s present species (%d full %s)", fmt_n(length(all_present_union)), n_tr_a4, if (n_tr_a4 == 1L) "tree" else "trees")
  )

  analysis_units <- c(
    A1_shared_species_all   = "shared_species_all_trees",
    A2_shared_species_mined = "shared_species_mined_trees",
    A3_shared_genera        = "shared_genera_operational_terminals",
    A4_all_present_species  = "all_present_species_full_trees"
  )

  analysis_shared_n <- c(
    A1_shared_species_all   = length(common_species_all),
    A2_shared_species_mined = length(common_species_mined),
    A3_shared_genera        = length(shared_genera_all),
    A4_all_present_species  = length(all_present_union)
  )

  TABLE_comparison_dataset_summary_main <- dplyr::bind_rows(lapply(names(analysis_trees), function(aid) {
    dplyr::bind_rows(lapply(names(analysis_trees[[aid]]), function(nm) {
      tr <- analysis_trees[[aid]][[nm]]
      tibble::tibble(
        analysis_id = aid,
        analysis_label = analysis_labels[[aid]],
        unit = analysis_units[[aid]],
        shared_set_size = analysis_shared_n[[aid]],
        tree = nm,
        n_tips_retained = length(tr$tip.label),
        n_genera_retained = length(unique(extract_genus(tr$tip.label))),
        n_nodes = tr$Nnode
      )
    }))
  }))

  message("Calculating pairwise metrics...")
  distance_results <- list()
  tree_space_coords_rf <- list()
  tree_space_coords_dpi <- list()
  pairwise_tables <- list()
  common_tables <- list()

  for (aid in names(analysis_trees)) {
    tree_set <- analysis_trees[[aid]]

    if (aid == "A4_all_present_species") {
      rf_res  <- compute_full_tree_rf(tree_set, min_tips = min_tips)
      dpi_res <- compute_full_tree_dpi(tree_set, min_tips = min_tips)
    } else {
      rf_res  <- compute_pairwise_metric(tree_set, phangorn::RF.dist, min_tips = min_tips)
      dpi_res <- compute_pairwise_metric(tree_set, TreeDist::DifferentPhylogeneticInfo, min_tips = min_tips)
    }

    dist_tbl <- dplyr::bind_rows(
      matrix_to_long(rf_res$distance, aid, "RF"),
      matrix_to_long(dpi_res$distance, aid, "DPI")
    )
    common_tbl <- common_count_to_long(rf_res$common_n, aid)

    pairwise_tables[[aid]] <- dist_tbl
    common_tables[[aid]] <- common_tbl
    tree_space_coords_rf[[aid]] <- run_tree_space(rf_res$distance, aid)
    tree_space_coords_dpi[[aid]] <- run_tree_space(dpi_res$distance, aid)

    distance_results[[aid]] <- list(rf = rf_res, dpi = dpi_res)
  }

  TABLE_pairwise_tree_distances_main <- dplyr::bind_rows(pairwise_tables) |>
    dplyr::left_join(dplyr::bind_rows(common_tables), by = c("analysis_id", "tree_1", "tree_2")) |>
    dplyr::mutate(analysis_label = unname(analysis_labels[analysis_id])) |>
    dplyr::select(analysis_id, analysis_label, metric, tree_1, tree_2, n_common_tips, distance)

  tree_n_species <- vapply(trees_root, function(x) length(x$tip.label), integer(1))

  SUPP_tree_space_coordinates_rf <- dplyr::bind_rows(tree_space_coords_rf) |>
    dplyr::mutate(
      metric = "RF",
      analysis_label = unname(analysis_labels[analysis_id]),
      n_species = as.integer(unname(tree_n_species[tree]))
    ) |>
    dplyr::select(analysis_id, tree, Dimension_1, Dimension_2, metric, analysis_label, n_species, var_axis1_pct, var_axis2_pct)

  SUPP_tree_space_coordinates_dpi <- dplyr::bind_rows(tree_space_coords_dpi) |>
    dplyr::mutate(
      metric = "DPI",
      analysis_label = unname(analysis_labels[analysis_id]),
      n_species = as.integer(unname(tree_n_species[tree]))
    ) |>
    dplyr::select(analysis_id, tree, Dimension_1, Dimension_2, metric, analysis_label, n_species, var_axis1_pct, var_axis2_pct)

  SUPP_tree_space_coordinates <- dplyr::bind_rows(
    SUPP_tree_space_coordinates_rf,
    SUPP_tree_space_coordinates_dpi
  )

  message("Generating MDS plots...")
  if (nrow(SUPP_tree_space_coordinates_rf) > 0) {
    FIG_tree_space_main <- plot_tree_space(SUPP_tree_space_coordinates, metric = "RF", tree_labels = tree_labels)
    ggplot2::ggsave(
      file.path(OUT_FIGURES, "FIG_tree_space_main.pdf"),
      FIG_tree_space_main,
      width = 11.69,
      height = 8.27,
      units = "in"
    )
  } else {
    warning("No tree-space coordinates available to plot.")
  }

  message("Exporting results to ", out_dir)
  purrr::walk(names(trees_root), function(nm) {
    ape::write.tree(
      trees_root[[nm]],
      file = file.path(OUT_TREES, paste0("TREE_", nm, "_after_family_filter.tre"))
    )
  })

  for (aid in names(analysis_trees)) {
    purrr::walk(names(analysis_trees[[aid]]), function(nm) {
      ape::write.tree(
        analysis_trees[[aid]][[nm]],
        file = file.path(OUT_TREES, paste0("TREE_", nm, "_", aid, ".tre"))
      )
    })
  }

  readr::write_csv(TABLE_phylogeny_summary_main, file.path(OUT_TABLES, "TABLE_phylogeny_summary_main.csv"))
  readr::write_csv(TABLE_comparison_dataset_summary_main, file.path(OUT_TABLES, "TABLE_comparison_dataset_summary_main.csv"))
  readr::write_csv(TABLE_pairwise_tree_distances_main, file.path(OUT_TABLES, "TABLE_pairwise_tree_distances_main.csv"))
  readr::write_csv(SUPP_checklist_audit_summary, file.path(OUT_TABLES, "SUPP_checklist_audit_summary.csv"))
  readr::write_csv(SUPP_species_not_in_checklist, file.path(OUT_TABLES, "SUPP_species_not_in_checklist.csv"))
  readr::write_csv(SUPP_rooting_summary, file.path(OUT_TABLES, "SUPP_rooting_summary.csv"))
  readr::write_csv(SUPP_taxon_counts_by_stage, file.path(OUT_TABLES, "SUPP_taxon_counts_by_stage.csv"))
  readr::write_csv(species_by_stage, file.path(OUT_TABLES, "SUPP_species_lists_by_stage.csv"))
  readr::write_csv(genera_by_stage, file.path(OUT_TABLES, "SUPP_genera_lists_by_stage.csv"))
  readr::write_csv(SUPP_species_removed_by_family_filter, file.path(OUT_TABLES, "SUPP_species_removed_by_family_filter.csv"))
  readr::write_csv(SUPP_genera_removed_by_family_filter, file.path(OUT_TABLES, "SUPP_genera_removed_by_family_filter.csv"))
  readr::write_csv(SUPP_taxonomic_crosswalk_clean, file.path(OUT_TABLES, "SUPP_taxonomic_crosswalk_clean.csv"))
  readr::write_csv(SUPP_missing_species_constraints, file.path(OUT_TABLES, "SUPP_missing_species_constraints.csv"))
  readr::write_csv(SUPP_species_shared_set_all, file.path(OUT_TABLES, "SUPP_species_shared_set_all.csv"))
  readr::write_csv(SUPP_species_shared_set_mined, file.path(OUT_TABLES, "SUPP_species_shared_set_mined.csv"))
  readr::write_csv(SUPP_shared_genera_all, file.path(OUT_TABLES, "SUPP_shared_genera_all.csv"))
  readr::write_csv(SUPP_genus_representatives, file.path(OUT_TABLES, "SUPP_genus_representatives.csv"))
  readr::write_csv(SUPP_tree_space_coordinates, file.path(OUT_TABLES, "SUPP_tree_space_coordinates.csv"))

  for (aid in names(distance_results)) {
    readr::write_csv(as.data.frame(distance_results[[aid]]$rf$distance),
                     file.path(OUT_TABLES, paste0("SUPP_RF_", aid, ".csv")))
    readr::write_csv(as.data.frame(distance_results[[aid]]$dpi$distance),
                     file.path(OUT_TABLES, paste0("SUPP_DPI_", aid, ".csv")))
  }

  message("Phylogenetic validation pipeline completed successfully. \U0001f335")
  return(list(
    tables = OUT_TABLES,
    figures = OUT_FIGURES,
    trees = OUT_TREES,
    plot = if (exists("FIG_tree_space_main")) FIG_tree_space_main else NULL
  ))
}

#' Typeset source labels for a figure legend
#'
#' Turns labels containing `"Author et al. (year)"` or `"Author et al., year (n)"` into plotmath
#' expressions with *et al*. in italics, and leaves any other label as plain text.
#'
#' @param x Character vector of labels.
#' @return An expression vector of the same length, for the `labels` argument of a ggplot2 scale.
#' @keywords internal
#' @noRd
.format_reference_labels <- function(x) {
  quote_text <- function(s) paste0('"', gsub('"', '\\"', s, fixed = TRUE), '"')
  out <- vapply(unname(x), function(s) {
    m_paren <- regmatches(s, regexec("^(.*) et al\\. \\(([0-9]{4}[a-z]?)\\)$", s))[[1]]
    if (length(m_paren) == 3L) {
      return(paste0(quote_text(m_paren[2]), '~italic("et al.")~', quote_text(paste0("(", m_paren[3], ")"))))
    }
    m_comma <- regmatches(s, regexec("^(.*) et al\\.(, .*)$", s))[[1]]
    if (length(m_comma) == 3L) {
      return(paste0(quote_text(m_comma[2]), '~italic("et al.")*', quote_text(m_comma[3])))
    }
    m_space <- regmatches(s, regexec("^(.*) et al\\. (.*)$", s))[[1]]
    if (length(m_space) == 3L) {
      return(paste0(quote_text(m_space[2]), '~italic("et al.")~', quote_text(m_space[3])))
    }
    quote_text(s)
  }, character(1))
  parse(text = out)
}

#' Colours, shapes, legend labels and theme of the tree-space figure
#'
#' @param tree_labels Named character vector or `NULL`, as in `validate_phylogenies()`.
#' @param n_species Optional named integer or numeric vector of Cactaceae terminal counts per tree.
#' @return A list with `palette`, `shapes`, `labels` (an expression vector) and `theme`.
#' @noRd
.tree_space_style <- function(tree_labels = NULL, n_species = NULL) {
  tree_order <- c("FocalTree", "Amaral", "Zuntini", "deVos", "Thompson", "Carruthers")
  tree_palette <- phylocactus_colours("trees")[tree_order]
  tree_shapes <- c(FocalTree = 16, Amaral = 18, Zuntini = 17, deVos = 4, Thompson = 15, Carruthers = 8)

  reference_labels <- c(
    FocalTree  = "This study",
    Amaral     = "Amaral et al., 2022",
    Zuntini    = "Zuntini et al., 2024",
    deVos      = "de Vos et al., 2025",
    Thompson   = "Thompson et al., 2026",
    Carruthers = "Carruthers et al., 2026"
  )
  custom_names <- character(0)
  if (!is.null(tree_labels)) {
    if (!is.character(tree_labels) || is.null(names(tree_labels)) || any(!nzchar(names(tree_labels)))) {
      stop("`tree_labels` must be a named character vector.", call. = FALSE)
    }
    custom_names <- names(tree_labels)
    reference_labels[custom_names] <- tree_labels
  }
  if (!is.null(n_species) && length(n_species) > 0L && !is.null(names(n_species))) {
    for (nm in intersect(names(reference_labels), names(n_species))) {
      nv <- suppressWarnings(as.integer(round(n_species[[nm]][1])))
      if (!is.na(nv) && !(nm %in% custom_names)) {
        reference_labels[[nm]] <- paste0(reference_labels[[nm]], " (", format(nv, big.mark = ",", trim = TRUE), ")")
      }
    }
  }
  legend_labels <- .format_reference_labels(reference_labels[names(tree_palette)])

  base_theme <- theme_phylocactus(base_size = 10.5) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      legend.position = "bottom",
      legend.title = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank()
    )
  list(
    palette = tree_palette,
    shapes = tree_shapes,
    raw_labels = reference_labels[names(tree_palette)],
    labels = legend_labels,
    theme = base_theme
  )
}

#' Tree Space of a Comparison of Phylogenies
#'
#' Draws the tree-space figure of `validate_phylogenies()`: one panel per comparison set (`A1` to `A4`)
#' with the classical multidimensional scaling (MDS) of the pairwise distances among the trees, and one
#' chronological legend below. `validate_phylogenies()` calls it on the coordinates it computes; Tutorial 4
#' calls it on the coordinates of the reference run distributed in `inst/extdata`
#' (`phylocactus_table_tree_space.csv`), so the figure is drawn without the reference trees or the
#' checklist.
#'
#' @param coordinates Data frame, or path to a CSV file, of tree-space coordinates as
#'   `validate_phylogenies()` writes them to `SUPP_tree_space_coordinates.csv`: columns
#'   `analysis_id`, `analysis_label`, `tree`, `Dimension_1`, `Dimension_2` and `metric`
#'   (plus optional `n_species`, `var_axis1_pct` and `var_axis2_pct`).
#' @param metric Character. Distance whose projection is drawn: `"RF"` (Robinson-Foulds,
#'   the default) or `"DPI"` (Different Phylogenetic Information).
#' @param tree_labels Named character vector or `NULL`. Legend labels, as in `validate_phylogenies()`.
#' @return A `ggplot` object (assembled with `cowplot`).
#' @examples
#' \dontrun{
#' coords <- system.file("extdata", "phylocactus_table_tree_space.csv", package = "PhyloCactus")
#' plot_tree_space(coords, metric = "RF")
#' }
#' @export
plot_tree_space <- function(coordinates, metric = c("RF", "DPI"), tree_labels = NULL) {
  metric <- match.arg(metric)
  coords_tbl <- if (is.character(coordinates)) {
    utils::read.csv(coordinates, stringsAsFactors = FALSE)
  } else {
    as.data.frame(coordinates)
  }
  needed <- c("analysis_id", "tree", "Dimension_1", "Dimension_2", "metric")
  absent <- setdiff(needed, names(coords_tbl))
  if (length(absent)) stop("The coordinates lack the columns: ", paste(absent, collapse = ", "), call. = FALSE)
  coords_tbl <- coords_tbl[coords_tbl$metric == metric, , drop = FALSE]
  if (nrow(coords_tbl) == 0) stop("No tree-space coordinates for the metric ", metric, ".", call. = FALSE)

  n_sp_map <- NULL
  if ("n_species" %in% names(coords_tbl)) {
    sub_sp <- unique(coords_tbl[!is.na(coords_tbl$n_species), c("tree", "n_species"), drop = FALSE])
    if (nrow(sub_sp) > 0L) {
      sub_sp <- sub_sp[!duplicated(sub_sp$tree), , drop = FALSE]
      n_sp_map <- stats::setNames(sub_sp$n_species, as.character(sub_sp$tree))
    }
  }
  style <- .tree_space_style(tree_labels, n_species = n_sp_map)

  present_trees <- unique(as.character(coords_tbl$tree))
  extra_trees <- setdiff(present_trees, names(style$palette))
  if (length(extra_trees) > 0L) {
    cat_cols <- unname(phylocactus_colours("categorical"))
    extra_pal <- stats::setNames(rep_len(cat_cols, length(extra_trees)), extra_trees)
    extra_shp <- stats::setNames(rep_len(c(16, 17, 15, 18, 3, 7), length(extra_trees)), extra_trees)
    extra_raw <- stats::setNames(extra_trees, extra_trees)
    if (!is.null(tree_labels)) {
      hit <- intersect(extra_trees, names(tree_labels))
      extra_raw[hit] <- tree_labels[hit]
    }
    if (!is.null(n_sp_map)) {
      for (nm in intersect(extra_trees, names(n_sp_map))) {
        nv <- suppressWarnings(as.integer(round(n_sp_map[[nm]][1])))
        if (!is.na(nv) && (is.null(tree_labels) || !(nm %in% names(tree_labels)))) {
          extra_raw[[nm]] <- paste0(extra_raw[[nm]], " (", format(nv, big.mark = ",", trim = TRUE), ")")
        }
      }
    }
    style$palette <- c(style$palette, extra_pal)
    style$shapes <- c(style$shapes, extra_shp)
    style$raw_labels <- c(style$raw_labels, extra_raw)
    style$labels <- .format_reference_labels(style$raw_labels)
  }

  tree_levels <- names(style$palette)
  stroke_trees <- tree_levels[style$shapes %in% c(3, 4, 8)]
  cross_col <- phylocactus_colours("theme")[["ticks"]]
  point_size <- 3.4
  pad <- 0.16
  draw_order <- c("Carruthers", "Amaral", "Thompson", "FocalTree", "Zuntini", "deVos", extra_trees)

  plot_tree_space_panel <- function(analysis_id_target, title_label) {
    df <- coords_tbl[coords_tbl$analysis_id == analysis_id_target, , drop = FALSE]
    df$tree <- factor(as.character(df$tree), levels = tree_levels)
    df <- df[order(match(as.character(df$tree), draw_order), na.last = TRUE), , drop = FALSE]

    rng_x <- range(df$Dimension_1, na.rm = TRUE)
    rng_y <- range(df$Dimension_2, na.rm = TRUE)
    span <- max(diff(rng_x), diff(rng_y))
    if (!is.finite(span) || span <= 0) span <- 1
    half <- span * (0.5 + pad)
    cx <- mean(rng_x)
    cy <- mean(rng_y)

    v1 <- if ("var_axis1_pct" %in% names(df)) stats::na.omit(df$var_axis1_pct) else numeric(0)
    v2 <- if ("var_axis2_pct" %in% names(df)) stats::na.omit(df$var_axis2_pct) else numeric(0)
    xlab_txt <- if (length(v1) > 0L) sprintf("MDS axis 1 (%.1f%%)", v1[1]) else "MDS axis 1"
    ylab_txt <- if (length(v2) > 0L) sprintf("MDS axis 2 (%.1f%%)", v2[1]) else "MDS axis 2"

    df_filled <- df[!(as.character(df$tree) %in% stroke_trees), , drop = FALSE]
    df_stroke <- df[as.character(df$tree) %in% stroke_trees, , drop = FALSE]

    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$Dimension_1, y = .data$Dimension_2)) +
      ggplot2::geom_hline(yintercept = 0, colour = cross_col, linewidth = 0.35, linetype = "dotted") +
      ggplot2::geom_vline(xintercept = 0, colour = cross_col, linewidth = 0.35, linetype = "dotted")

    if (nrow(df_filled) > 0L) {
      p <- p +
        ggplot2::geom_point(data = df_filled, colour = "white", size = point_size + 1.3, shape = 16, show.legend = FALSE) +
        ggplot2::geom_point(data = df_filled, ggplot2::aes(colour = .data$tree, shape = .data$tree),
                            size = point_size, stroke = 0.9, show.legend = FALSE)
    }
    if (nrow(df_stroke) > 0L) {
      p <- p +
        ggplot2::geom_point(data = df_stroke, ggplot2::aes(shape = .data$tree),
                            colour = "white", size = point_size + 0.3, stroke = 2.0, show.legend = FALSE) +
        ggplot2::geom_point(data = df_stroke, ggplot2::aes(colour = .data$tree, shape = .data$tree),
                            size = point_size, stroke = 1.15, show.legend = FALSE)
    }

    p +
      ggplot2::scale_colour_manual(values = style$palette, breaks = tree_levels, limits = tree_levels,
                                   labels = style$labels, drop = FALSE, name = NULL) +
      ggplot2::scale_shape_manual(values = style$shapes, breaks = tree_levels, limits = tree_levels,
                                  labels = style$labels, drop = FALSE, name = NULL) +
      ggplot2::coord_fixed(xlim = c(cx - half, cx + half), ylim = c(cy - half, cy + half), expand = FALSE) +
      ggplot2::labs(title = title_label, x = xlab_txt, y = ylab_txt) +
      style$theme +
      ggplot2::theme(
        plot.title = ggplot2::element_text(size = 10.5, face = "bold", hjust = 0.5, margin = ggplot2::margin(b = 5)),
        legend.position = "none",
        plot.margin = ggplot2::margin(4, 6, 4, 6)
      )
  }

  leg_keys <- if (all(present_trees %in% names(phylocactus_colours("trees")))) tree_levels else intersect(tree_levels, present_trees)
  leg_df <- data.frame(
    tree = factor(leg_keys, levels = leg_keys),
    Dimension_1 = seq_along(leg_keys),
    Dimension_2 = seq_along(leg_keys)
  )
  leg_nrow <- if (length(leg_keys) > 3L) 2L else 1L
  p_legend <- ggplot2::ggplot(leg_df, ggplot2::aes(x = .data$Dimension_1, y = .data$Dimension_2,
                                                   colour = .data$tree, shape = .data$tree)) +
    ggplot2::geom_point(size = point_size, stroke = 1.05) +
    ggplot2::scale_colour_manual(
      values = style$palette[leg_keys],
      breaks = leg_keys,
      limits = leg_keys,
      labels = .format_reference_labels(style$raw_labels[leg_keys]),
      name = NULL,
      guide = ggplot2::guide_legend(nrow = leg_nrow, byrow = TRUE)
    ) +
    ggplot2::scale_shape_manual(
      values = style$shapes[leg_keys],
      breaks = leg_keys,
      limits = leg_keys,
      labels = .format_reference_labels(style$raw_labels[leg_keys]),
      name = NULL,
      guide = ggplot2::guide_legend(nrow = leg_nrow, byrow = TRUE)
    ) +
    style$theme +
    ggplot2::theme(
      legend.position = "bottom",
      legend.text = ggplot2::element_text(size = 9.5)
    )

  available_analyses <- unique(coords_tbl$analysis_id)
  plot_list <- list()
  for (aid in available_analyses) {
    label <- if ("analysis_label" %in% names(coords_tbl)) {
      coords_tbl$analysis_label[coords_tbl$analysis_id == aid][1]
    } else {
      NA_character_
    }
    if (is.na(label)) label <- aid
    plot_list[[aid]] <- plot_tree_space_panel(aid, label)
  }

  legend_grob <- cowplot::get_legend(p_legend)
  panels <- cowplot::plot_grid(plotlist = plot_list, ncol = 2, labels = .phylocactus_tag_labels(length(plot_list)))

  cowplot::plot_grid(
    panels,
    legend_grob,
    ncol = 1,
    rel_heights = c(1, if (leg_nrow > 1L) 0.14 else 0.09)
  )
}

#' The names of one family in the checklist, standardized as the tips of the trees
#'
#' An Excel checklist (Korotkova et al. 2021) holds one sheet per family: the names of the sheet named
#' after the family, every rank. A CSV checklist needs a `Family` (or `family`) column.
#' @noRd
.checklist_family_names <- function(checklist, family = "Cactaceae") {
  if (grepl("\\.xlsx?$", checklist, ignore.case = TRUE)) {
    sheets <- readxl::excel_sheets(checklist)
    if (!family %in% sheets) stop("The checklist has no sheet named '", family, "'.", call. = FALSE)
    d <- readxl::read_excel(checklist, sheet = family)
  } else {
    d <- utils::read.csv(checklist, stringsAsFactors = FALSE)
    fc <- intersect(c("Family", "family"), names(d))
    if (!length(fc)) stop("The CSV checklist needs a Family column for the family filter.", call. = FALSE)
    d <- d[d[[fc[1]]] %in% family, , drop = FALSE]
  }
  if (!"pureName" %in% names(d)) stop("The checklist has no pureName column.", call. = FALSE)
  standardize_taxon(unique(d$pureName[!is.na(d$pureName)])) |> unique() |> sort()
}
