test_that("summarise_free_node_support() stratifies the 1171 free nodes of the bundled ML tree and rounds TBE half-up", {
  ml_file <- system.file("extdata", "phylocactus_ml_tree.tree", package = "PhyloCactus")
  con_file <- system.file("extdata", "phylocactus_constraint_tree.tree", package = "PhyloCactus")
  skip_if(!nzchar(ml_file) || !nzchar(con_file), "bundled extdata trees not installed")

  tab_no_tbe <- summarise_free_node_support(ml_file, con_file)
  expect_identical(
    names(tab_no_tbe),
    c("size_class", "nodes", "median_fbp", "n_fbp_ge90", "n_fbp_70_89", "n_fbp_lt70",
      "median_tbe_raw", "median_tbe")
  )
  expect_identical(tab_no_tbe$size_class, c("2\u201310", "11\u201350", "51\u2013200", "> 200", "All free nodes"))
  expect_identical(as.integer(tab_no_tbe$nodes), c(911L, 210L, 39L, 11L, 1171L))
  expect_equal(tab_no_tbe$median_fbp, c(53, 25.5, 8, 39, 45))
  expect_identical(as.integer(tab_no_tbe$n_fbp_ge90), c(171L, 19L, 2L, 0L, 192L))
  expect_identical(as.integer(tab_no_tbe$n_fbp_70_89), c(119L, 19L, 1L, 0L, 139L))
  expect_identical(as.integer(tab_no_tbe$n_fbp_lt70), c(621L, 172L, 36L, 11L, 840L))
  expect_true(all(is.na(tab_no_tbe$median_tbe_raw)))
  expect_true(all(is.na(tab_no_tbe$median_tbe)))

  # Verify half-up rounding at 0.7725 -> 0.773 and bipartition matching across re-rooted TBE trees
  ml_tr <- ape::read.tree(ml_file)
  tbe_tr <- ml_tr
  tbe_tr$node.label <- rep("0.7725", tbe_tr$Nnode)
  tbe_rerooted <- root_on_clade(tbe_tr, grep("^(Talinum|Talinella)_", tbe_tr$tip.label, value = TRUE))
  tab_tbe <- summarise_free_node_support(ml_tr, con_file, tbe_tree = tbe_rerooted)
  expect_equal(tab_tbe$median_tbe_raw[5], 0.7725)
  expect_equal(tab_tbe$median_tbe[5], 0.773)
})

test_that("audit_nonmonophyletic_genera() recovers the 39 non-monophyletic genera (12 supported, 27 soft polytomies, 0 constrained)", {
  ml_file <- system.file("extdata", "phylocactus_ml_tree.tree", package = "PhyloCactus")
  con_file <- system.file("extdata", "phylocactus_constraint_tree.tree", package = "PhyloCactus")
  skip_if(!nzchar(ml_file) || !nzchar(con_file), "bundled extdata trees not installed")

  res <- audit_nonmonophyletic_genera(ml_file, con_file)
  expect_identical(
    names(res),
    c("genus", "species_in_tree", "fragments", "single_locus", "contradicting_clades",
      "contradicting_FBP70_unconstrained", "contradicting_constrained", "max_FBP_contradicting",
      "best_clade_size", "best_clade_other_genera", "without_single_locus", "reading")
  )
  expect_equal(nrow(res), 39L)
  expect_equal(sum(res$contradicting_constrained), 0L)
  expect_equal(sum(res$contradicting_FBP70_unconstrained > 0L), 12L)
  expect_equal(sum(res$contradicting_FBP70_unconstrained == 0L), 27L)
  expect_identical(
    sort(res$genus[res$contradicting_FBP70_unconstrained > 0L]),
    c("Acharagma", "Cephalocereus", "Chamaecereus", "Echinopsis", "Eriosyce", "Espostoa",
      "Homalocephala", "Lophocereus", "Lophophora", "Matucana", "Pachycereus", "Rapicactus")
  )
})
