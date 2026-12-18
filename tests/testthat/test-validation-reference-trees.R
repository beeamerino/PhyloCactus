# Validation sets A1 to A4 without pre-pruning published trees by the species checklist:
# A1_shared_species_all, A2_shared_species_mined, A3_shared_genera, A4_all_present_species.

test_that("the tree-space style uses the chronological 6-tree palette, shapes and dynamic (n) labels", {
  st <- PhyloCactus:::.tree_space_style()
  trees <- c("FocalTree", "Amaral", "Zuntini", "deVos", "Thompson", "Carruthers")
  expect_identical(names(st$palette), trees)
  expect_identical(st$palette, phylocactus_colours("trees")[trees])
  expect_identical(st$shapes, c(FocalTree = 16, Amaral = 18, Zuntini = 17, deVos = 4, Thompson = 15, Carruthers = 8))
  expect_false(anyDuplicated(unname(st$shapes)) > 0)
  expect_length(st$labels, 6L)
  expect_match(st$raw_labels[["Thompson"]], "2026", fixed = TRUE)

  st_n <- PhyloCactus:::.tree_space_style(n_species = c(
    FocalTree = 1180L, Amaral = 903L, Zuntini = 217L,
    deVos = 172L, Thompson = 1052L, Carruthers = 1142L
  ))
  expect_identical(st_n$raw_labels[["FocalTree"]], "This study (1,180)")
  expect_identical(st_n$raw_labels[["Thompson"]], "Thompson et al., 2026 (1,052)")
  expect_identical(st_n$raw_labels[["Carruthers"]], "Carruthers et al., 2026 (1,142)")

  st2 <- PhyloCactus:::.tree_space_style(c(Carruthers = "Carruthers 2026"))
  expect_identical(eval(st2$labels[[6]]), "Carruthers 2026")
})

test_that("plot_tree_space() draws Carruthers and handles both dynamic n_species/var_axis*_pct and fallback CSVs", {
  co <- data.frame(
    analysis_id = "A1_shared_species_all", analysis_label = "60 shared species (3 trees)",
    tree = c("FocalTree", "Zuntini", "Carruthers"),
    Dimension_1 = c(-0.1, 0.05, 0.05), Dimension_2 = c(0, 0.1, -0.1), metric = "RF"
  )
  expect_no_warning(p <- plot_tree_space(co, metric = "RF"))
  expect_s3_class(p, "ggplot")

  co_full <- cbind(co, n_species = c(1180L, 217L, 1142L), var_axis1_pct = 46.3, var_axis2_pct = 31.0)
  expect_no_warning(p2 <- plot_tree_space(co_full, metric = "RF"))
  expect_s3_class(p2, "ggplot")
})

.rt_inputs_4sets <- function() {
  d <- tempfile("rt4_"); dir.create(d)
  sp_acc <- c("Leuenbergeria_bleo", "Leuenbergeria_zinniiflora",
              "Opuntia_ficus_indica", "Opuntia_robusta", "Opuntia_stricta",
              "Cereus_jamacaru", "Cereus_hildmannianus", "Cereus_fernambucensis",
              "Parodia_graessneri", "Parodia_haselbergii")
  trees <- c(
    FocalTree  = "((Leuenbergeria_bleo,Leuenbergeria_zinniiflora),((Opuntia_ficus_indica,(Opuntia_robusta,Opuntia_stricta)),((Cereus_jamacaru,(Cereus_hildmannianus,Cereus_fernambucensis)),(Parodia_graessneri,Parodia_haselbergii))));",
    Thompson   = "((Leuenbergeria_bleo,Leuenbergeria_zinniiflora),(((Opuntia_ficus_indica,Opuntia_robusta),Opuntia_stricta),((Cereus_jamacaru,(Cereus_hildmannianus,Cereus_fernambucensis)),(Parodia_graessneri,(Parodia_haselbergii,Parodia_unaccepted)))));",
    Amaral     = "((Leuenbergeria_bleo,Leuenbergeria_zinniiflora),((Opuntia_ficus_indica,(Opuntia_robusta,Opuntia_stricta)),(((Cereus_jamacaru,Cereus_hildmannianus),Cereus_fernambucensis),(Parodia_graessneri,Escobaria_unaccepted))));",
    Carruthers = "((Leuenbergeria_bleo,Leuenbergeria_zinniiflora),(((Opuntia_ficus_indica,Opuntia_stricta),Opuntia_robusta),((Cereus_jamacaru,(Cereus_fernambucensis,Cereus_hildmannianus)),(Parodia_graessneri,Tunilla_unaccepted))));",
    Zuntini    = "(((Leuenbergeria_bleo,Leuenbergeria_zinniiflora),Opuntia_ficus_indica),(Cereus_jamacaru,Parodia_unaccepted_z));"
  )
  paths <- vapply(names(trees), function(nm) {
    f <- file.path(d, paste0(nm, ".tree")); writeLines(trees[[nm]], f); f
  }, character(1))
  genus <- sub("_.*", "", sp_acc)
  ck <- file.path(d, "checklist.csv")
  utils::write.csv(data.frame(pureName = gsub("_", " ", sp_acc), Family = "Cactaceae"), ck, row.names = FALSE)
  cm <- file.path(d, "constraints.csv")
  utils::write.csv(data.frame(Genus = genus, Specie_name = sp_acc, Clade = genus, Subfam = "Cactoideae",
                              Family = "Cactaceae", Annot_level_1 = NA, Annot_level_2 = NA,
                              Annot_level_3 = NA, Annot_level_4 = NA), cm, row.names = FALSE)
  list(dir = d, trees = as.list(paths), checklist = ck, constraints = cm)
}

test_that("validate_phylogenies() produces four distinct comparison sets A1 to A4 and retains non-checklist species in A4", {
  skip_if_not_installed("TreeDist")
  inp <- .rt_inputs_4sets()
  out <- file.path(inp$dir, "out")
  suppressMessages(suppressWarnings(validate_phylogenies(
    trees_mapping_list = inp$trees, checklist_csv = inp$checklist, constraints_map = inp$constraints,
    out_dir = out, min_tips = 4L
  )))
  co <- utils::read.csv(file.path(out, "tables", "SUPP_tree_space_coordinates.csv"), stringsAsFactors = FALSE)
  dt <- utils::read.csv(file.path(out, "tables", "TABLE_pairwise_tree_distances_main.csv"), stringsAsFactors = FALSE)
  ds <- utils::read.csv(file.path(out, "tables", "TABLE_comparison_dataset_summary_main.csv"), stringsAsFactors = FALSE)

  expect_setequal(unique(co$analysis_id), c("A1_shared_species_all", "A2_shared_species_mined",
                                            "A3_shared_genera", "A4_all_present_species"))
  # A1 shares 3 species with Zuntini (< min_tips 4, wait: Zuntini shares Leuenbergeria_bleo, Opuntia_ficus_indica, Cereus_jamacaru = 3, plus Parodia_unaccepted_z not in FocalTree)
  # Check A2_shared_species_mined has the 4 mined trees (FocalTree, Thompson, Amaral, Carruthers), excluding Zuntini
  a2_trees <- unique(ds$tree[ds$analysis_id == "A2_shared_species_mined"])
  expect_setequal(a2_trees, c("FocalTree", "Thompson", "Amaral", "Carruthers"))
  # Check A3_shared_genera retains all 4 shared genera (including Parodia, sampled in Zuntini only as Parodia_unaccepted_z)
  sh_gen <- utils::read.csv(file.path(out, "tables", "SUPP_shared_genera_all.csv"), stringsAsFactors = FALSE)
  expect_setequal(sh_gen$genus, c("Leuenbergeria", "Opuntia", "Cereus", "Parodia"))
  # Check A4_all_present_species retains all tips of Thompson (11, including Parodia_unaccepted)
  expect_identical(ds$n_tips_retained[ds$analysis_id == "A4_all_present_species" & ds$tree == "Thompson"], 11L)
  expect_true(all(c("n_species", "var_axis1_pct", "var_axis2_pct") %in% names(co)))
  expect_identical(unique(co$n_species[co$tree == "Thompson"]), 11L)
  expect_true(all(co$var_axis1_pct > 0 & co$var_axis1_pct <= 100, na.rm = TRUE))
  d4_rf <- dt[dt$analysis_id == "A4_all_present_species" & dt$metric == "RF", ]
  expect_true(all(d4_rf$distance > 0 & d4_rf$distance < 1, na.rm = TRUE))
})

test_that("compute_full_tree_rf() is zero only for identical trees and penalises unshared terminals", {
  t1 <- ape::read.tree(text = "((A,B),(C,(D,E)));")
  t2 <- ape::read.tree(text = "((A,B),(C,(D,E)));")
  t3 <- ape::read.tree(text = "((A,B),(C,(D,(E,F_extra))));")
  r_same <- compute_full_tree_rf(list(t1 = t1, t2 = t2), min_tips = 4L)
  expect_equal(r_same$distance["t1", "t2"], 0)
  r_extra <- compute_full_tree_rf(list(t1 = t1, t3 = t3), min_tips = 4L)
  # t1 has 2 internal + 5 terminal = 7 splits; t3 has 3 internal + 6 terminal = 9 splits;
  # they share 2 internal + 5 terminal = 7 splits -> RF = 1 - 14 / 16 = 0.125
  expect_equal(r_extra$distance["t1", "t3"], 0.125)
})
