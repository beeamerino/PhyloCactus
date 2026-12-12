# Decision of BMM (15-10, Phase 12, D-b part 2): the family filter of validate_phylogenies() keeps the
# species of Cactaceae in the checklist (Korotkova et al. 2021), not the species of the constraint
# table. Before, a species of Cactaceae in a published tree and absent from the focal sampling was
# removed with the outgroups (19 species of the tree of Zuntini et al. 2024 and 2 of the tree of
# de Vos et al. 2025 in the run of Phase 12). Written before the code.

# The checklist is not distributed with the package (closure of 0.5.2, phase 2): the test of the real
# file runs where PHYLOCACTUS_CHECKLIST names it, and the synthetic workbook of testdata/ covers the
# reader everywhere else (test-distributed-data-0-5-3.R).
.ff_checklist <- function() {
  f <- Sys.getenv("PHYLOCACTUS_CHECKLIST")
  skip_if(!nzchar(f) || !file.exists(f), "PHYLOCACTUS_CHECKLIST is not set")
  f
}

test_that("the family names come from the sheet of the family in the checklist", {
  skip_if_not_installed("readxl")
  f <- .ff_checklist()
  cac <- PhyloCactus:::.checklist_family_names(f, family = "Cactaceae")
  # Species of Cactaceae absent from the constraint table are kept
  for (s in c("Acanthocereus_maculatus", "Chamaecereus_silvestrii", "Borzicactus_ventimigliae",
              "Parodia_graessneri", "Leuenbergeria_bleo"))
    expect_true(s %in% cac, info = s)
  # Species of Anacampserotaceae, in the checklist and in the constraint table, are removed
  for (s in c("Anacampseros_kurtzii", "Talinopsis_frutescens"))
    expect_false(s %in% cac, info = s)
  sheet <- readxl::read_excel(f, sheet = "Cactaceae")
  expect_setequal(cac, unique(PhyloCactus:::standardize_taxon(sheet$pureName)))
})

test_that("a CSV checklist gives the family from its Family column, and stops without one", {
  csv <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(pureName = c("Opuntia ficus-indica", "Anacampseros retusa"),
                              Family = c("Cactaceae", "Anacampserotaceae")), csv, row.names = FALSE)
  expect_identical(PhyloCactus:::.checklist_family_names(csv, family = "Cactaceae"), "Opuntia_ficus_indica")
  bad <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(pureName = "Opuntia ficus-indica"), bad, row.names = FALSE)
  expect_error(PhyloCactus:::.checklist_family_names(bad, family = "Cactaceae"), "family", ignore.case = TRUE)
})

test_that("the family filter of validate_phylogenies() drops outgroups without pruning non-checklist family tips", {
  b <- paste(deparse(body(PhyloCactus::validate_phylogenies)), collapse = "\n")
  expect_true(grepl(".checklist_family_names(checklist_csv", b, fixed = TRUE))
  expect_true(grepl(".checklist_accepted_species(checklist_csv", b, fixed = TRUE))
  expect_false(grepl("setdiff(tr_before$tip.label, cactaceae_tips)", b, fixed = TRUE))

  skip_if_not_installed("TreeDist")
  d <- withr::local_tempdir()
  t_focal <- "((Portulaca_oleracea,Anacampseros_retusa),(Leuenbergeria_bleo,((Opuntia_robusta,Opuntia_stricta),(Cereus_jamacaru,Parodia_graessneri))));"
  t_ref   <- "((Portulaca_oleracea,Anacampseros_retusa),(Leuenbergeria_bleo,((Opuntia_robusta,Opuntia_stricta),(Cereus_jamacaru,Parodia_synonym))));"
  f1 <- file.path(d, "focal.tree"); writeLines(t_focal, f1)
  f2 <- file.path(d, "ref.tree");   writeLines(t_ref, f2)
  ck <- file.path(d, "ck.csv")
  utils::write.csv(data.frame(
    pureName = c("Leuenbergeria bleo", "Opuntia robusta", "Opuntia stricta",
                 "Cereus jamacaru", "Parodia graessneri",
                 "Portulaca oleracea", "Anacampseros retusa"),
    Family   = c(rep("Cactaceae", 5), "Portulacaceae", "Anacampserotaceae")
  ), ck, row.names = FALSE)
  cm <- file.path(d, "cm.csv")
  utils::write.csv(data.frame(
    Genus = c("Leuenbergeria", "Opuntia", "Opuntia", "Cereus", "Parodia", "Portulaca", "Anacampseros"),
    Specie_name = c("Leuenbergeria_bleo", "Opuntia_robusta", "Opuntia_stricta",
                    "Cereus_jamacaru", "Parodia_graessneri", "Portulaca_oleracea", "Anacampseros_retusa"),
    Clade = c("Leuenbergeria", "Opuntieae", "Opuntieae", "BCT", "Notocacteae", "Portulaca", "Anacampseros"),
    Subfam = c("Leuenbergerioideae", "Opuntioideae", "Opuntioideae", "Cactoideae", "Cactoideae", "Portulacoideae", "Anacampserotoideae"),
    Family = c(rep("Cactaceae", 5), "Portulacaceae", "Anacampserotaceae")
  ), cm, row.names = FALSE)

  out <- file.path(d, "val")
  suppressMessages(suppressWarnings(validate_phylogenies(
    trees_mapping_list = list(FocalTree = f1, Amaral = f2),
    checklist_csv = ck, constraints_map = cm, out_dir = out, min_tips = 4L
  )))
  aud <- utils::read.csv(file.path(out, "tables", "SUPP_checklist_audit_summary.csv"), stringsAsFactors = FALSE)
  expect_identical(aud$species_outgroup_removed, c(2L, 2L))
  expect_identical(aud$species_family_retained, c(5L, 5L))
  expect_identical(aud$species_not_in_checklist, c(0L, 1L))
  # Parodia is preserved in shared genera even though Amaral sampled it under Parodia_synonym
  sh_gen <- utils::read.csv(file.path(out, "tables", "SUPP_shared_genera_all.csv"), stringsAsFactors = FALSE)
  expect_true("Parodia" %in% sh_gen$genus)
})
