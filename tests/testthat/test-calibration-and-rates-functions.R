# Unit tests for evaluate_calibration_schemes(), evaluate_identification_rates(),
# and the structural guard forbidding loose analysis-*.R scripts in inst/scripts/.

test_that("evaluate_calibration_schemes() summarizes three schemes into 15 rows and 11 exact columns", {
  tmp_dating <- file.path(tempdir(), paste0("pc_cal_schemes_", Sys.getpid()))
  unlink(tmp_dating, recursive = TRUE)
  on.exit(unlink(tmp_dating, recursive = TRUE), add = TRUE)

  nwk <- paste0(
    "((Talinum_afrum:1,Talinum_arnottii:1):0.4,",
    "(Leuenbergeria_bleo:1.2,((Airampoa_corrugata:0.5,Airampoa_erectoclada:0.5):0.5,",
    "((Acharagma_aguirreanum:0.4,Acharagma_roseanum:0.4):0.3,",
    "(Acanthocalycium_leucanthum:0.4,Acanthocalycium_spiniflorum:0.4):0.3):0.3):0.2):0.2);"
  )
  base_tr <- ape::read.tree(text = nwk)
  expect_true(ape::is.ultrametric(base_tr))

  schemes <- c("Zuntini2024_young", "RamirezBarahona2020", "Arakaki2011")
  scales <- c(40, 30, 25)
  for (k in seq_along(schemes)) {
    d <- file.path(tmp_dating, schemes[k])
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    tr_ml <- base_tr
    tr_ml$edge.length <- tr_ml$edge.length * scales[k]
    ape::write.tree(tr_ml, file.path(d, "BestTree_treePL.tree"))

    reps <- lapply(c(0.9, 1.0, 1.1), function(mult) {
      r <- tr_ml
      r$edge.length <- r$edge.length * mult
      r
    })
    class(reps) <- "multiPhylo"
    ape::write.tree(reps, file.path(d, "bsTree_treePL.tree"))
  }

  out_csv <- file.path(tmp_dating, "TABLE_ages_calibration_schemes.csv")
  tab <- suppressMessages(evaluate_calibration_schemes(
    dating_dir = tmp_dating,
    scheme_dirs = schemes,
    write_table = TRUE,
    table_file = out_csv,
    verify_bundled_scheme1 = FALSE,
    overwrite = FALSE
  ))

  expected_cols <- c(
    "scheme", "scheme_dir", "fixed_age", "node",
    "age_ml", "lo95", "hi95", "n_replicates",
    "age_ta_mean", "ta_lo95", "ta_hi95"
  )
  expect_s3_class(tab, "data.frame")
  expect_identical(names(tab), expected_cols)
  expect_identical(nrow(tab), 15L)
  expect_identical(tab$scheme, rep(1:3, each = 5L))
  expect_identical(tab$scheme_dir, rep(schemes, each = 5L))
  expect_identical(
    tab$node,
    rep(c("root", "Cactaceae_crown", "Cactoideae_without_Blossfeldia_crown",
          "Cacteae_crown", "Opuntioideae_crown"), times = 3L)
  )
  expect_identical(tab$n_replicates, rep(3L, 15L))

  # Analytical ages for scheme 1 (scale = 40): depths 1.4, 1.2, 0.7, 0.4, 0.5
  s1 <- tab[tab$scheme == 1L, ]
  expect_equal(s1$age_ml, c(1.4, 1.2, 0.7, 0.4, 0.5) * 40, tolerance = 1e-8)
  expect_true(all(s1$lo95 < s1$age_ml & s1$age_ml < s1$hi95))
  expect_true(all(is.na(tab$age_ta_mean)))

  expect_true(file.exists(out_csv))
  disk_tab <- utils::read.csv(
    out_csv,
    stringsAsFactors = FALSE,
    colClasses = c(age_ta_mean = "numeric", ta_lo95 = "numeric", ta_hi95 = "numeric")
  )
  expect_equal(disk_tab, tab, tolerance = 1e-8)
})

test_that("internal specimen-holdout helpers normalize vouchers, binomials, ties and precision metrics", {
  # Voucher normalization
  expect_identical(
    PhyloCactus:::.bc_rates_voucher_key(c("LFM 005", "MEXU:Hernandez H. 2320", "1234", "AB-9", NA)),
    c("lfm#005", "mexu#2320", "1234", "ab9", "")
  )
  expect_identical(
    PhyloCactus:::.bc_rates_norm_key(c("S142-A6", " isolate_01 ", NA)),
    c("s142a6", "isolate01", "")
  )

  # Binomial stripping of infraspecific epithets
  expect_identical(
    PhyloCactus:::.bc_rates_binomial(c(
      "Pseudorhipsalis_amazonica_subsp._panamensis",
      "Coryphantha_elephantidens_ssp_bumamma",
      "Mammillaria_heyderi_var._meiacantha",
      "Opuntia_ficus_indica",
      NA_character_
    )),
    c(
      "Pseudorhipsalis_amazonica",
      "Coryphantha_elephantidens",
      "Mammillaria_heyderi",
      "Opuntia_ficus_indica",
      NA_character_
    )
  )

  # Top-hit tie resolution (states 1, 2, 3)
  t1 <- PhyloCactus:::.bc_rates_tie_answer(c("Opuntia_ficus_indica", "Opuntia_ficus_indica"))
  expect_identical(t1, list(state = 1L, species = "Opuntia_ficus_indica", genus = "Opuntia"))

  t2 <- PhyloCactus:::.bc_rates_tie_answer(c("Opuntia_humifusa", "Opuntia_ficus_indica"))
  expect_identical(t2, list(state = 2L, species = NA_character_, genus = "Opuntia"))

  t3 <- PhyloCactus:::.bc_rates_tie_answer(c("Opuntia_humifusa", "Cylindropuntia_imbricata"))
  expect_identical(t3, list(state = 3L, species = NA_character_, genus = NA_character_))

  # Outcome classification and precision_species / rate_wrong_species arithmetic
  rows_df <- data.frame(
    locus = c("matK", "matK", "matK", "ITS", "ITS"),
    query = paste0("ACC", 1:5, ".1"),
    group = c(1L, 1L, 2L, 1L, 1L),
    removed_records = 1L,
    training_records = 20L,
    true_species = c("Opuntia_a", "Opuntia_b", "Opuntia_c", "Cereus_a", "Cereus_b"),
    true_genus = c("Opuntia", "Opuntia", "Opuntia", "Cereus", "Cereus"),
    specimen = paste0("acc ACC", 1:5),
    stratum = c("present", "present", "present", "absent", "absent"),
    idtaxa_state = c(1L, 1L, 3L, 2L, 1L),
    idtaxa_species = c("Opuntia_a", "Opuntia_a", NA, NA, "Cereus_a"),
    idtaxa_genus = c("Opuntia", "Opuntia", NA, "Cereus", "Cereus"),
    idtaxa_reason = c(NA, NA, "low_confidence", "below_species_threshold", NA),
    idtaxa_species_confidence = c(85, 70, 30, 58, 65),
    idtaxa_species_threshold = c(66.9, 66.9, 66.9, 60.9, 60.9),
    blast_state = c(1L, 1L, 2L, 1L, 1L),
    blast_species = c("Opuntia_a", "Opuntia_b", NA, "Cereus_a", "Opuntia_a"),
    blast_genus = c("Opuntia", "Opuntia", "Opuntia", "Cereus", "Opuntia"),
    blast_reason = NA_character_,
    blast_bitscore = c(900, 910, 880, 850, 840),
    blast_tied_hits = c(1L, 1L, 2L, 1L, 1L),
    nn_state = c(1L, 3L, 1L, 1L, 2L),
    nn_species = c("Opuntia_a", NA, "Opuntia_a", "Cereus_a", NA),
    nn_genus = c("Opuntia", NA, "Opuntia", "Cereus", "Opuntia"),
    nn_reason = c(NA, "tie_across_genera", NA, NA, NA),
    nn_distance = c(0, 0.01, 0.005, 0.004, 0.02),
    stringsAsFactors = FALSE
  )
  rows_df$idtaxa <- PhyloCactus:::.bc_rates_outcome(
    rows_df$idtaxa_state, rows_df$idtaxa_species, rows_df$idtaxa_genus,
    rows_df$true_species, rows_df$true_genus
  )
  rows_df$blast <- PhyloCactus:::.bc_rates_outcome(
    rows_df$blast_state, rows_df$blast_species, rows_df$blast_genus,
    rows_df$true_species, rows_df$true_genus
  )
  rows_df$nn <- PhyloCactus:::.bc_rates_outcome(
    rows_df$nn_state, rows_df$nn_species, rows_df$nn_genus,
    rows_df$true_species, rows_df$true_genus
  )

  expect_identical(
    rows_df$idtaxa,
    c("species_correct", "wrong_species", "abstention", "genus_correct", "wrong_species")
  )

  s <- PhyloCactus:::.bc_rates_summarise(rows_df, workers = 2L, elapsed_mins = 1.5)
  expect_identical(nrow(s$rates), 9L)
  id_both <- s$rates[s$rates$method == "IdTaxa" & s$rates$stratum == "both", ]
  # 5 queries: 1 species_correct, 2 wrong_species (3 species_answers -> precision_species = 1/3 = 0.333),
  # rate_wrong_species = 2/5 = 0.4
  expect_identical(id_both$queries, 5L)
  expect_identical(id_both$species_answers, 3L)
  expect_equal(id_both$precision_species, 0.333)
  expect_equal(id_both$rate_wrong_species, 0.400)
  expect_identical(id_both$genus_right_any_rank, 4L)

  # Reuse mode in evaluate_identification_rates(overwrite = FALSE)
  tmp_rates <- file.path(tempdir(), paste0("pc_id_rates_", Sys.getpid()))
  unlink(tmp_rates, recursive = TRUE)
  on.exit(unlink(tmp_rates, recursive = TRUE), add = TRUE)
  dir.create(tmp_rates, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(rows_df, file.path(tmp_rates, "TABLE_rates_rows.csv"), row.names = FALSE)
  utils::write.csv(s$rates, file.path(tmp_rates, "TABLE_rates.csv"), row.names = FALSE)

  expect_message(
    reused <- evaluate_identification_rates(output_dir = tmp_rates, overwrite = FALSE),
    "Reusing existing identification-rate tables"
  )
  expect_named(reused, c("rates", "rows", "by_locus", "paired", "timing", "summary_lines"))
  expect_equal(reused$rates, s$rates)
  expect_identical(nrow(reused$rows), 5L)
  expect_null(reused$timing)
  expect_true(any(grepl("Identification rates of the library", reused$summary_lines, fixed = TRUE)))
})

test_that("inst/scripts holds only the six official tutorial scripts and zero loose analysis scripts", {
  check_scripts_dir <- function(dir_path) {
    all_entries <- list.files(dir_path, all.files = TRUE, no.. = TRUE)
    expect_length(all_entries, 6L)
    expect_true(all(grepl("^tutorial-[1-6]-.*\\.R$", all_entries)),
                info = paste("Unexpected files in scripts directory:", paste(all_entries, collapse = ", ")))
    expect_false(any(grepl("^analysis-", all_entries)))

    t2 <- readLines(file.path(dir_path, "tutorial-2-cactus-phylogeny-inference.R"), warn = FALSE)
    expect_true(any(grepl("evaluate_calibration_schemes\\(", t2)))
    expect_false(any(grepl("analysis-calibration-schemes\\.R", t2)))

    t6 <- readLines(file.path(dir_path, "tutorial-6-cactus-barcoding-identification.R"), warn = FALSE)
    expect_true(any(grepl("evaluate_identification_rates\\(", t6)))
    expect_false(any(grepl("analysis-identification-rates\\.R", t6)))
  }

  src_scripts <- testthat::test_path("..", "..", "inst", "scripts")
  if (dir.exists(src_scripts)) {
    check_scripts_dir(src_scripts)
  }

  inst_scripts <- system.file("scripts", package = "PhyloCactus")
  if (nzchar(inst_scripts) && dir.exists(inst_scripts)) {
    check_scripts_dir(inst_scripts)
  }

  src_vignettes <- testthat::test_path("..", "..", "vignettes")
  if (dir.exists(src_vignettes)) {
    v2 <- readLines(file.path(src_vignettes, "tutorial-2-cactus-phylogeny-inference.Rmd"), warn = FALSE)
    expect_true(any(grepl("evaluate_calibration_schemes\\(", v2)))
    expect_false(any(grepl("analysis-calibration-schemes\\.R", v2)))

    v6 <- readLines(file.path(src_vignettes, "tutorial-6-cactus-barcoding-identification.Rmd"), warn = FALSE)
    expect_true(any(grepl("evaluate_identification_rates\\(", v6)))
    expect_false(any(grepl("analysis-identification-rates\\.R", v6)))
  }
})
