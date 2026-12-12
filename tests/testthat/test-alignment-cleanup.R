test_that("run_joint_realignment() cleans up its temporary per-marker files even when the underlying MAFFT run fails (real function call)", {
  skip_if_not_installed("Biostrings")

  tmp_dir <- withr::local_tempdir()
  input_dir <- file.path(tmp_dir, "raw")
  output_fasta_dir <- file.path(tmp_dir, "fasta_out")
  output_aln_dir <- file.path(tmp_dir, "aln_out")
  dir.create(input_dir, recursive = TRUE)

  seqs <- Biostrings::DNAStringSet(c(sp1 = "ACGTACGTACGT", sp2 = "ACGTACGTACGA"))
  Biostrings::writeXStringSet(seqs, file.path(input_dir, "marker1.fasta"))

  # This test targets the tryCatch/finally cleanup block itself, so it does not require (or
  # skip based on) a real `mafft` installation: whether MAFFT is present and succeeds, or is
  # absent and the run fails with a non-zero exit status, the TEMP_* files staged in
  # output_fasta_dir must never be left behind afterward.
  suppressMessages(try(
    run_joint_realignment(input_dir, output_fasta_dir, output_aln_dir),
    silent = TRUE
  ))

  leftover_temp_files <- list.files(output_fasta_dir, pattern = "^TEMP_", full.names = TRUE)
  expect_length(leftover_temp_files, 0)
})

test_that("clean_taxonomic_names() matches the header format the package itself writes", {
  skip_if_not_installed("Biostrings")

  # The function compared underscore-joined binomials taken from the FASTA header against
  # space-separated names taken from the checklist, so keep_idx was empty for every header this
  # package writes, and the exported file held no sequences. No run called it, so the defect never
  # showed. The two sides are normalised before they are compared.
  tmp <- withr::local_tempdir()

  fasta <- file.path(tmp, "matK.fasta")
  Biostrings::writeXStringSet(
    Biostrings::DNAStringSet(stats::setNames(
      c(paste(rep("A", 120), collapse = ""),
        paste(rep("C", 120), collapse = ""),
        paste(rep("G", 120), collapse = "")),
      c("Opuntia_ficus-indica", "Mammillaria_polyedra|AY015284.1|12", "Nothing_here"))),
    fasta
  )

  checklist <- file.path(tmp, "checklist.csv")
  utils::write.csv(data.frame(pureName = c("Opuntia ficus-indica", "Mammillaria polyedra")),
                   checklist, row.names = FALSE)

  out <- clean_taxonomic_names(raw_input_fasta = fasta, checklist_path = checklist,
                               output_clean_dir = file.path(tmp, "clean"))
  kept <- Biostrings::readDNAStringSet(out)

  expect_equal(length(kept), 2L)
  expect_setequal(names(kept), c("Opuntia ficus-indica", "Mammillaria polyedra"))
  expect_false("Nothing here" %in% names(kept))
})

test_that("clean_taxonomic_names() keeps hyphenated epithets whole", {
  skip_if_not_installed("Biostrings")

  # The separator inside a hyphenated epithet is written as a hyphen in the checklist, and as a
  # hyphen or an underscore in the headers, depending on which stage wrote them. All three spellings
  # have to reach the same accepted name, and the epithet has to survive: reducing the binomial to
  # its first two fragments merged every "Opuntia ficus-*" into one species.
  tmp <- withr::local_tempdir()

  fasta <- file.path(tmp, "rbcL.fasta")
  Biostrings::writeXStringSet(
    Biostrings::DNAStringSet(stats::setNames(
      rep(paste(rep("A", 120), collapse = ""), 3L),
      c("Opuntia_ficus-indica", "Opuntia_ficus_indica", "Opuntia_ficus-barbara"))),
    fasta
  )

  checklist <- file.path(tmp, "checklist.csv")
  utils::write.csv(data.frame(pureName = c("Opuntia ficus-indica", "Opuntia ficus-barbara")),
                   checklist, row.names = FALSE)

  out <- clean_taxonomic_names(raw_input_fasta = fasta, checklist_path = checklist,
                               output_clean_dir = file.path(tmp, "clean"))
  kept <- Biostrings::readDNAStringSet(out)

  # The two spellings of ficus-indica are one species, deduplicated to one record; ficus-barbara is
  # a different one and survives as itself.
  expect_setequal(names(kept), c("Opuntia ficus-indica", "Opuntia ficus-barbara"))
  expect_equal(length(kept), 2L)
})

.parse_test_provenance_json <- function(path) {
  txt <- readLines(path, warn = FALSE, encoding = "UTF-8")
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    return(jsonlite::fromJSON(paste(txt, collapse = "\n"), simplifyVector = TRUE))
  }
  out <- list()
  for (ln in txt) {
    m <- regexec('^\\s*"([^"]+)":\\s*(.+?)\\s*,?\\s*$', ln)
    h <- regmatches(ln, m)[[1]]
    if (length(h) == 3L) {
      val <- h[3]
      if (identical(val, "null")) {
        out[[h[2]]] <- NULL
      } else if (grepl('^".*"$', val)) {
        out[[h[2]]] <- gsub('^"|"$', "", val)
      } else {
        out[[h[2]]] <- as.integer(val)
      }
    }
  }
  out
}

test_that("clean_taxonomic_names() writes provenance JSON and classifies provisional_name, not_in_checklist and duplicate_name", {
  skip_if_not_installed("Biostrings")
  tmp <- withr::local_tempdir()

  seq120 <- function(ch) paste(rep(ch, 120L), collapse = "")
  fasta <- file.path(tmp, "matK.fasta")
  Biostrings::writeXStringSet(
    Biostrings::DNAStringSet(c(
      "Opuntia_ficus-indica|ACC001.1" = seq120("A"),
      "Opuntia_ficus_indica|ACC002.1" = seq120("C"),
      "Eriosyce sp. PB-2018a|MF167077.1" = seq120("G"),
      "Eriosyce_aff_odieri_HMVB-2023a|OR826375.1" = seq120("T"),
      "Cylindropuntia_x_tetracantha|KJ000010.1" = seq120("A"),
      "Eriosyce_choapensis|PP000001.1" = seq120("C"),
      "Gymnocalycium_affine|PP000002.1" = seq120("G"),
      "Arequipa_spinosissima|PP000003.1" = seq120("T"),
      "Mammillaria_polyedra|AY015284.1" = seq120("A")
    )),
    fasta
  )

  checklist <- file.path(tmp, "CactaceaeFullList_2026_07_01_custom.csv")
  utils::write.csv(
    data.frame(pureName = c("Opuntia ficus-indica", "Mammillaria polyedra", "Eriosyce odieri"),
               stringsAsFactors = FALSE),
    checklist,
    row.names = FALSE
  )

  clean_dir <- file.path(tmp, "clean_drop")
  out <- clean_taxonomic_names(
    raw_input_fasta = fasta,
    checklist_path = checklist,
    output_clean_dir = clean_dir
  )
  kept <- Biostrings::readDNAStringSet(out)
  expect_identical(names(kept), c("Opuntia ficus-indica", "Mammillaria polyedra"))
  expect_identical(as.character(kept[["Opuntia ficus-indica"]]), seq120("A"))

  prov_file <- file.path(clean_dir, "matK_clean_names_provenance.json")
  expect_true(file.exists(prov_file))
  prov <- .parse_test_provenance_json(prov_file)
  expect_identical(prov$checklist_file, "CactaceaeFullList_2026_07_01_custom.csv")
  expect_identical(prov$checklist_export_date, "2026-07-01")
  expect_identical(prov$checklist_md5, unname(tools::md5sum(checklist)))
  expect_equal(as.integer(prov$n_checklist_names), 3L)
  expect_identical(prov$package_version, as.character(utils::packageVersion("PhyloCactus")))
  expect_match(prov$run_timestamp, "^[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}:[0-9]{2}")

  drop_file <- file.path(clean_dir, "matK_clean_names_dropped_or_flagged.csv")
  expect_true(file.exists(drop_file))
  rep_df <- utils::read.csv(drop_file, stringsAsFactors = FALSE)
  expect_identical(
    names(rep_df),
    c("accession", "original_name", "reason", "locus", "action", "selection_criterion")
  )
  expect_equal(nrow(rep_df), 7L)
  expect_identical(unique(rep_df$action), "dropped")
  expect_identical(unique(rep_df$locus), "matK")

  by_acc <- stats::setNames(rep_df$reason, rep_df$accession)
  expect_identical(unname(by_acc["ACC002.1"]), "duplicate_name")
  expect_identical(unname(by_acc["MF167077.1"]), "provisional_name")
  expect_identical(unname(by_acc["OR826375.1"]), "provisional_name")
  expect_identical(unname(by_acc["KJ000010.1"]), "provisional_name")
  # Valid Latin epithets starting with "aff..." or "sp..." are clean binomials, never misclassified as provisional
  expect_identical(unname(by_acc["PP000001.1"]), "not_in_checklist")
  expect_identical(unname(by_acc["PP000002.1"]), "not_in_checklist")
  expect_identical(unname(by_acc["PP000003.1"]), "not_in_checklist")

  dup_crit <- rep_df$selection_criterion[rep_df$accession == "ACC002.1"]
  expect_match(dup_crit, "first_in_input_order_retained", fixed = TRUE)
  expect_match(dup_crit, "ACC001.1", fixed = TRUE)

  # on_missing = "flag" retains unmatched names and marks them flagged while still dropping duplicates
  flag_dir <- file.path(tmp, "clean_flag")
  out_flag <- clean_taxonomic_names(
    raw_input_fasta = fasta,
    checklist_path = checklist,
    output_clean_dir = flag_dir,
    on_missing = "flag"
  )
  kept_flag <- Biostrings::readDNAStringSet(out_flag)
  expect_equal(length(kept_flag), 8L)
  rep_flag <- utils::read.csv(file.path(flag_dir, "matK_clean_names_dropped_or_flagged.csv"), stringsAsFactors = FALSE)
  expect_identical(rep_flag$action[rep_flag$accession == "ACC002.1"], "dropped")
  expect_true(all(rep_flag$action[rep_flag$accession != "ACC002.1"] == "flagged"))
})

test_that("clean_taxonomic_names() writes a zero-row report with exact header when zero records are dropped", {
  skip_if_not_installed("Biostrings")
  tmp <- withr::local_tempdir()

  fasta <- file.path(tmp, "rbcL.fasta")
  Biostrings::writeXStringSet(
    Biostrings::DNAStringSet(c("Opuntia_ficus-indica|ACC1.1" = paste(rep("A", 120L), collapse = ""))),
    fasta
  )
  checklist <- file.path(tmp, "undated_checklist.csv")
  utils::write.csv(data.frame(pureName = "Opuntia ficus-indica", stringsAsFactors = FALSE),
                   checklist, row.names = FALSE)

  clean_dir <- file.path(tmp, "clean_zero")
  clean_taxonomic_names(raw_input_fasta = fasta, checklist_path = checklist, output_clean_dir = clean_dir)

  rep_df <- utils::read.csv(file.path(clean_dir, "rbcL_clean_names_dropped_or_flagged.csv"), stringsAsFactors = FALSE)
  expect_identical(
    names(rep_df),
    c("accession", "original_name", "reason", "locus", "action", "selection_criterion")
  )
  expect_equal(nrow(rep_df), 0L)

  prov <- .parse_test_provenance_json(file.path(clean_dir, "rbcL_clean_names_provenance.json"))
  expect_null(prov$checklist_export_date)
  expect_identical(prov$checklist_md5, unname(tools::md5sum(checklist)))
})

test_that("integrate_and_clean_markers() writes tables/TABLE_checklist_provenance.json", {
  skip_if_not_installed("Biostrings")
  tmp <- withr::local_tempdir()
  ing <- file.path(tmp, "in")
  outg <- file.path(tmp, "out")
  dir.create(ing, recursive = TRUE)
  dir.create(outg, recursive = TRUE)

  seq200 <- function(ch) paste(rep(ch, 200L), collapse = "")
  Biostrings::writeXStringSet(
    Biostrings::DNAStringSet(c("Opuntia_alpha|AA000001.1" = seq200("A"),
                               "Opuntia_beta|AA000002.1" = seq200("C"))),
    file.path(ing, "matK.fasta")
  )
  Biostrings::writeXStringSet(
    Biostrings::DNAStringSet(c("Portulaca_delta|OK000009.1" = seq200("G"))),
    file.path(outg, "ALN_masked_final_matK.fasta")
  )
  utils::write.csv(
    data.frame(species = c("Opuntia alpha", "Opuntia beta"), Marker_std = "matK",
               sid = c("AA000001.1", "AA000002.1"), stringsAsFactors = FALSE),
    file.path(tmp, "meta_in.csv"), row.names = FALSE
  )
  utils::write.csv(
    data.frame(species = "Portulaca delta", Marker_std = "matK",
               sid = "OK000009.1", stringsAsFactors = FALSE),
    file.path(tmp, "meta_out.csv"), row.names = FALSE
  )
  chk <- file.path(tmp, "CactaceaeFullList_2026_07_01_test.csv")
  utils::write.csv(
    data.frame(pureName = c("Opuntia alpha", "Opuntia beta", "Opuntia gamma"),
               RANK = "Species", family = "Cactaceae", stringsAsFactors = FALSE),
    chk, row.names = FALSE
  )

  out_dir <- file.path(tmp, "4_Cleaned")
  suppressMessages(integrate_and_clean_markers(
    ingroup_dir = ing,
    outgroup_dir = outg,
    output_dir = out_dir,
    accepted_list_file = chk,
    metadata_in_file = file.path(tmp, "meta_in.csv"),
    metadata_out_file = file.path(tmp, "meta_out.csv"),
    homology_check = FALSE
  ))

  prov_path <- file.path(out_dir, "tables", "TABLE_checklist_provenance.json")
  expect_true(file.exists(prov_path))
  prov <- .parse_test_provenance_json(prov_path)
  expect_identical(prov$checklist_file, "CactaceaeFullList_2026_07_01_test.csv")
  expect_identical(prov$checklist_export_date, "2026-07-01")
  expect_identical(prov$checklist_md5, unname(tools::md5sum(chk)))
  expect_equal(as.integer(prov$n_checklist_names), 3L)
  expect_identical(prov$package_version, as.character(utils::packageVersion("PhyloCactus")))
})

test_that("provisional classifier handles parenthesized qualifiers, brackets, nom. inval. and pure-letter isolate suffixes without false positives", {
  provisional_cases <- c(
    "Opuntia_albicarpa_(nom_inval)",
    "Opuntia albicarpa (nom. inval.)",
    "Eriosyce (aff.) odieri",
    "Eriosyce [cf.] odieri",
    "Eriosyce_odieri_HMVB",
    "Eriosyce odieri isolate ABC"
  )
  expect_identical(
    PhyloCactus:::.classify_unmatched_taxonomic_name(provisional_cases),
    rep("provisional_name", length(provisional_cases))
  )

  clean_non_checklist_cases <- c(
    "Gymnocalycium_monvillei_subsp_achirasense",
    "Gymnocalycium monvillei subsp. achirasense",
    "Opuntia_monacantha_f_jejuensis",
    "Cephalocereus_mezcalaensis_var_multiareolatus",
    "Eriosyce_aconcaguensis",
    "Gymnocalycium_affine",
    "Arequipa_spinosissima"
  )
  expect_identical(
    PhyloCactus:::.classify_unmatched_taxonomic_name(clean_non_checklist_cases),
    rep("not_in_checklist", length(clean_non_checklist_cases))
  )
})

test_that("clean_taxonomic_names(on_missing = 'flag') deduplicates unmatched records by normalized key and emits one row per reported accession", {
  skip_if_not_installed("Biostrings")
  tmp <- withr::local_tempdir()
  seq120 <- function(ch) paste(rep(ch, 120L), collapse = "")

  fasta <- file.path(tmp, "ITS.fasta")
  Biostrings::writeXStringSet(
    Biostrings::DNAStringSet(c(
      "Eriosyce aconcaguensis|PP000001.1" = seq120("A"),
      "Eriosyce_aconcaguensis|PP000002.1" = seq120("C"),
      "Opuntia_albicarpa_(nom_inval)|EU930380.1" = seq120("G"),
      "Opuntia_albicarpa_(nom_inval)|EU930382.1" = seq120("T"),
      "Opuntia_ficus-indica|ACC001.1" = seq120("A"),
      "Opuntia ficus_indica|ACC002.1" = seq120("C")
    )),
    fasta
  )
  checklist <- file.path(tmp, "checklist.csv")
  utils::write.csv(data.frame(pureName = "Opuntia ficus-indica", stringsAsFactors = FALSE),
                   checklist, row.names = FALSE)

  flag_dir <- file.path(tmp, "flag_dedup")
  out_fasta <- clean_taxonomic_names(
    raw_input_fasta = fasta,
    checklist_path = checklist,
    output_clean_dir = flag_dir,
    on_missing = "flag"
  )
  kept <- Biostrings::readDNAStringSet(out_fasta)
  expect_identical(
    names(kept),
    c("Eriosyce aconcaguensis", "Opuntia_albicarpa_(nom_inval)", "Opuntia ficus-indica")
  )

  rep_df <- utils::read.csv(file.path(flag_dir, "ITS_clean_names_dropped_or_flagged.csv"), stringsAsFactors = FALSE)
  # Every reported accession appears at most once, and dropped + kept equals input sequence count (6)
  expect_false(anyDuplicated(rep_df$accession) > 0L)
  expect_equal(nrow(rep_df), 5L)
  expect_equal(sum(rep_df$action == "dropped") + length(kept), 6L)

  expect_identical(rep_df$action[rep_df$accession == "PP000001.1"], "flagged")
  expect_identical(rep_df$reason[rep_df$accession == "PP000001.1"], "not_in_checklist")
  expect_identical(rep_df$action[rep_df$accession == "PP000002.1"], "dropped")
  expect_identical(rep_df$reason[rep_df$accession == "PP000002.1"], "duplicate_name")
  expect_match(rep_df$selection_criterion[rep_df$accession == "PP000002.1"], "PP000001.1", fixed = TRUE)

  expect_identical(rep_df$action[rep_df$accession == "EU930380.1"], "flagged")
  expect_identical(rep_df$reason[rep_df$accession == "EU930380.1"], "provisional_name")
  expect_identical(rep_df$action[rep_df$accession == "EU930382.1"], "dropped")
  expect_identical(rep_df$reason[rep_df$accession == "EU930382.1"], "duplicate_name")
  expect_match(rep_df$selection_criterion[rep_df$accession == "EU930382.1"], "EU930380.1", fixed = TRUE)

  expect_identical(rep_df$action[rep_df$accession == "ACC002.1"], "dropped")
  expect_identical(rep_df$reason[rep_df$accession == "ACC002.1"], "duplicate_name")
})
