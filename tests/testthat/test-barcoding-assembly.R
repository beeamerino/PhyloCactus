# Tests of the molecular diagnostic branch (11_barcoding/), assembly step.
#
# Written before the functions they test (validation plan, sec. 7; executive document, Phase 2).
# The logic is tested on small tables, without phylotaR S4 objects: assemble_barcoding_dataset()
# only reads the workspace and hands plain data frames to these internal functions.

test_that("a sid in several clusters is kept in the cluster whose parent is the focal ingroup", {
  records <- data.frame(
    cluster_id = c(1L, 7L, 2L, 5L, 9L),
    sid        = c("A1.1", "A1.1", "B2.1", "B2.1", "C3.1"),
    stringsAsFactors = FALSE
  )
  parent_of <- c("1" = "186265", "7" = "3593", "2" = "186270", "5" = "186275", "9" = "3593")

  res <- .bc_resolve_cluster_duplicates(records, parent_of, preferred_parent = "3593")

  # A1.1: cluster 7 has the focal parent, so it wins over the lower identifier.
  # B2.1: no focal parent in either cluster, so the lower identifier wins.
  # C3.1: in one cluster only, untouched.
  expect_setequal(paste(res$kept$cluster_id, res$kept$sid), c("7 A1.1", "2 B2.1", "9 C3.1"))
  expect_setequal(paste(res$removed$cluster_id, res$removed$sid), c("1 A1.1", "5 B2.1"))
  expect_equal(nrow(res$kept) + nrow(res$removed), nrow(records))
})

test_that("manual exclusions act on (cluster, sid) pairs, and a pair that does not exist removes nothing", {
  records <- data.frame(
    cluster_id = c(3L, 3L, 4L),
    sid        = c("X1.1", "X2.1", "X3.1"),
    stringsAsFactors = FALSE
  )
  exclusions <- data.frame(
    cluster_id = c(3L, 3L, 12L),
    sid        = c("X1.1", "X3.1", "X9.1"),
    stringsAsFactors = FALSE
  )

  res <- .bc_apply_manual_exclusions(records, exclusions)

  # (3, X1.1) exists and is removed. (3, X3.1) names an existing sid in the wrong cluster, as
  # (3, HO058696.1) does in the real run, and must not remove X3.1 from cluster 4.
  expect_setequal(res$kept$sid, c("X2.1", "X3.1"))
  expect_equal(res$counts$n_file, 3L)
  expect_equal(res$counts$n_existing, 1L)
  expect_setequal(res$missing_pairs, c("3 X3.1", "12 X9.1"))
})

test_that("no reduction to one sequence per species: every accession of a species is kept", {
  records <- data.frame(
    cluster_id   = c(0L, 0L, 0L, 0L),
    sid          = c("S1.1", "S2.1", "S3.1", "T1.1"),
    locus        = "trnL-trnF",
    species      = c("Opuntia_ficus-indica", "Opuntia_ficus-indica", "Opuntia_ficus-indica", "Opuntia_robusta"),
    genbank_name = c("Opuntia_ficus-indica", "Opuntia_ficus-indica", "Opuntia_ficus-indica", "Opuntia_robusta"),
    stringsAsFactors = FALSE
  )

  registry <- .bc_build_registry(records)

  expect_equal(sum(registry$species == "Opuntia_ficus-indica"), 3L)
  expect_equal(nrow(registry), 4L)
})

test_that("the name rule accepts and rejects exactly what clean_taxonomic_names() does", {
  skip_if_not_installed("Biostrings")

  # GenBank names as cp_clean_species_name() writes them: dots removed, spaces to underscores.
  genbank <- c(
    "Opuntia_ficus-indica",                         # hyphenated epithet, accepted
    "Mammillaria_polyedra",                         # accepted
    "Cylindropuntia_fosbergii",                     # nothospecies: checklist writes the hybrid sign
    "Gymnocalycium_monvillei_subsp_achirasense",    # infraspecific: checklist keeps the dot
    "Lophophora_alberto-vojtechii"                  # not in the checklist
  )
  checklist_names <- c("Opuntia ficus-indica", "Mammillaria polyedra",
                       "Cylindropuntia \u00d7 fosbergii",
                       "Gymnocalycium monvillei subsp. achirasense")

  tmp <- withr::local_tempdir()
  fasta <- file.path(tmp, "locus.fasta")
  Biostrings::writeXStringSet(
    Biostrings::DNAStringSet(stats::setNames(rep(paste(rep("A", 120), collapse = ""), length(genbank)), genbank)),
    fasta
  )
  checklist <- file.path(tmp, "checklist.csv")
  utils::write.csv(data.frame(pureName = checklist_names), checklist, row.names = FALSE)
  out <- clean_taxonomic_names(raw_input_fasta = fasta, checklist_path = checklist,
                               output_clean_dir = file.path(tmp, "clean"))
  kept_phylogeny <- gsub("[[:space:]]+", "_", names(Biostrings::readDNAStringSet(out)))

  matched <- .bc_match_names(genbank, checklist_names)

  expect_setequal(stats::na.omit(matched), kept_phylogeny)
  expect_equal(matched, c("Opuntia_ficus-indica", "Mammillaria_polyedra", NA, NA, NA))
})

test_that("headers are Genus_species|sid, unique, and parse back without losing hyphenated epithets", {
  h <- .bc_header(c("Opuntia_ficus-indica", "Opuntia_ficus-indica", "Mammillaria_polyedra"),
                  c("AB1.1", "AB2.1", "CD3.2"))

  expect_equal(h, c("Opuntia_ficus-indica|AB1.1", "Opuntia_ficus-indica|AB2.1", "Mammillaria_polyedra|CD3.2"))
  expect_false(anyDuplicated(h) > 0)

  parsed <- .bc_parse_header(h)
  expect_equal(parsed$species, c("Opuntia_ficus-indica", "Opuntia_ficus-indica", "Mammillaria_polyedra"))
  expect_equal(parsed$sid, c("AB1.1", "AB2.1", "CD3.2"))
})

test_that("the registry has one row per (locus, sid) and refuses a sid in two loci", {
  base <- data.frame(
    cluster_id = c(0L, 0L, 3L),
    sid        = c("S1.1", "S2.1", "S3.1"),
    locus      = c("matK", "matK", "rbcL"),
    species    = c("Opuntia_robusta", "Opuntia_robusta", "Opuntia_robusta"),
    genbank_name = "Opuntia_robusta",
    stringsAsFactors = FALSE
  )

  registry <- .bc_build_registry(base)
  expect_named(registry, c("sid", "species", "genus", "locus", "cluster_id", "genbank_name"), ignore.order = TRUE)
  expect_equal(registry$genus, rep("Opuntia", 3L))
  expect_equal(as.integer(table(registry$locus)[c("matK", "rbcL")]), c(2L, 1L))

  in_two_loci <- rbind(base, data.frame(cluster_id = 4L, sid = "S1.1", locus = "rbcL",
                                        species = "Opuntia_robusta", genbank_name = "Opuntia_robusta"))
  expect_error(.bc_build_registry(in_two_loci), "more than one locus")
})

test_that("the per-locus summary counts replication within a locus, never across loci", {
  registry <- data.frame(
    sid     = c("a", "b", "c", "d", "e", "f"),
    species = c("Opuntia_robusta", "Opuntia_robusta", "Opuntia_stricta", "Opuntia_stricta", "Cereus_jamacaru", "Cereus_jamacaru"),
    genus   = c("Opuntia", "Opuntia", "Opuntia", "Opuntia", "Cereus", "Cereus"),
    locus   = c("matK", "matK", "matK", "rbcL", "matK", "rbcL"),
    stringsAsFactors = FALSE
  )

  s <- .bc_locus_summary(registry)
  mk <- s[s$locus == "matK", ]
  rb <- s[s$locus == "rbcL", ]

  # Opuntia stricta and Cereus jamacaru have one accession in each locus: no replica in either.
  expect_equal(mk$total_species, 3L)
  expect_equal(mk$species_with_replicate, 1L)
  expect_equal(mk$total_accessions, 4L)
  expect_equal(mk$total_genera, 2L)
  expect_equal(mk$genera_with_2plus_species, 1L)
  expect_equal(rb$species_with_replicate, 0L)
})

test_that("branch functions refuse to write into the phylogeny's directories", {
  tmp <- withr::local_tempdir()
  for (d in c("0_phylotaR_raw_Ingroup", "1_phylotaR_out_Ingroup", "4_Cleaned")) {
    expect_error(.bc_assert_output_dir(file.path(tmp, d, "sub")), "phylogeny")
  }
  expect_silent(.bc_assert_output_dir(file.path(tmp, "11_barcoding")))
})

test_that("writing the branch FASTA files leaves the input directories unchanged", {
  skip_if_not_installed("Biostrings")
  tmp <- withr::local_tempdir()
  input_dir <- file.path(tmp, "1_phylotaR_out_Ingroup")
  dir.create(input_dir)
  writeLines("ID,Marker_std\n0,matK", file.path(input_dir, "TABLE_CLUSTER_MARKER_ASSIGNMENT_INGROUP.csv"))
  md5_before <- tools::md5sum(list.files(input_dir, full.names = TRUE))

  registry <- data.frame(
    sid = c("S1.1", "S2.1"), species = "Opuntia_robusta", genus = "Opuntia",
    locus = "matK", cluster_id = 0L, genbank_name = "Opuntia_robusta", stringsAsFactors = FALSE
  )
  sequences <- c(S1.1 = "ACGTACGTAC", S2.1 = "ACGTACGTAA")
  out_dir <- file.path(tmp, "11_barcoding", "1_assembly")

  .bc_write_locus_fastas(registry, sequences, out_dir)

  written <- Biostrings::readDNAStringSet(file.path(out_dir, "matK.fasta"))
  expect_setequal(names(written), c("Opuntia_robusta|S1.1", "Opuntia_robusta|S2.1"))
  expect_equal(tools::md5sum(list.files(input_dir, full.names = TRUE)), md5_before)
})

# Added on 2026-09-26. When no name is discarded, table() over empty vectors lost both factor columns
# and the table was written with the header "accessions","" (outgroup of CN2, run of 2026-09-23).
test_that("the table of discarded names keeps its three columns when nothing is discarded", {
  empty_kept <- data.frame(genbank_name = character(0), locus = character(0), species = character(0),
                      stringsAsFactors = FALSE)
  d0 <- .bc_discarded_names(empty_kept)
  expect_identical(names(d0), c("genbank_name", "locus", "accessions"))
  expect_equal(nrow(d0), 0L)

  k <- data.frame(genbank_name = c("Opuntia_x", "Opuntia_x", "Cereus_y", "Cereus_z"),
                  locus = c("matK", "matK", "rbcL", "rbcL"),
                  species = c(NA, NA, NA, "Cereus_z"), stringsAsFactors = FALSE)
  d <- .bc_discarded_names(k)
  expect_identical(names(d), c("genbank_name", "locus", "accessions"))
  expect_equal(d$accessions[d$genbank_name == "Opuntia_x" & d$locus == "matK"], 2L)
  expect_equal(d$accessions[d$genbank_name == "Cereus_y"], 1L)
  expect_false("Cereus_z" %in% d$genbank_name)
})

test_that(".bc_dropped_or_flagged() classifies provisional_name, not_in_checklist and duplicate_name while keeping species replicates", {
  expect_identical(eval(formals(assemble_barcoding_dataset)$on_missing)[1], "drop")

  checklist_names <- c("Opuntia ficus-indica", "Eriosyce odieri", "Mammillaria polyedra")
  records <- data.frame(
    cluster_id = c(10L, 10L, 12L, 10L, 10L, 10L, 15L),
    sid = c("S1.1", "S2.1", "S1.1", "MF167077.1", "OR826375.1", "KJ000010.1", "PP000001.1"),
    locus = c("matK", "matK", "matK", "matK", "matK", "matK", "rbcL"),
    genbank_name = c(
      "Opuntia_ficus-indica",
      "Opuntia_ficus-indica",
      "Opuntia_ficus-indica",
      "Eriosyce_sp_PB-2018a",
      "Eriosyce_aff_odieri_HMVB-2023a",
      "Copiapoa_cinerea_x_Copiapoa_gigantea",
      "Eriosyce_choapensis"
    ),
    stringsAsFactors = FALSE
  )

  res <- .bc_dropped_or_flagged(records, checklist_path = checklist_names, on_missing = "drop")
  # Two distinct accessions (S1.1 and S2.1) of Opuntia_ficus-indica are BOTH kept for barcoding replication
  expect_setequal(res$retained$sid, c("S1.1", "S2.1"))
  expect_equal(nrow(res$retained), 2L)

  rep_df <- res$report
  expect_identical(
    names(rep_df),
    c("accession", "original_name", "reason", "locus", "action", "selection_criterion")
  )
  expect_equal(nrow(rep_df), 5L)
  expect_identical(unique(rep_df$action), "dropped")

  by_acc <- stats::setNames(rep_df$reason, rep_df$accession)
  expect_identical(unname(by_acc["S1.1"]), "duplicate_name")
  expect_identical(unname(by_acc["MF167077.1"]), "provisional_name")
  expect_identical(unname(by_acc["OR826375.1"]), "provisional_name")
  expect_identical(unname(by_acc["KJ000010.1"]), "provisional_name")
  expect_identical(unname(by_acc["PP000001.1"]), "not_in_checklist")
  expect_match(rep_df$selection_criterion[rep_df$accession == "S1.1"],
               "first_cluster_in_locus_retained (cluster_id=10)", fixed = TRUE)

  # on_missing = "flag" retains unmatched accessions while still dropping duplicate (locus, sid)
  res_flag <- .bc_dropped_or_flagged(records, checklist_path = checklist_names, on_missing = "flag")
  expect_equal(nrow(res_flag$retained), 6L)
  expect_identical(res_flag$report$action[res_flag$report$accession == "S1.1"], "dropped")
  expect_true(all(res_flag$report$action[res_flag$report$accession != "S1.1"] == "flagged"))

  # Zero dropped/flagged records still return the canonical 6-column zero-row table
  clean_only <- records[1:2, , drop = FALSE]
  res_zero <- .bc_dropped_or_flagged(clean_only, checklist_path = checklist_names, on_missing = "drop")
  expect_equal(nrow(res_zero$report), 0L)
  expect_identical(
    names(res_zero$report),
    c("accession", "original_name", "reason", "locus", "action", "selection_criterion")
  )
})

test_that(".write_checklist_provenance_json() records reference export date and md5 consistently", {
  tmp <- withr::local_tempdir()
  syn <- testthat::test_path("testdata", "checklist_synthetic.xlsx")
  skip_if(!file.exists(syn), "synthetic checklist not found")

  nm <- .bc_read_checklist_names(syn)
  json_path <- file.path(tmp, "TABLE_barcoding_checklist_provenance.json")
  rec <- .write_checklist_provenance_json(json_path, checklist_path = syn, n_checklist_names = length(nm))

  expect_true(file.exists(json_path))
  expect_identical(rec$checklist_file, "checklist_synthetic.xlsx")
  expect_identical(rec$checklist_md5, unname(tools::md5sum(syn)))
  expect_equal(rec$n_checklist_names, length(nm))
  expect_identical(rec$package_version, as.character(utils::packageVersion("PhyloCactus")))
  expect_identical(.checklist_export_date_from_file("any_name.xlsx", .phylocactus_checklist_md5), "2026-07-01")

  if (requireNamespace("jsonlite", quietly = TRUE)) {
    parsed <- jsonlite::fromJSON(json_path)
    expect_identical(parsed$checklist_file, "checklist_synthetic.xlsx")
    expect_identical(parsed$checklist_md5, unname(tools::md5sum(syn)))
    expect_equal(as.integer(parsed$n_checklist_names), length(nm))
  }
})

test_that(".bc_dropped_or_flagged() classifies Opuntia_albicarpa_(nom_inval) and pure-letter isolate suffixes as provisional_name", {
  checklist_names <- c("Opuntia ficus-indica", "Eriosyce odieri")
  records <- data.frame(
    cluster_id = c(1L, 1L, 1L, 2L),
    sid = c("EU930380.1", "XX000001.1", "XX000002.1", "YY000001.1"),
    locus = c("ITS", "ITS", "ITS", "rbcL"),
    genbank_name = c(
      "Opuntia_albicarpa_(nom_inval)",
      "Eriosyce_odieri_HMVB",
      "Eriosyce_(aff)_odieri",
      "Gymnocalycium_monvillei_subsp_achirasense"
    ),
    stringsAsFactors = FALSE
  )
  res <- .bc_dropped_or_flagged(records, checklist_path = checklist_names, on_missing = "drop")
  by_acc <- stats::setNames(res$report$reason, res$report$accession)
  expect_identical(unname(by_acc["EU930380.1"]), "provisional_name")
  expect_identical(unname(by_acc["XX000001.1"]), "provisional_name")
  expect_identical(unname(by_acc["XX000002.1"]), "provisional_name")
  expect_identical(unname(by_acc["YY000001.1"]), "not_in_checklist")
})

test_that("prepare_0_own_from_supermatrix.R selects sample and species columns by candidate priority regardless of CSV column order", {
  script_path <- path.expand("~/Desktop/PhyloCactus_Tutorial/0_own/prepare_0_own_from_supermatrix.R")
  skip_if(!file.exists(script_path), "prepare_0_own_from_supermatrix.R not present on this machine")
  syn_chk <- normalizePath(testthat::test_path("testdata", "checklist_synthetic.xlsx"), mustWork = FALSE)
  skip_if(!file.exists(syn_chk), "synthetic checklist not found")

  tmp <- withr::local_tempdir()
  meta_csv <- file.path(tmp, "meta_priority.csv")
  out_csv <- file.path(tmp, "samples_preview.csv")
  utils::write.csv(
    data.frame(
      id = c("1", "2"),
      taxon = c("Cactaceae", "Cactaceae"),
      sample = c("Leuenbergeria_bleo_PCG101", "E_aconcaguensis_PCG102"),
      taxon_name = c("Wrong_taxon_1", "Wrong_taxon_2"),
      species = c("Leuenbergeria bleo", "Eriosyce aconcaguensis"),
      stringsAsFactors = FALSE
    ),
    meta_csv,
    row.names = FALSE
  )

  rscript_bin <- file.path(R.home("bin"), "Rscript")
  withr::local_envvar(PHYLOCACTUS_CHECKLIST = syn_chk)
  status <- system2(rscript_bin, c(shQuote(script_path), "--recompute-sheet", shQuote(meta_csv), shQuote(out_csv)),
                    stdout = FALSE, stderr = FALSE)
  expect_identical(status, 0L)
  expect_true(file.exists(out_csv))

  df <- utils::read.csv(out_csv, stringsAsFactors = FALSE)
  expect_identical(df$sample, c("Leuenbergeria_bleo_PCG101", "E_aconcaguensis_PCG102"))
  expect_identical(df$species, c("Leuenbergeria bleo", "Eriosyce aconcaguensis"))
  expect_identical(df$voucher, c("PCG101", "PCG102"))
  expect_identical(df$species_in_checklist, c(TRUE, FALSE))
})
