# Regression tests for AS2-03 (0.5.9 and 0.5.10): cache invalidation on input hashes and governing
# parameters in clean_taxonomic_names() and preprocess_partitions().

test_that("clean_taxonomic_names() invalidates cache when on_missing, checklist, or input FASTA changes, and hits cache on repeat calls", {
  skip_if_not_installed("Biostrings")
  tmp <- withr::local_tempdir()
  seq120 <- function(ch) paste(rep(ch, 120L), collapse = "")

  fasta <- file.path(tmp, "matK.fasta")
  Biostrings::writeXStringSet(
    Biostrings::DNAStringSet(c(
      "Opuntia_ficus-indica|ACC001.1" = seq120("A"),
      "Eriosyce_choapensis|PP000001.1" = seq120("C")
    )),
    fasta
  )

  checklist <- file.path(tmp, "checklist.csv")
  utils::write.csv(
    data.frame(pureName = "Opuntia ficus-indica", stringsAsFactors = FALSE),
    checklist,
    row.names = FALSE
  )

  clean_dir <- file.path(tmp, "clean_same_dir")

  # 1. First call with on_missing = "drop": drops Eriosyce_choapensis (1 kept sequence)
  out_drop <- suppressMessages(clean_taxonomic_names(
    raw_input_fasta = fasta,
    checklist_path = checklist,
    output_clean_dir = clean_dir,
    on_missing = "drop"
  ))
  kept_drop <- Biostrings::readDNAStringSet(out_drop)
  expect_equal(length(kept_drop), 1L)
  expect_identical(names(kept_drop), "Opuntia ficus-indica")
  rep_drop <- utils::read.csv(file.path(clean_dir, "matK_clean_names_dropped_or_flagged.csv"), stringsAsFactors = FALSE)
  expect_identical(rep_drop$action, "dropped")

  # 2. Second call on the SAME output_clean_dir with on_missing = "flag": must invalidate cache and return 2 sequences
  expect_message(
    out_flag <- clean_taxonomic_names(
      raw_input_fasta = fasta,
      checklist_path = checklist,
      output_clean_dir = clean_dir,
      on_missing = "flag"
    ),
    "CACHE INVALIDATED"
  )
  kept_flag <- Biostrings::readDNAStringSet(out_flag)
  expect_equal(length(kept_flag), 2L)
  expect_identical(names(kept_flag), c("Opuntia ficus-indica", "Eriosyce_choapensis"))
  rep_flag <- utils::read.csv(file.path(clean_dir, "matK_clean_names_dropped_or_flagged.csv"), stringsAsFactors = FALSE)
  expect_identical(rep_flag$action, "flagged")

  # 3. Third identical call hits cache cleanly without reprocessing
  expect_message(
    out_hit <- clean_taxonomic_names(
      raw_input_fasta = fasta,
      checklist_path = checklist,
      output_clean_dir = clean_dir,
      on_missing = "flag"
    ),
    "CACHE: Target clean names FASTA already calculated"
  )
  expect_identical(out_hit, out_flag)

  # 4. Fourth call after updating checklist contents: must invalidate cache and accept Eriosyce choapensis
  utils::write.csv(
    data.frame(pureName = c("Opuntia ficus-indica", "Eriosyce choapensis"), stringsAsFactors = FALSE),
    checklist,
    row.names = FALSE
  )
  expect_message(
    out_chk <- clean_taxonomic_names(
      raw_input_fasta = fasta,
      checklist_path = checklist,
      output_clean_dir = clean_dir,
      on_missing = "drop"
    ),
    "CACHE INVALIDATED"
  )
  kept_chk <- Biostrings::readDNAStringSet(out_chk)
  expect_equal(length(kept_chk), 2L)
  expect_identical(names(kept_chk), c("Opuntia ficus-indica", "Eriosyce choapensis"))
  rep_chk <- utils::read.csv(file.path(clean_dir, "matK_clean_names_dropped_or_flagged.csv"), stringsAsFactors = FALSE)
  expect_equal(nrow(rep_chk), 0L)
})

test_that("preprocess_partitions() invalidates cache when model_handling, partition map, or alignment changes", {
  skip_on_os("windows")
  dir <- withr::local_tempdir()
  phy <- file.path(dir, "m.phy")
  writeLines(c("2 8", "A ACGTACGT", "B ACGAACGA"), phy)
  part <- file.path(dir, "p.txt")
  writeLines("JC, loc1 = 1-8", part)

  calls_file <- file.path(dir, "calls.txt")
  fake_raxml <- file.path(dir, "raxml-ng")
  writeLines(c(
    "#!/bin/sh",
    paste0("echo run >> ", shQuote(calls_file)),
    "exit 0"
  ), fake_raxml)
  Sys.chmod(fake_raxml, "0755")

  out_dir <- file.path(dir, "out")

  # 1. Initial call with model_handling = "force_dna" writes "DNA, loc1 = 1-8"
  res1 <- suppressMessages(preprocess_partitions(
    phy_matrix = phy,
    part_file = part,
    raxml_path = fake_raxml,
    output_dir = out_dir,
    model_handling = "force_dna"
  ))
  expect_identical(readLines(res1, warn = FALSE), "DNA, loc1 = 1-8")
  expect_equal(length(readLines(calls_file, warn = FALSE)), 1L)

  # 2. Second call on the same output_dir with model_handling = "preserve" must invalidate cache
  expect_message(
    res2 <- preprocess_partitions(
      phy_matrix = phy,
      part_file = part,
      raxml_path = fake_raxml,
      output_dir = out_dir,
      model_handling = "preserve"
    ),
    "CACHE INVALIDATED"
  )
  expect_identical(readLines(res2, warn = FALSE), "JC, loc1 = 1-8")
  expect_equal(length(readLines(calls_file, warn = FALSE)), 2L)

  # 3. Third identical call hits cache without invoking RAxML-NG again
  expect_message(
    res3 <- preprocess_partitions(
      phy_matrix = phy,
      part_file = part,
      raxml_path = fake_raxml,
      output_dir = out_dir,
      model_handling = "preserve"
    ),
    "CACHE: Partition map already validated"
  )
  expect_identical(res3, res2)
  expect_equal(length(readLines(calls_file, warn = FALSE)), 2L)

  # 4. Modifying the partition map invalidates cache and recomputes
  writeLines(c("JC, loc1 = 1-4", "GTR, loc2 = 5-8"), part)
  expect_message(
    res4 <- preprocess_partitions(
      phy_matrix = phy,
      part_file = part,
      raxml_path = fake_raxml,
      output_dir = out_dir,
      model_handling = "force_dna"
    ),
    "CACHE INVALIDATED"
  )
  expect_identical(readLines(res4, warn = FALSE), c("DNA, loc1 = 1-4", "DNA, loc2 = 5-8"))
  expect_equal(length(readLines(calls_file, warn = FALSE)), 3L)
})
