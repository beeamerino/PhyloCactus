# 0.5.6, P1-01 with P1-18 and P1-19 (audit of 2026-12-04). Up to 0.5.5 the FASTA files of Module 1
# named each record by its species only, integrate_and_clean_markers() joined every record to every
# accession of its species and marker, and the accession reported was the alphabetically first. In
# the reference run 74 cells of the published accession table named a record whose sequence is not
# the one in the matrix (Bergerocactus emoryi rpL16 listed AF267976.1, used DQ099994.1). The header
# now carries the accession, the join is made on it, and the cleaned FASTA files keep the species as
# header, so that Modules 5 and 6 and the terminal labels do not change.

.acc_write_fasta <- function(seqs, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  Biostrings::writeXStringSet(Biostrings::DNAStringSet(seqs), path)
}

.acc_fixture <- function(tmp, headers_with_accession = TRUE) {
  set.seed(56L)
  base <- paste(sample(c("A", "C", "G", "T"), 400L, replace = TRUE), collapse = "")
  mut <- function(x, n) { ch <- strsplit(x, "")[[1]]; i <- sample(seq_along(ch), n); ch[i] <- sample(c("A", "C", "G", "T"), n, TRUE); paste(ch, collapse = "") }
  h <- function(sp, acc) if (headers_with_accession) paste0(sp, "|", acc) else sp
  ing <- file.path(tmp, "in"); outg <- file.path(tmp, "out")
  # Opuntia_alpha has two GenBank records of rpL16; the FASTA holds the second (ZZ000002.1), which
  # sorts after the first: the case that was reported wrong.
  .acc_write_fasta(stats::setNames(c(mut(base, 20), mut(base, 25), mut(base, 30)),
                                   c(h("Opuntia_alpha", "ZZ000002.1"), h("Opuntia_beta", "AA000003.1"), h("Opuntia_gamma", "AA000004.1"))),
                   file.path(ing, "rpL16.fasta"))
  # Outgroup: Portulaca_delta in two files aliased onto one marker (the trnL / trnL-trnF case of the
  # reference run); the record of trnL-trnF has more non-gap sites and is retained.
  long <- mut(base, 40); short <- paste0(substr(mut(base, 40), 1, 250), strrep("-", 150))
  .acc_write_fasta(stats::setNames(long, h("Portulaca_delta", "OK000009.1")),
                   file.path(outg, "ALN_masked_final_rpL16.fasta"))
  .acc_write_fasta(stats::setNames(short, h("Portulaca_delta", "KR000001.1")),
                   file.path(outg, "ALN_masked_final_rpL16-short.fasta"))
  meta_in <- data.frame(species = c("Opuntia alpha", "Opuntia alpha", "Opuntia beta", "Opuntia gamma"),
                        Marker_std = "rpL16", sid = c("AA000001.1", "ZZ000002.1", "AA000003.1", "AA000004.1"))
  meta_out <- data.frame(species = "Portulaca delta", Marker_std = c("rpL16", "rpL16_short"), sid = c("OK000009.1", "KR000001.1"))
  utils::write.csv(meta_in, file.path(tmp, "meta_in.csv"), row.names = FALSE)
  utils::write.csv(meta_out, file.path(tmp, "meta_out.csv"), row.names = FALSE)
  utils::write.csv(data.frame(pureName = c("Opuntia alpha", "Opuntia beta", "Opuntia gamma")),
                   file.path(tmp, "checklist.csv"), row.names = FALSE)
  list(ingroup_dir = ing, outgroup_dir = outg, output_dir = file.path(tmp, "4_Cleaned"),
       accepted_list_file = file.path(tmp, "checklist.csv"),
       metadata_in_file = file.path(tmp, "meta_in.csv"), metadata_out_file = file.path(tmp, "meta_out.csv"),
       marker_aliases = c(rpL16_short = "rpL16"), homology_check = FALSE)
}

test_that("Module 1 keeps the first record of a species and its accession in the header (P1-18)", {
  skip_if_not_installed("Biostrings")
  tmp <- withr::local_tempdir()
  f1 <- file.path(tmp, "CLUSTER_10.fasta"); f2 <- file.path(tmp, "CLUSTER_2.fasta")
  .acc_write_fasta(c("Opuntia_alpha|BB2.1" = "ACGTACGTAC", "Opuntia_beta|BB3.1" = "ACGTACGTAA"), f1)
  .acc_write_fasta(c("Opuntia_alpha|AA1.1" = "ACGTACGTTT"), f2)
  out <- file.path(tmp, "rpL16.fasta")
  # The files in the order of assemble_*_phylotar(): sorted as text, CLUSTER_10 before CLUSTER_2
  PhyloCactus:::.cp_merge_marker_fasta(sort(c(f2, f1)), out)
  res <- Biostrings::readDNAStringSet(out)
  expect_equal(names(res), c("Opuntia_alpha|BB2.1", "Opuntia_beta|BB3.1"))
})

test_that("the accession reported is the accession of the record in the FASTA (P1-01)", {
  skip_if_not_installed("Biostrings")
  tmp <- withr::local_tempdir()
  args <- .acc_fixture(tmp)
  suppressMessages(suppressWarnings(do.call(integrate_and_clean_markers, args)))
  tb <- file.path(args$output_dir, "tables")
  m <- utils::read.csv(file.path(tb, "TABLE_species_marker_sid_matrix.csv"), stringsAsFactors = FALSE)
  expect_equal(m$rpL16[m$species == "Opuntia_alpha"], "ZZ000002.1")
  # The alias collision: the record retained (most non-gap sites) is OK000009.1, and that is the
  # accession reported, not the alphabetically first KR000001.1
  expect_equal(m$rpL16[m$species == "Portulaca_delta"], "OK000009.1")

  # The cleaned FASTA files keep the species as header
  joint <- Biostrings::readDNAStringSet(file.path(args$output_dir, "cleaned_markers_joint", "rpL16.fasta"))
  expect_setequal(names(joint), c("Opuntia_alpha", "Opuntia_beta", "Opuntia_gamma", "Portulaca_delta"))

  # P1-19: accessions of the metadata and FASTA records counted apart
  d <- utils::read.csv(file.path(tb, "TABLE_duplicate_resolution_species_marker.csv"), stringsAsFactors = FALSE)
  a <- d[d$species == "Opuntia_alpha", ]
  expect_equal(c(a$n_accessions, a$n_fasta_records), c(2L, 1L))
  expect_equal(a$sid_candidates, "AA000001.1;ZZ000002.1")
  expect_equal(a$sid_selected, "ZZ000002.1")
  p <- d[d$species == "Portulaca_delta", ]
  expect_equal(c(p$n_accessions, p$n_fasta_records), c(2L, 2L))
  expect_equal(p$sid_selected, "OK000009.1")

  # One registry row per FASTA record, and the exported record marked
  r <- utils::read.csv(file.path(tb, "TABLE_sequence_registry_with_acceptance.csv"), stringsAsFactors = FALSE)
  expect_equal(nrow(r), 5L)
  expect_equal(sort(r$sid[r$exported]), sort(c("ZZ000002.1", "AA000003.1", "AA000004.1", "OK000009.1")))
  expect_true(all(r$sid_source == "header"))
})

test_that("headers without an accession fall back to the old join, with a warning", {
  skip_if_not_installed("Biostrings")
  tmp <- withr::local_tempdir()
  args <- .acc_fixture(tmp, headers_with_accession = FALSE)
  expect_warning(suppressMessages(do.call(integrate_and_clean_markers, args)), "carry no accession")
  m <- utils::read.csv(file.path(args$output_dir, "tables", "TABLE_species_marker_sid_matrix.csv"), stringsAsFactors = FALSE)
  # The old rule: the alphabetically first accession, which is not the record in the FASTA
  expect_equal(m$rpL16[m$species == "Opuntia_alpha"], "AA000001.1")
})

test_that("run_concatenation_pipeline() reports the accession of the exported record", {
  skip_if_not_installed("Biostrings")
  tmp <- withr::local_tempdir()
  args <- .acc_fixture(tmp)
  suppressMessages(suppressWarnings(do.call(integrate_and_clean_markers, args)))
  ind <- file.path(tmp, "aligned"); dir.create(ind)
  joint <- Biostrings::readDNAStringSet(file.path(args$output_dir, "cleaned_markers_joint", "rpL16.fasta"))
  w <- max(Biostrings::width(joint))
  Biostrings::writeXStringSet(Biostrings::DNAStringSet(stats::setNames(
    vapply(as.character(joint), function(s) paste0(s, strrep("-", w - nchar(s))), ""), names(joint))),
    file.path(ind, "rpL16.fasta"))
  out <- file.path(tmp, "6_Concatenated")
  suppressMessages(suppressWarnings(run_concatenation_pipeline(
    input_dir = ind, output_dir = out,
    registry_file = file.path(args$output_dir, "tables", "TABLE_sequence_registry_with_acceptance.csv"))))
  s <- utils::read.csv(file.path(out, "final_tables", "TABLE_final_species_alignment_summary.csv"), stringsAsFactors = FALSE)
  expect_equal(s$rpL16[s$species == "Opuntia_alpha"], "ZZ000002.1")
  expect_equal(s$rpL16[s$species == "Portulaca_delta"], "OK000009.1")
})
