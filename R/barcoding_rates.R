# ------------------------------------------------------------------------------
# Module 14, specimen-holdout identification rates of the reference library
# against two unthresholded baselines (11_barcoding/12_identification_rates/).
# ------------------------------------------------------------------------------

#' Normalize a free-text specimen or isolate token to lowercase alphanumeric characters
#' @noRd
.bc_rates_norm_key <- function(x) {
  gsub("[^a-z0-9]", "", tolower(ifelse(is.na(x), "", x)))
}

#' Normalize a GenBank specimen_voucher string to collector-surname and number key
#' @noRd
.bc_rates_voucher_key <- function(v) {
  v <- tolower(ifelse(is.na(v), "", v))
  ifelse(
    grepl("[a-z]{3,}", v) & grepl("[0-9]", v),
    paste0(
      sub(".*?([a-z]{3,}).*", "\\1", v, perl = TRUE),
      "#",
      sub("^[^0-9]*([0-9]+).*$", "\\1", v)
    ),
    gsub("[^a-z0-9]", "", v)
  )
}

#' Strip infraspecific ranks from an underscore-delimited taxon name
#' @noRd
.bc_rates_binomial <- function(x) {
  sub("_(subsp|ssp|var|subvar|f|fo|forma)[.]?_.*$", "", x)
}

#' Resolve tied top-scoring species labels into a three-state answer
#' @noRd
.bc_rates_tie_answer <- function(sp) {
  sp <- sort(unique(sp), method = "radix")
  gen <- unique(sub("_.*$", "", sp))
  if (length(sp) == 1L) {
    list(state = 1L, species = sp, genus = gen)
  } else if (length(gen) == 1L) {
    list(state = 2L, species = NA_character_, genus = gen)
  } else {
    list(state = 3L, species = NA_character_, genus = NA_character_)
  }
}

#' Classify a three-state prediction into one of five evaluation outcomes
#' @noRd
.bc_rates_outcome <- function(state, pred_species, pred_genus, true_species, true_genus) {
  same <- function(a, b) !is.na(a) & !is.na(b) & a == b
  ifelse(
    state %in% 1L & same(pred_species, true_species), "species_correct",
    ifelse(
      state %in% 1L, "wrong_species",
      ifelse(
        state %in% 2L & same(pred_genus, true_genus), "genus_correct",
        ifelse(state %in% 2L, "wrong_genus", "abstention")
      )
    )
  )
}

#' Fetch specimen_voucher, isolate and BioSample qualifiers from GenBank in batches of 200
#' @noRd
.bc_rates_fetch_specimens <- function(sids, file) {
  if (!requireNamespace("rentrez", quietly = TRUE)) {
    stop("Package 'rentrez' is required to retrieve specimen metadata from GenBank when ",
         "`specimens_file` does not exist.", call. = FALSE)
  }
  rows <- list()
  uid <- unique(sids)
  batches <- split(uid, ceiling(seq_along(uid) / 200))
  for (b in batches) {
    txt <- NULL
    for (attempt in 1:3) {
      txt <- tryCatch(
        rentrez::entrez_fetch("nuccore", id = b, rettype = "gb", retmode = "text"),
        error = function(e) NULL
      )
      if (!is.null(txt)) break
      Sys.sleep(3 * attempt)
    }
    if (is.null(txt)) {
      stop("GenBank did not answer for a batch starting at ", b[1L], ".", call. = FALSE)
    }
    for (r in strsplit(txt, "\n//\n", fixed = TRUE)[[1L]]) {
      acc <- sub("(?s).*\nVERSION +([^ \n]+).*", "\\1", r, perl = TRUE)
      if (!grepl("^[A-Z]+_?[0-9]+\\.[0-9]+$", acc)) next
      q <- function(tag) {
        m <- regmatches(r, regexpr(paste0("/", tag, "=\"[^\"]*\""), r))
        if (length(m)) gsub("\\s+", " ", sub(paste0("^/", tag, "=\""), "", sub("\"$", "", m))) else ""
      }
      bs <- regmatches(r, regexpr("BioSample: *SAM[A-Z]+[0-9]+", r))
      rows[[length(rows) + 1L]] <- data.frame(
        sid = acc,
        voucher = q("specimen_voucher"),
        isolate = q("isolate"),
        biosample = if (length(bs)) sub("BioSample: *", "", bs) else "",
        stringsAsFactors = FALSE
      )
    }
    Sys.sleep(0.4)
  }
  out <- do.call(rbind, rows)
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(out, file, row.names = FALSE)
  out
}

#' Score outcome counts, per-query rates and per-answer precision on a subset of rows
#' @noRd
.bc_rates_score <- function(res, idx, m) {
  lv <- c("species_correct", "genus_correct", "abstention", "wrong_species", "wrong_genus")
  o <- res[[m]][idx]
  n <- vapply(lv, function(x) sum(o == x), 0L)
  g_any <- res[[paste0(m, "_genus")]][idx]
  answered <- o != "abstention"
  g_right <- sum(answered & !is.na(g_any) & g_any == res$true_genus[idx])
  data.frame(
    queries = length(idx),
    as.list(n),
    rate_species_correct = round(n[["species_correct"]] / length(idx), 3),
    rate_wrong_species = round(n[["wrong_species"]] / length(idx), 3),
    rate_abstention = round(n[["abstention"]] / length(idx), 3),
    species_answers = n[["species_correct"]] + n[["wrong_species"]],
    precision_species = round(
      n[["species_correct"]] / max(1, n[["species_correct"]] + n[["wrong_species"]]), 3
    ),
    genus_answers = n[["genus_correct"]] + n[["wrong_genus"]],
    precision_genus = round(
      n[["genus_correct"]] / max(1, n[["genus_correct"]] + n[["wrong_genus"]]), 3
    ),
    answers = sum(answered),
    genus_right_any_rank = g_right,
    precision_genus_any_rank = round(g_right / max(1, sum(answered)), 3),
    stringsAsFactors = FALSE
  )
}

#' Tabulate identification rates grouped by zero or more columns
#' @noRd
.bc_rates_tab <- function(res, by = NULL) {
  methods <- c(IdTaxa = "idtaxa", BLAST_top_hit = "blast", NN_no_threshold = "nn")
  keys <- if (is.null(by)) {
    list(all = seq_len(nrow(res)))
  } else {
    split(seq_len(nrow(res)), do.call(paste, c(res[by], sep = "\r")))
  }
  out <- do.call(rbind, lapply(names(methods), function(mn) {
    do.call(rbind, lapply(keys, function(idx) {
      lab <- if (is.null(by)) {
        data.frame(stratum = "both", stringsAsFactors = FALSE)
      } else {
        res[idx[1L], by, drop = FALSE]
      }
      cbind(
        data.frame(method = mn, stringsAsFactors = FALSE),
        lab,
        .bc_rates_score(res, idx, methods[[mn]])
      )
    }))
  }))
  rownames(out) <- NULL
  out
}

#' Summarise query-level rows into aggregate, per-locus, paired and text summaries
#' @noRd
.bc_rates_summarise <- function(res, workers = 8L, elapsed_mins = 0,
                                blastn_bin = "blastn", mafft_bin = "mafft") {
  methods <- c(IdTaxa = "idtaxa", BLAST_top_hit = "blast", NN_no_threshold = "nn")
  rates <- rbind(.bc_rates_tab(res, "stratum"), .bc_rates_tab(res, NULL))
  rates <- rates[
    order(match(rates$method, names(methods)), match(rates$stratum, c("present", "absent", "both"))),
    ,
    drop = FALSE
  ]
  rownames(rates) <- NULL

  by_locus <- .bc_rates_tab(res, c("locus", "stratum"))

  paired <- rbind(
    cbind(
      baseline = "BLAST_top_hit",
      as.data.frame(table(stratum = res$stratum, IdTaxa = res$idtaxa, other = res$blast))
    ),
    cbind(
      baseline = "NN_no_threshold",
      as.data.frame(table(stratum = res$stratum, IdTaxa = res$idtaxa, other = res$nn))
    )
  )
  paired <- paired[paired$Freq > 0, , drop = FALSE]
  rownames(paired) <- NULL

  r_sub <- function(m, s) rates[rates$method == m & rates$stratum == s, , drop = FALSE]
  fmt <- function(x) {
    sprintf(
      "%-16s %-8s %4d   %4d / %4d / %4d / %3d / %3d   %5.3f  %5.3f  %5.3f",
      x$method, x$stratum, x$queries, x$species_correct, x$genus_correct, x$abstention,
      x$wrong_species, x$wrong_genus, x$precision_species, x$precision_genus,
      x$precision_genus_any_rank
    )
  }
  both <- r_sub("IdTaxa", "both")
  blast_ver <- tryCatch(
    if (nzchar(Sys.which(blastn_bin)) || file.exists(blastn_bin)) {
      system2(blastn_bin, "-version", stdout = TRUE)[1L]
    } else {
      "blastn"
    },
    error = function(e) "blastn"
  )
  mafft_ver <- tryCatch(
    if (nzchar(Sys.which(mafft_bin)) || file.exists(mafft_bin)) {
      system2(mafft_bin, "--version", stdout = TRUE, stderr = TRUE)[1L]
    } else {
      "mafft"
    },
    error = function(e) "mafft"
  )
  summary_lines <- c(
    "== Identification rates of the library against its own records, own specimen set aside ==",
    sprintf("PhyloCactus %s; %s; %s; workers %d",
            utils::packageVersion("PhyloCactus"), blast_ver, mafft_ver, as.integer(workers)),
    sprintf("Queries %d over %d loci, %d groups (present %d, absent %d)",
            nrow(res), length(unique(res$locus)), nrow(unique(res[c("locus", "group")])),
            sum(res$stratum == "present"), sum(res$stratum == "absent")),
    "Per query: species correct / genus correct / no answer / wrong species / wrong genus; per answer: precision",
    "of the species answers, of the genus answers, genus right among all answers",
    unname(vapply(split(rates, seq_len(nrow(rates))), fmt, "")),
    sprintf("IdTaxa, both strata: %d of %d species answers wrong (%.1f %%)",
            both$wrong_species, both$species_answers,
            100 * both$wrong_species / max(1, both$species_answers)),
    sprintf("BLAST: no hit %d, tie across genera %d; nearest neighbour: no_match %d, tie_across_genera %d",
            sum(res$blast_reason %in% "no_hit"), sum(res$blast_reason %in% "tie_across_genera"),
            sum(res$nn_reason %in% "no_match"), sum(res$nn_reason %in% "tie_across_genera")),
    sprintf("Running time: %.1f min", as.numeric(elapsed_mins))
  )

  list(rates = rates, by_locus = by_locus, paired = paired, summary_lines = summary_lines)
}

#' Benchmark Specimen-Holdout Identification Rates Against Unthresholded Baselines
#'
#' @title Evaluate Specimen-Holdout Identification Rates of the Barcoding Library
#' @description
#' Evaluates [identify_barcoding_query()] against two unthresholded forced-assignment baselines
#' (`BLAST+` `megablast` top hit and `MAFFT --add` nearest neighbour) on held-out Sanger records
#' of the finalized Module 14 reference library, removing every library record that belongs to the
#' query's own specimen.
#'
#' @details
#' Standard leave-one-accession-out cross-validation can retain duplicate depositions from the same
#' herbarium voucher or DNA isolate inside the training alignment. To eliminate same-specimen
#' leakage while testing the exact user-facing identification path, this benchmark retrieves
#' `specimen_voucher`, `isolate` and `BioSample` qualifiers from GenBank via `rentrez` (cached in
#' `specimens_file`). Each library record is assigned a specimen identifier built from its accepted
#' species binomial and normalized `specimen_voucher` key (collector surname plus collection number
#' when both are present, otherwise lowercase alphanumeric characters), falling back to species
#' plus `isolate`, and finally to accession number when neither qualifier exists.
#'
#' Queries are sampled deterministically from the unmasked Step 1 sequences
#' (`UNMASKED_<locus>.fasta`) with `set.seed(seed)` across loci and genera sorted in `radix` order,
#' drawing up to `per_genus` records per genus and locus (`4,811` queries across `15` loci in
#' `173` groups on the reference library). Because [identify_barcoding_query()] trains `IdTaxa`
#' per locus library, queries within each locus are partitioned into disjoint groups containing at
#' most one record per species (`k`-th record of a species assigned to group `k`). Each group is
#' then evaluated against a reduced library from which every record sharing a specimen with any
#' query in the group has been removed. After specimen removal, a query enters stratum `"present"`
#' when at least one conspecific sequence remains in the reduced training library, and stratum
#' `"absent"` otherwise.
#'
#' Three classifiers are compared on the identical query-by-group partitions:
#' 1. `IdTaxa`: [identify_barcoding_query()] with the Step 9 per-locus species confidence
#'    thresholds (`threshold_dir`) and genus-only restriction on `genus_only_loci` (`*rbcL*` by
#'    default).
#' 2. `BLAST_top_hit`: `BLAST+` `blastn` (`-task megablast`, `-max_hsps 1`,
#'    `-max_target_seqs 5000`, no identity or coverage cutoff) against the unmasked training
#'    sequences of the group, resolving top-bitscore ties into one species (state 1), one genus
#'    (state 2) or inter-generic tie / no hit (state 3), corresponding to the best-match criterion
#'    of Meier *et al*. (2006).
#' 3. `NN_no_threshold`: `MAFFT --add --keeplength --auto` alignment of each unmasked query into
#'    the masked training alignment of the group (`LIB_<locus>.fasta` without held-out specimens),
#'    scored by uncorrected *p*-distance (`model = "raw"`, minimum `100` comparable bases) without
#'    applying the Step 9 remoteness cutoff.
#'
#' Each prediction is scored at binomial level into five mutually exclusive outcomes:
#' `"species_correct"`, `"genus_correct"`, `"abstention"`, `"wrong_species"` and `"wrong_genus"`.
#' When `overwrite = FALSE` and both `TABLE_rates.csv` and `TABLE_rates_rows.csv` already exist in
#' `output_dir`, existing benchmark tables are read from disk without re-running `IdTaxa`,
#' `BLAST+` or `MAFFT`. Otherwise, all seven output files (`TABLE_specimens.csv`,
#' `TABLE_rates_rows.csv`, `TABLE_rates.csv`, `TABLE_rates_by_locus.csv`,
#' `TABLE_rates_paired.csv`, `TABLE_rates_timing.csv` and `RESULT_rates.txt`) are written to
#' `output_dir`.
#'
#' @param library_dir Character. Path to the Step 4 finalized library directory containing
#'   `LIB_<locus>.fasta` and `UNMASKED_<locus>.fasta`. Defaults to
#'   `file.path("11_barcoding", "4_library")`.
#' @param threshold_dir Character or `NULL`. Path to the Step 9 threshold directory passed to
#'   [identify_barcoding_query()]. Defaults to `file.path("11_barcoding", "9_threshold")`.
#' @param output_dir Character. Destination directory for the seven benchmark files. Defaults to
#'   `file.path("11_barcoding", "12_identification_rates")`.
#' @param specimens_file Character. Path to the cached GenBank specimen metadata CSV table
#'   (`sid`, `voucher`, `isolate`, `biosample`). Defaults to
#'   `file.path(output_dir, "TABLE_specimens.csv")`.
#' @param genus_only_loci Character vector. Loci restricted permanently to genus rank in
#'   [identify_barcoding_query()]. Defaults to `"rbcL"`.
#' @param per_genus Integer. Maximum number of query records sampled per genus within each locus.
#'   Defaults to `20L`.
#' @param workers Integer. Number of parallel worker processes used for `BLAST+` threading and
#'   PSOCK nearest-neighbour `MAFFT --add` classification. Defaults to
#'   `as.integer(Sys.getenv("PHYLOCACTUS_WORKERS", "8"))`.
#' @param seed Integer. Random seed controlling query subsampling and `IdTaxa` training; session
#'   RNG state is restored on exit. Defaults to `1L`.
#' @param blastn_bin Character. Name or path of the `BLAST+` `blastn` executable. Defaults to
#'   `"blastn"`.
#' @param makeblastdb_bin Character. Name or path of the `BLAST+` `makeblastdb` executable.
#'   Defaults to `"makeblastdb"`.
#' @param mafft_bin Character. Name or path of the `MAFFT` executable. Defaults to `"mafft"`.
#' @param overwrite Logical. If `FALSE` (the default) and `TABLE_rates.csv` plus
#'   `TABLE_rates_rows.csv` already exist in `output_dir`, reads and returns the existing tables
#'   with an informational message. If `TRUE`, re-executes the full benchmark and overwrites the
#'   rate tables in `output_dir`.
#' @return Invisibly, a named list with six elements:
#'   \describe{
#'     \item{`rates`}{Data frame (`9` rows, `18` columns) of outcome counts, per-query rates and
#'       per-answer precision across `"IdTaxa"`, `"BLAST_top_hit"` and `"NN_no_threshold"` for
#'       strata `"present"`, `"absent"` and `"both"` (`TABLE_rates.csv`).}
#'     \item{`rows`}{Data frame with one row per evaluated query (`29` columns) recording group
#'       sizes, specimen key, stratum, predictions and outcomes for all three methods
#'       (`TABLE_rates_rows.csv`).}
#'     \item{`by_locus`}{Data frame of outcome counts and precision stratified by `method`, `locus`
#'       and `stratum` (`TABLE_rates_by_locus.csv`).}
#'     \item{`paired`}{Data frame cross-tabulating `IdTaxa` outcomes against each baseline query by
#'       query (`TABLE_rates_paired.csv`).}
#'     \item{`timing`}{Data frame of elapsed seconds per locus and method
#'       (`TABLE_rates_timing.csv`), or `NULL` if absent in reuse mode.}
#'     \item{`summary_lines`}{Character vector of formatted benchmark summary lines written to
#'       `RESULT_rates.txt`.}
#'   }
#' @references
#' Camacho, C., Coulouris, G., Avagyan, V., Ma, N., Papadopoulos, J., Bealer, K., & Madden, T. L.
#' (2009). BLAST+: architecture and applications. *BMC Bioinformatics*, 10, 421.
#' \doi{10.1186/1471-2105-10-421}
#'
#' Katoh, K., & Frith, M. C. (2012). Adding unaligned sequences into an existing alignment using
#' MAFFT and LAST. *Bioinformatics*, 28(23), 3144-3146. \doi{10.1093/bioinformatics/bts578}
#'
#' Meier, R., Shiyang, K., Vaidya, G., & Ng, P. K. L. (2006). DNA barcoding and taxonomy in
#' Diptera: a tale of high intraspecific variability and low identification success. *Systematic
#' Biology*, 55(5), 715-728. \doi{10.1080/10635150600969864}
#'
#' Murali, A., Bhargava, A., & Wright, E. S. (2018). IDTAXA: a novel approach for accurate
#' taxonomic classification of microbiome sequences. *Microbiome*, 6, 140.
#' \doi{10.1186/s40168-018-0521-5}
#' @seealso [identify_barcoding_query()], [sweep_barcoding_threshold()],
#'   [summarise_barcoding_metrics()].
#' @examples
#' tmp_rates <- file.path(tempdir(), "phylocactus_id_rates_example")
#' unlink(tmp_rates, recursive = TRUE)
#' dir.create(tmp_rates, recursive = TRUE, showWarnings = FALSE)
#' rows_df <- data.frame(
#'   locus = c("matK", "matK"),
#'   query = c("ACC1.1", "ACC2.1"),
#'   group = c(1L, 1L),
#'   removed_records = c(1L, 1L),
#'   training_records = c(10L, 10L),
#'   true_species = c("Opuntia_ficus_indica", "Opuntia_humifusa"),
#'   true_genus = c("Opuntia", "Opuntia"),
#'   specimen = c("Opuntia_ficus_indica v smith#12", "acc ACC2"),
#'   stratum = c("present", "absent"),
#'   idtaxa_state = c(1L, 2L),
#'   idtaxa_species = c("Opuntia_ficus_indica", NA_character_),
#'   idtaxa_genus = c("Opuntia", "Opuntia"),
#'   idtaxa_reason = c(NA_character_, "below_species_threshold"),
#'   idtaxa_species_confidence = c(82.0, 54.0),
#'   idtaxa_species_threshold = c(66.9, 66.9),
#'   blast_state = c(1L, 1L),
#'   blast_species = c("Opuntia_ficus_indica", "Opuntia_ficus_indica"),
#'   blast_genus = c("Opuntia", "Opuntia"),
#'   blast_reason = c(NA_character_, NA_character_),
#'   blast_bitscore = c(900, 880),
#'   blast_tied_hits = c(1L, 1L),
#'   nn_state = c(1L, 1L),
#'   nn_species = c("Opuntia_ficus_indica", "Opuntia_ficus_indica"),
#'   nn_genus = c("Opuntia", "Opuntia"),
#'   nn_reason = c(NA_character_, NA_character_),
#'   nn_distance = c(0.0, 0.004),
#'   idtaxa = c("species_correct", "genus_correct"),
#'   blast = c("species_correct", "wrong_species"),
#'   nn = c("species_correct", "wrong_species"),
#'   stringsAsFactors = FALSE
#' )
#' utils::write.csv(rows_df, file.path(tmp_rates, "TABLE_rates_rows.csv"), row.names = FALSE)
#' rates_df <- data.frame(
#'   method = c("IdTaxa", "IdTaxa", "IdTaxa"),
#'   stratum = c("present", "absent", "both"),
#'   queries = c(1L, 1L, 2L),
#'   species_correct = c(1L, 0L, 1L),
#'   genus_correct = c(0L, 1L, 1L),
#'   abstention = c(0L, 0L, 0L),
#'   wrong_species = c(0L, 0L, 0L),
#'   wrong_genus = c(0L, 0L, 0L),
#'   rate_species_correct = c(1, 0, 0.5),
#'   rate_wrong_species = c(0, 0, 0),
#'   rate_abstention = c(0, 0, 0),
#'   species_answers = c(1L, 0L, 1L),
#'   precision_species = c(1, 0, 1),
#'   genus_answers = c(0L, 1L, 1L),
#'   precision_genus = c(0, 1, 1),
#'   answers = c(1L, 1L, 2L),
#'   genus_right_any_rank = c(1L, 1L, 2L),
#'   precision_genus_any_rank = c(1, 1, 1),
#'   stringsAsFactors = FALSE
#' )
#' utils::write.csv(rates_df, file.path(tmp_rates, "TABLE_rates.csv"), row.names = FALSE)
#' bench <- evaluate_identification_rates(output_dir = tmp_rates, overwrite = FALSE)
#' bench$rates[, c("method", "stratum", "queries", "precision_species")]
#' unlink(tmp_rates, recursive = TRUE)
#' @export
evaluate_identification_rates <- function(
  library_dir = file.path("11_barcoding", "4_library"),
  threshold_dir = file.path("11_barcoding", "9_threshold"),
  output_dir = file.path("11_barcoding", "12_identification_rates"),
  specimens_file = file.path(output_dir, "TABLE_specimens.csv"),
  genus_only_loci = "rbcL",
  per_genus = 20L,
  workers = as.integer(Sys.getenv("PHYLOCACTUS_WORKERS", "8")),
  seed = 1L,
  blastn_bin = "blastn",
  makeblastdb_bin = "makeblastdb",
  mafft_bin = "mafft",
  overwrite = FALSE
) {
  .bc_assert_output_dir(output_dir)

  rates_file    <- file.path(output_dir, "TABLE_rates.csv")
  rows_file     <- file.path(output_dir, "TABLE_rates_rows.csv")
  by_locus_file <- file.path(output_dir, "TABLE_rates_by_locus.csv")
  paired_file   <- file.path(output_dir, "TABLE_rates_paired.csv")
  timing_file   <- file.path(output_dir, "TABLE_rates_timing.csv")
  result_file   <- file.path(output_dir, "RESULT_rates.txt")

  if (!isTRUE(overwrite) && file.exists(rates_file) && file.exists(rows_file)) {
    message("Reusing existing identification-rate tables in ", output_dir, ".")
    rates <- utils::read.csv(rates_file, stringsAsFactors = FALSE)
    rows  <- utils::read.csv(rows_file, stringsAsFactors = FALSE)
    derived <- NULL
    by_locus <- if (file.exists(by_locus_file)) {
      utils::read.csv(by_locus_file, stringsAsFactors = FALSE)
    } else {
      derived <- .bc_rates_summarise(rows, workers = workers, blastn_bin = blastn_bin, mafft_bin = mafft_bin)
      derived$by_locus
    }
    paired <- if (file.exists(paired_file)) {
      utils::read.csv(paired_file, stringsAsFactors = FALSE)
    } else {
      if (is.null(derived)) {
        derived <- .bc_rates_summarise(rows, workers = workers, blastn_bin = blastn_bin, mafft_bin = mafft_bin)
      }
      derived$paired
    }
    timing <- if (file.exists(timing_file)) {
      utils::read.csv(timing_file, stringsAsFactors = FALSE)
    } else {
      NULL
    }
    summary_lines <- if (file.exists(result_file)) {
      readLines(result_file, warn = FALSE)
    } else {
      if (is.null(derived)) {
        derived <- .bc_rates_summarise(rows, workers = workers, blastn_bin = blastn_bin, mafft_bin = mafft_bin)
      }
      derived$summary_lines
    }
    return(invisible(list(
      rates = rates,
      rows = rows,
      by_locus = by_locus,
      paired = paired,
      timing = timing,
      summary_lines = summary_lines
    )))
  }

  workers <- as.integer(workers)
  if (length(workers) != 1L || is.na(workers) || workers < 1L) {
    stop("`workers` must be a positive integer.", call. = FALSE)
  }
  per_genus <- as.integer(per_genus)
  if (length(per_genus) != 1L || is.na(per_genus) || per_genus < 1L) {
    stop("`per_genus` must be a positive integer.", call. = FALSE)
  }

  for (p in c(blastn_bin, makeblastdb_bin, mafft_bin)) {
    if (!is.character(p) || length(p) != 1L || !nzchar(p) ||
        (!nzchar(Sys.which(p)) && !file.exists(p))) {
      stop(p, " not found on the PATH.", call. = FALSE)
    }
  }

  restore_rng <- .bc_rng_state()
  on.exit(restore_rng(), add = TRUE)

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  work <- file.path(output_dir, "work")
  unlink(work, recursive = TRUE)
  dir.create(work, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  t_start <- Sys.time()

  lib <- .bc_library_from_dir(library_dir)
  if (any(startsWith(lib$sid, "own:"))) {
    stop("The library holds records of the user's own samples (own:). Their specimens are not in ",
         "GenBank; evaluate_identification_rates() measures libraries built from GenBank alone.",
         call. = FALSE)
  }

  specimens <- if (file.exists(specimens_file)) {
    utils::read.csv(specimens_file, stringsAsFactors = FALSE, colClasses = "character")
  } else {
    message("Reading the vouchers of ", length(unique(lib$sid)),
            " records from GenBank into ", specimens_file)
    .bc_rates_fetch_specimens(lib$sid, specimens_file)
  }

  lib$species_binomial <- .bc_rates_binomial(lib$species)
  lib$genus <- sub("_.*$", "", lib$species_binomial)
  sp <- specimens[match(lib$sid, specimens$sid), , drop = FALSE]
  v <- .bc_rates_voucher_key(sp$voucher)
  iso <- .bc_rates_norm_key(sp$isolate)
  lib$specimen <- ifelse(
    nzchar(v), paste(lib$species_binomial, "v", v),
    ifelse(
      nzchar(iso), paste(lib$species_binomial, "i", iso),
      paste("acc", sub("\\.[0-9]+$", "", lib$sid))
    )
  )

  read_unmasked <- function(locus) {
    u <- Biostrings::readDNAStringSet(file.path(library_dir, paste0("UNMASKED_", locus, ".fasta")))
    stats::setNames(as.character(u), .bc_parse_header(names(u))$sid)
  }

  reduced_library <- function(locus, drop_sids, dir) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    for (pre in c("LIB_", "UNMASKED_")) {
      f <- file.path(library_dir, paste0(pre, locus, ".fasta"))
      if (!file.exists(f)) next
      s <- Biostrings::readDNAStringSet(f)
      keep <- !.bc_parse_header(names(s))$sid %in% drop_sids
      Biostrings::writeXStringSet(s[keep], file.path(dir, basename(f)))
    }
    invisible(dir)
  }

  set.seed(seed)
  qs <- list()
  for (l in sort(unique(lib$locus), method = "radix")) {
    d <- lib[lib$locus == l, , drop = FALSE]
    for (g in sort(unique(d$genus), method = "radix")) {
      x <- d[d$genus == g, , drop = FALSE]
      pick <- if (nrow(x) > per_genus) sort(sample.int(nrow(x), per_genus)) else seq_len(nrow(x))
      qs[[length(qs) + 1L]] <- x[pick, , drop = FALSE]
    }
  }
  qs <- do.call(rbind, qs)
  qs$group <- NA_integer_
  for (l in unique(qs$locus)) {
    qs$group[qs$locus == l] <- stats::ave(
      seq_len(sum(qs$locus == l)),
      qs$species_binomial[qs$locus == l],
      FUN = seq_along
    )
  }
  message(nrow(qs), " queries over ", length(unique(qs$locus)), " loci in ",
          nrow(unique(qs[c("locus", "group")])), " groups")

  cl <- NULL
  if (workers > 1L) {
    cl <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    invisible(parallel::clusterEvalQ(cl, {
      suppressPackageStartupMessages(library(PhyloCactus))
      NULL
    }))
  }

  nn_worker <- function(s, train_aln, sp_map, pool, mafft_exec) {
    fn <- get(".bc_classify_by_add", envir = asNamespace("PhyloCactus"))
    fn(train_aln, sp_map, s, model = "raw", min_comparable = 100L, pool = pool,
       mafft_exec = mafft_exec, mafft_opts = "--auto")
  }
  environment(nn_worker) <- baseenv()

  rows <- list()
  timing <- list()
  for (l in sort(unique(qs$locus), method = "radix")) {
    un <- read_unmasked(l)
    dna <- ape::read.dna(
      file.path(library_dir, paste0("LIB_", l, ".fasta")),
      format = "fasta",
      as.matrix = TRUE
    )
    rownames(dna) <- .bc_parse_header(rownames(dna))$sid
    sp_bin <- stats::setNames(lib$species_binomial[lib$locus == l], lib$sid[lib$locus == l])
    t_id <- 0
    t_blast <- 0
    t_nn <- 0

    for (g in sort(unique(qs$group[qs$locus == l]))) {
      q <- qs[qs$locus == l & qs$group == g, , drop = FALSE]
      drop <- lib$sid[lib$locus == l & lib$specimen %in% q$specimen]
      train <- setdiff(lib$sid[lib$locus == l], drop)
      left <- lib[lib$locus == l & !lib$sid %in% drop, , drop = FALSE]
      gd <- file.path(work, paste0(l, "_g", g))

      # 1. IdTaxa through the user identification path
      t0 <- Sys.time()
      reduced_library(l, drop, file.path(gd, "lib"))
      id <- suppressMessages(identify_barcoding_query(
        stats::setNames(un[q$sid], q$sid),
        locus = l,
        library_dir = file.path(gd, "lib"),
        metrics_dir = NULL,
        threshold_dir = threshold_dir,
        genus_only_loci = genus_only_loci,
        output_dir = file.path(gd, "id"),
        run_name = "rates",
        seed = seed,
        report = FALSE
      ))
      id <- id[match(q$sid, id$query), , drop = FALSE]
      t_id <- t_id + as.numeric(difftime(Sys.time(), t0, units = "secs"))

      # 2. BLAST+ top hit without threshold
      t0 <- Sys.time()
      Biostrings::writeXStringSet(
        Biostrings::DNAStringSet(stats::setNames(gsub("-", "", un[train]), paste0("s", seq_along(train)))),
        file.path(gd, "train.fasta")
      )
      Biostrings::writeXStringSet(
        Biostrings::DNAStringSet(stats::setNames(gsub("-", "", un[q$sid]), paste0("q", seq_len(nrow(q))))),
        file.path(gd, "query.fasta")
      )
      if (system2(makeblastdb_bin,
                  c("-in", file.path(gd, "train.fasta"), "-dbtype", "nucl", "-out", file.path(gd, "db")),
                  stdout = FALSE, stderr = FALSE) != 0L) {
        stop("makeblastdb failed for ", l, " group ", g, ".", call. = FALSE)
      }
      hits_file <- file.path(gd, "hits.tsv")
      if (system2(blastn_bin,
                  c("-task", "megablast",
                    "-query", file.path(gd, "query.fasta"),
                    "-db", file.path(gd, "db"),
                    "-outfmt", shQuote("6 qseqid sseqid pident length qlen evalue bitscore qcovhsp"),
                    "-max_hsps", "1",
                    "-max_target_seqs", "5000",
                    "-num_threads", as.character(workers),
                    "-out", hits_file),
                  stdout = FALSE, stderr = FALSE) != 0L) {
        stop("blastn failed for ", l, " group ", g, ".", call. = FALSE)
      }
      h <- if (file.size(hits_file) > 0) {
        utils::read.delim(
          hits_file,
          header = FALSE,
          stringsAsFactors = FALSE,
          col.names = c("qseqid", "sseqid", "pident", "length", "qlen", "evalue", "bitscore", "qcovhsp")
        )
      } else {
        NULL
      }
      blast <- do.call(rbind, lapply(seq_len(nrow(q)), function(i) {
        x <- if (is.null(h)) NULL else h[h$qseqid == paste0("q", i), , drop = FALSE]
        if (is.null(x) || !nrow(x)) {
          return(data.frame(
            blast_state = 3L,
            blast_species = NA_character_,
            blast_genus = NA_character_,
            blast_reason = "no_hit",
            blast_bitscore = NA_real_,
            blast_tied_hits = 0L,
            stringsAsFactors = FALSE
          ))
        }
        top <- x[x$bitscore == max(x$bitscore), , drop = FALSE]
        a <- .bc_rates_tie_answer(unname(sp_bin[train[as.integer(sub("^s", "", top$sseqid))]]))
        data.frame(
          blast_state = a$state,
          blast_species = a$species,
          blast_genus = a$genus,
          blast_reason = if (a$state == 3L) "tie_across_genera" else NA_character_,
          blast_bitscore = top$bitscore[1L],
          blast_tied_hits = nrow(top),
          stringsAsFactors = FALSE
        )
      }))
      t_blast <- t_blast + as.numeric(difftime(Sys.time(), t0, units = "secs"))

      # 3. Nearest neighbour without threshold via MAFFT --add
      t0 <- Sys.time()
      train_aln <- .bc_training_alignment(dna, train)
      pool <- .bc_strand_pool(train_aln)
      nn_list <- if (!is.null(cl)) {
        parallel::parLapply(
          cl,
          unname(un[q$sid]),
          nn_worker,
          train_aln = train_aln,
          sp_map = sp_bin[train],
          pool = pool,
          mafft_exec = mafft_bin
        )
      } else {
        lapply(unname(un[q$sid]), function(s) {
          .bc_classify_by_add(
            train_aln, sp_bin[train], s,
            model = "raw", min_comparable = 100L, pool = pool,
            mafft_exec = mafft_bin, mafft_opts = "--auto"
          )
        })
      }
      nn <- do.call(rbind, nn_list)
      t_nn <- t_nn + as.numeric(difftime(Sys.time(), t0, units = "secs"))

      rows[[length(rows) + 1L]] <- data.frame(
        locus = l,
        query = q$sid,
        group = g,
        removed_records = length(drop),
        training_records = length(train),
        true_species = q$species_binomial,
        true_genus = q$genus,
        specimen = q$specimen,
        stratum = ifelse(q$species_binomial %in% left$species_binomial, "present", "absent"),
        idtaxa_state = id$state,
        idtaxa_species = .bc_rates_binomial(id$predicted_species),
        idtaxa_genus = id$predicted_genus,
        idtaxa_reason = id$reason,
        idtaxa_species_confidence = id$species_confidence,
        idtaxa_species_threshold = id$species_threshold,
        blast,
        nn_state = nn$state,
        nn_species = .bc_rates_binomial(nn$predicted_species),
        nn_genus = nn$predicted_genus,
        nn_reason = nn$reason,
        nn_distance = nn$nn_distance,
        stringsAsFactors = FALSE
      )
      unlink(gd, recursive = TRUE)
    }

    timing[[length(timing) + 1L]] <- data.frame(
      locus = l,
      queries = sum(qs$locus == l),
      groups = length(unique(qs$group[qs$locus == l])),
      seconds_idtaxa = round(t_id, 1),
      seconds_blast = round(t_blast, 1),
      seconds_nn = round(t_nn, 1),
      stringsAsFactors = FALSE
    )
    message(sprintf(
      "%s: %d queries, IdTaxa %.0f s, BLAST %.0f s, nearest neighbour %.0f s",
      l, sum(qs$locus == l), t_id, t_blast, t_nn
    ))
  }

  res <- do.call(rbind, rows)
  rownames(res) <- NULL
  res$idtaxa <- .bc_rates_outcome(res$idtaxa_state, res$idtaxa_species, res$idtaxa_genus,
                                  res$true_species, res$true_genus)
  res$blast  <- .bc_rates_outcome(res$blast_state, res$blast_species, res$blast_genus,
                                  res$true_species, res$true_genus)
  res$nn     <- .bc_rates_outcome(res$nn_state, res$nn_species, res$nn_genus,
                                  res$true_species, res$true_genus)
  utils::write.csv(res, rows_file, row.names = FALSE)

  elapsed_mins <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))
  summaries <- .bc_rates_summarise(
    res,
    workers = workers,
    elapsed_mins = elapsed_mins,
    blastn_bin = blastn_bin,
    mafft_bin = mafft_bin
  )
  timing_df <- do.call(rbind, timing)
  rownames(timing_df) <- NULL

  utils::write.csv(summaries$rates, rates_file, row.names = FALSE)
  utils::write.csv(summaries$by_locus, by_locus_file, row.names = FALSE)
  utils::write.csv(summaries$paired, paired_file, row.names = FALSE)
  utils::write.csv(timing_df, timing_file, row.names = FALSE)
  writeLines(summaries$summary_lines, result_file)
  cat(summaries$summary_lines, sep = "\n")

  invisible(list(
    rates = summaries$rates,
    rows = res,
    by_locus = summaries$by_locus,
    paired = summaries$paired,
    timing = timing_df,
    summary_lines = summaries$summary_lines
  ))
}
