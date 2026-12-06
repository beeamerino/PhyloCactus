# Identification of a user query (11_barcoding/10_identify/). PhyloCactus 0.5.0: IdTaxa at 60, one model per
# locus trained on the whole library, a crop by 20-mer hits for contigs and plastomes, three reasons
# for state 3, one row per query and locus and never a row that combines loci.

#' The IdTaxa model of one locus trained on its whole library
#'
#' The object the outgroup control (`"CN2"`) trains, shared with the identification step so that
#' both answer a query the same way. The training seed keeps the key `"cn2"`, so the table of the
#' outgroup control does not change.
#' @noRd
.bc_idtaxa_whole_locus <- function(lib_dna, lib_tab, locus, seed, trained = NULL) {
  species <- stats::setNames(lib_tab$species, lib_tab$sid)
  lib_m <- as.matrix(lib_dna)[lib_tab$sid, , drop = FALSE]
  pool <- .bc_strand_pool(lib_m)
  lib_seqs <- gsub("-", "", toupper(apply(as.character(lib_m), 1, paste, collapse = "")), fixed = TRUE)
  names(lib_seqs) <- rownames(lib_m)
  if (is.null(trained)) {
    trained <- .bc_idtaxa_train(lib_seqs, species[names(lib_seqs)],
                                train_seed = .bc_idtaxa_whole_locus_seed(seed, locus))
  }
  list(species = species[names(lib_seqs)], pool = pool, lib_seqs = lib_seqs, trained = trained,
       core_pool = .bc_core_pool(lib_m), lib_m = lib_m, genus_cores = new.env())
}

#' The 20-mers of the core of a locus, with their distance to each end of the core
#'
#' The core is the span of alignment columns covered by `min_cover` or more of the library
#' sequences. Each 20-mer of a library sequence inside that span is kept with the number of bases
#' of that sequence before it and after it inside the core, the largest over the sequences that
#' hold it. The query is then cut only where it runs beyond those distances, so the ends of a
#' divergent query that lies inside the core are kept.
#' @noRd
.bc_core_pool <- function(lib_m, min_cover = 0.5, k = 20L) {
  m <- as.character(lib_m)
  covered <- which(colMeans(m != "-") >= min_cover)
  empty <- data.frame(kmer = character(0), before = integer(0), after = integer(0))
  if (length(covered) == 0L) return(empty)
  span <- m[, min(covered):max(covered), drop = FALSE]
  seqs <- gsub("-", "", toupper(apply(span, 1, paste, collapse = "")), fixed = TRUE)
  parts <- lapply(seqs, function(x) {
    n <- nchar(x) - k + 1L
    if (n < 1L) return(NULL)
    w <- substring(x, seq_len(n), seq_len(n) + k - 1L)
    ok <- !grepl("[^ACGT]", w)
    data.frame(kmer = w[ok], before = (seq_len(n) - 1L)[ok], after = (nchar(x) - (seq_len(n) + k - 1L))[ok],
               stringsAsFactors = FALSE)
  })
  d <- do.call(rbind, parts)
  if (is.null(d)) return(empty)
  before <- tapply(d$before, d$kmer, max)
  after <- tapply(d$after, d$kmer, max)
  data.frame(kmer = names(before), before = as.integer(before), after = as.integer(after[names(before)]),
             stringsAsFactors = FALSE)
}

#' Where a query runs beyond a core: first and last base to keep, or NULL with no core 20-mer
#' @noRd
.bc_core_cut <- function(oriented, pool) {
  hits <- .bc_kmer_hits(oriented, pool$kmer)
  if (length(hits) == 0L) return(NULL)
  h1 <- min(hits)
  h2 <- max(hits)
  k1 <- match(substr(oriented, h1, h1 + 19L), pool$kmer)
  k2 <- match(substr(oriented, h2, h2 + 19L), pool$kmer)
  c(h1 - min(h1 - 1L, pool$before[k1]),
    h2 + 19L + min(nchar(oriented) - (h2 + 19L), pool$after[k2]))
}

#' The core pool of one genus of a locus, computed once per call; NULL for a genus
#' with fewer than `min_sequences` sequences in the locus
#' @noRd
.bc_genus_core <- function(wl, genus, min_sequences = 3L) {
  if (exists(genus, envir = wl$genus_cores, inherits = FALSE)) return(get(genus, envir = wl$genus_cores))
  rows <- names(wl$species)[.bc_genus(unname(wl$species)) == genus]
  pool <- if (length(rows) >= min_sequences) .bc_core_pool(wl$lib_m[rows, , drop = FALSE]) else NULL
  assign(genus, pool, envir = wl$genus_cores)
  pool
}

#' @noRd
.bc_idtaxa_whole_locus_seed <- function(seed, locus) .bc_query_seed(seed, locus, "cn2", 0L, "<training>")

#' The model of a locus from the cache of step 10, or trained and cached
#'
#' The cache holds the training with the md5 of its library file and the seed. A different md5 or
#' seed trains again; otherwise the file is read and not rewritten.
#' @noRd
.bc_identify_model <- function(library_dir, lib, locus, seed, models_dir) {
  lib_file <- file.path(library_dir, paste0("LIB_", locus, ".fasta"))
  md5 <- unname(tools::md5sum(lib_file))
  dna <- ape::read.dna(lib_file, format = "fasta")
  rownames(dna) <- .bc_parse_header(labels(dna))$sid
  lib_tab <- lib[lib$locus == locus, , drop = FALSE]
  cache <- file.path(models_dir, paste0("MODEL_idtaxa_", locus, ".rds"))
  cached <- if (file.exists(cache)) readRDS(cache) else NULL
  if (!is.null(cached) && identical(cached$library_md5, md5) && identical(cached$seed, seed)) {
    return(.bc_idtaxa_whole_locus(dna, lib_tab, locus, seed, trained = cached$trained))
  }
  wl <- .bc_idtaxa_whole_locus(dna, lib_tab, locus, seed)
  dir.create(models_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(trained = wl$trained, locus = locus, library_md5 = md5, seed = seed,
               r_version = R.version.string,
               decipher_version = as.character(utils::packageVersion("DECIPHER"))), cache)
  wl
}

#' Start positions of the k-mers of `s` that are in the pool
#' @noRd
.bc_kmer_hits <- function(s, pool, k = 20L) {
  m <- nchar(s) - k + 1L
  if (m < 1L || length(pool) == 0L) return(integer(0))
  w <- substring(s, seq_len(m), seq_len(m) + k - 1L)
  which(w %in% pool)
}

#' The window of width `width` with the most hits, and the other windows with half as many
#'
#' Windows start at a hit. The region runs from the first to the last hit of the best window. The
#' other windows are found the same way on the hits left outside that region, one after the other,
#' while they hold at least half the hits of the best one.
#' @noRd
.bc_best_window <- function(hits, width, k = 20L) {
  if (length(hits) == 0L) return(NULL)
  pick <- function(h) {
    n <- vapply(h, function(p) sum(h >= p & h <= p + width - k), integer(1))
    i <- which.max(n)
    inside <- h[h >= h[i] & h <= h[i] + width - k]
    list(start = min(inside), end = max(inside) + k - 1L, hits = n[i])
  }
  best <- pick(hits)
  rest <- hits[hits < best$start | hits > best$end - k + 1L]
  other <- 0L
  while (length(rest) > 0L) {
    w <- pick(rest)
    if (w$hits < best$hits / 2) break
    other <- other + 1L
    rest <- rest[rest < w$start | rest > w$end - k + 1L]
  }
  best$other <- other
  best
}

#' Answer of one query for one locus
#' @noRd
.bc_identify_one <- function(s, id, locus, wl, width, threshold, min_overlap, seed) {
  n <- nchar(s)
  empty <- function(path, reason, start = NA_integer_, end = NA_integer_, other = NA_integer_,
                    orientation = NA_character_, trimmed = NA_integer_) {
    genus_trimmed <- NA_integer_
    cbind(data.frame(path = path, region_start = start, region_end = end,
                     region_length = if (is.na(start)) NA_integer_ else as.integer(end - start + 1L),
                     other_windows = other, orientation = orientation, core_trimmed = trimmed,
                     genus_core_trimmed = genus_trimmed, stringsAsFactors = FALSE),
          .bc_prediction_row(3L, reason = reason),
          data.frame(genus_idtaxa = NA_character_, species_idtaxa = NA_character_,
                     genus_confidence = NA_real_, species_confidence = NA_real_,
                     stringsAsFactors = FALSE))
  }
  path <- "whole"
  start <- 1L
  end <- n
  other <- 0L
  o <- .bc_orient_to_library(.bc_dnabin_row(s, "query"), wl$pool)
  if (o$orientation == "no_match") {
    if (n <= width) return(empty("none", "no_overlap"))
    fwd <- .bc_best_window(.bc_kmer_hits(s, wl$pool), width)
    rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(s)))
    rev <- .bc_best_window(.bc_kmer_hits(rc, wl$pool), width)
    if (is.null(fwd) && is.null(rev)) return(empty("none", "no_overlap"))
    if (is.null(fwd) || (!is.null(rev) && rev$hits > fwd$hits)) {
      start <- n - rev$end + 1L
      end <- n - rev$start + 1L
      other <- rev$other
    } else {
      start <- fwd$start
      end <- fwd$end
      other <- fwd$other
    }
    path <- "crop"
    region <- substr(s, start, end)
    o <- .bc_orient_to_library(.bc_dnabin_row(region, "query"), wl$pool)
    if (o$orientation == "no_match") return(empty(path, "no_overlap", start, end, other))
  }
  # The region is cut where it runs beyond the core of the locus, in the coordinates of the
  # query. Before the first core 20-mer the query keeps at most as many bases as the core holds
  # before that 20-mer, and the same after the last one.
  oriented <- toupper(paste(as.character(as.matrix(o$query)), collapse = ""))
  # Keeps bases t[1] to t[2] of the oriented region and moves start and end in query coordinates
  cut <- function(t) {
    if (o$orientation == "reverse") {
      new_start <- end - t[2] + 1L
      end <<- end - t[1] + 1L
    } else {
      new_start <- start + t[1] - 1L
      end <<- start + t[2] - 1L
    }
    start <<- new_start
    removed <- as.integer((t[1] - 1L) + (nchar(oriented) - t[2]))
    oriented <<- substr(oriented, t[1], t[2])
    removed
  }
  t <- .bc_core_cut(oriented, wl$core_pool)
  if (is.null(t)) return(empty(path, "no_overlap", start, end, other, o$orientation))
  before_j1 <- list(start = start, end = end, oriented = oriented)
  trimmed <- cut(t)
  if (end - start + 1L < min_overlap) {
    return(empty(path, "short_overlap", start, end, other, o$orientation, trimmed))
  }
  classify <- function() {
    .bc_classify_idtaxa(wl$lib_seqs, wl$species, oriented, threshold = threshold,
                        trained = wl$trained,
                        query_seed = .bc_query_seed(seed, locus, "cn2", 0L, id))
  }
  r <- classify()
  # The region as it was before the cut to the core of the locus, cut to the core of the genus reached; classified again when
  # that is not the region already classified. The core of a genus can be narrower or wider than
  # that of the locus.
  genus_trimmed <- 0L
  # Only after a first pass that assigns the genus (state 1 or 2)
  if (!is.na(r$genus_idtaxa) && r$state %in% 1:2) {
    gpool <- .bc_genus_core(wl, r$genus_idtaxa)
    tg <- if (is.null(gpool)) NULL else .bc_core_cut(before_j1$oriented, gpool)
    if (!is.null(tg) && tg[2] - tg[1] + 1L >= min_overlap) {
      j1 <- list(start = start, end = end, oriented = oriented)
      start <- before_j1$start
      end <- before_j1$end
      oriented <- before_j1$oriented
      genus_trimmed <- cut(tg)
      if (start == j1$start && end == j1$end) {
        genus_trimmed <- 0L
      } else {
        r <- classify()
      }
    }
  }
  cbind(data.frame(path = path, region_start = start, region_end = end,
                   region_length = as.integer(end - start + 1L), other_windows = other,
                   orientation = o$orientation, core_trimmed = trimmed,
                   genus_core_trimmed = genus_trimmed, stringsAsFactors = FALSE), r)
}

#' The wrong-species rates of step 10 for each locus, or NA with the reason
#' @noRd
.bc_identify_context <- function(metrics_dir, loci, threshold) {
  na <- data.frame(locus = loci, validation_ws_rate_species_present = NA_real_,
                   validation_ws_rate_species_absent = NA_real_, stringsAsFactors = FALSE)
  if (is.null(metrics_dir)) {
    message("No metrics_dir: the validation columns are NA.")
    return(na)
  }
  f <- file.path(metrics_dir, "TABLE_barcoding_metrics_summary_idtaxa.csv")
  if (!file.exists(f)) {
    message("No table of validation metrics (", f, "): the validation columns are NA.")
    return(na)
  }
  m <- utils::read.csv(f, stringsAsFactors = FALSE)
  m <- m[m$method == "idtaxa" & m$locus %in% loci, , drop = FALSE]
  if (nrow(m) > 0L && any(m$threshold != threshold)) {
    message("The validation rates were measured at threshold ", paste(unique(m$threshold), collapse = ", "),
            " and this call uses threshold ", threshold, ": the validation columns are NA.")
    return(na)
  }
  get <- function(l, sc) {
    v <- m$wrong_species_rate[m$locus == l & m$scheme == sc]
    if (length(v) == 1L) v else NA_real_
  }
  na$validation_ws_rate_species_present <- vapply(loci, get, numeric(1), sc = "species")
  na$validation_ws_rate_species_absent <- vapply(loci, get, numeric(1), sc = "genus")
  na
}

#' The species threshold of each locus, from step 9
#'
#' Read from `TABLE_barcoding_species_threshold_idtaxa.csv` of `threshold_dir`; a missing table or
#' locus takes `threshold`, with a message. Never under `threshold`.
#' @noRd
.bc_species_thresholds <- function(threshold_dir, loci, threshold) {
  out <- data.frame(locus = loci, species_threshold = rep(threshold, length(loci)), stringsAsFactors = FALSE)
  f <- if (is.null(threshold_dir)) NA_character_ else file.path(threshold_dir, "TABLE_barcoding_species_threshold_idtaxa.csv")
  if (is.na(f) || !file.exists(f)) {
    message("No species threshold table (", if (is.na(f)) "threshold_dir = NULL" else f, "): the species threshold of every ",
            "locus is ", threshold, ".")
    return(out)
  }
  st <- utils::read.csv(f, stringsAsFactors = FALSE)
  v <- st$species_threshold[match(loci, st$locus)]
  miss <- is.na(v)
  if (any(miss)) {
    message("No species threshold for ", paste(loci[miss], collapse = ", "), " in ", f, ": ", threshold, " is used.")
  }
  out$species_threshold <- ifelse(miss, threshold, pmax(v, threshold))
  out
}

#' Species threshold: a row named at species rank under the species threshold of its locus is named at genus
#' rank, keeping what IdTaxa reached
#' @noRd
.bc_apply_species_threshold <- function(tab, thr) {
  tab$species_threshold <- thr$species_threshold[match(tab$locus, thr$locus)]
  hit <- tab$state %in% 1L & !is.na(tab$species_confidence) & !is.na(tab$species_threshold) &
    tab$species_confidence < tab$species_threshold
  tab$state[hit] <- 2L
  tab$predicted_species[hit] <- NA_character_
  tab$reason[hit] <- "below_species_threshold"
  tab
}

#' A locus that answers at genus rank only
#'
#' A row of a locus of `genus_only_loci` that is still named at species rank after the species threshold is named at
#' genus rank, with reason `genus_only_locus`, keeping what IdTaxa reached. Rows in states 2 and 3,
#' and rows moved by the species threshold, are left as they are.
#' @noRd
.bc_apply_genus_only <- function(tab, genus_only_loci) {
  if (!length(genus_only_loci)) return(tab)
  hit <- tab$state %in% 1L & tab$locus %in% genus_only_loci
  tab$state[hit] <- 2L
  tab$predicted_species[hit] <- NA_character_
  tab$reason[hit] <- "genus_only_locus"
  tab
}

#' The candidates of a row moved to genus rank by a rule
#'
#' A row that IdTaxa named at species rank and that the species threshold or `genus_only_loci` moved to
#' state 2 kept the candidates of state 1, the one species IdTaxa reached. Its candidates become the
#' species of the named genus among the species of the locus in the library, sorted as
#' `.bc_idtaxa_row()` sorts them for a row that IdTaxa itself named at genus rank (0.5.6, P2-02).
#' @noRd
.bc_genus_candidates <- function(tab, lib) {
  moved <- which(tab$state %in% 2L & tab$reason %in% c("below_species_threshold", "genus_only_locus") &
                   !is.na(tab$predicted_genus))
  for (i in moved) {
    labels <- unique(lib$species[lib$locus == tab$locus[i]])
    cands <- sort(labels[.bc_genus(labels) == tab$predicted_genus[i]], method = "radix")
    tab$candidates[i] <- paste(cands, collapse = "|")
  }
  tab
}

#' Aligned reads are not accepted
#' @noRd
.bc_stop_aligned_reads <- function(path) {
  if (grepl("\\.(bam|cram|sam)$", path, ignore.case = TRUE)) {
    stop("Aligned reads (BAM, CRAM, SAM) are not accepted in 0.5.0. Convert them to FASTQ first, for ",
         "instance samtools fastq -1 reads_1.fastq.gz -2 reads_2.fastq.gz <file> (after samtools collate for a ",
         "sorted file), and give the two files to identify_barcoding_reads().", call. = FALSE)
  }
  invisible(TRUE)
}

#' The sequences a region is compared with for identity: those of UNMASKED_<locus>.fasta, named by
#' sid, when the library has it; otherwise the library sequences without gaps
#' @noRd
.bc_unmasked_seqs <- function(library_dir, locus, lib_seqs) {
  f <- file.path(library_dir, paste0("UNMASKED_", locus, ".fasta"))
  if (!file.exists(f)) return(lib_seqs)
  u <- Biostrings::readDNAStringSet(f)
  stats::setNames(toupper(as.character(u)), .bc_parse_header(names(u))$sid)
}

#' Library accessions whose sequence holds the region, or is held by it, on either strand
#'
#' A region identical to a library sequence is the query finding itself (or its own specimen): its
#' answer is not an independent identification, and the report says so.
#' @noRd
.bc_identical_to_library <- function(region, lib_seqs, min_overlap) {
  region <- toupper(region)
  if (nchar(region) < min_overlap) return(NA_character_)
  rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(region)))
  hit <- grepl(region, lib_seqs, fixed = TRUE) | grepl(rc, lib_seqs, fixed = TRUE)
  # A library sequence held by the region: only those whose first 20-mer is in the region are tested
  k <- 20L
  n <- nchar(region)
  cand <- which(!hit & nchar(lib_seqs) >= min_overlap & nchar(lib_seqs) <= n)
  if (length(cand) && n >= k) {
    kmers <- unique(c(substring(region, 1:(n - k + 1L), k:n), substring(rc, 1:(n - k + 1L), k:n)))
    cand <- cand[substr(lib_seqs[cand], 1L, k) %in% kmers]
    for (j in cand) hit[j] <- grepl(lib_seqs[[j]], region, fixed = TRUE) || grepl(lib_seqs[[j]], rc, fixed = TRUE)
  }
  if (!any(hit)) return(NA_character_)
  paste(sort(names(lib_seqs)[hit], method = "radix"), collapse = "; ")
}

#' The query as a named character vector, from a FASTA path, a DNAStringSet or a character vector
#' @noRd
.bc_identify_read_query <- function(query) {
  if (is.character(query) && length(query) == 1L && is.null(names(query)) && file.exists(query)) {
    .bc_stop_aligned_reads(query)
    first <- readLines(query, n = 1L, warn = FALSE)
    if (grepl("\\.(fastq|fq)(\\.gz)?$", query, ignore.case = TRUE) ||
        (length(first) == 1L && startsWith(first, "@"))) {
      stop("This is a FASTQ file of raw reads. Raw reads need assembly first: paired Illumina reads go to ",
           "identify_barcoding_reads(); identify_barcoding_query() takes sequences (FASTA, GenBank, a DNAStringSet or a ",
           "character vector).", call. = FALSE)
    }
    if (grepl("\\.(gb|gbk|gbff|genbank)$", query, ignore.case = TRUE) ||
        (length(first) == 1L && startsWith(first, "LOCUS"))) {
      pl <- .bc_parse_genbank(readLines(query, warn = FALSE))
      query <- stats::setNames(pl$sequence, pl$accession)
    } else {
      query <- Biostrings::readDNAStringSet(query)
    }
  }
  if (methods::is(query, "DNAStringSet")) query <- stats::setNames(as.character(query), names(query))
  if (!is.character(query) || length(query) == 0L) {
    stop("query must be a FASTA path, a DNAStringSet or a character vector of sequences.", call. = FALSE)
  }
  if (is.null(names(query))) names(query) <- paste0("query_", seq_along(query))
  empty_names <- is.na(names(query)) | !nzchar(names(query))
  names(query)[empty_names] <- paste0("query_", which(empty_names))
  stats::setNames(gsub("[^ACGTRYSWKMBDHVN]", "", toupper(unname(query))), names(query))
}

#' Identify user sequences against the barcoding library (step 11 of Tutorial 5)
#'
#' Classifies each query against the IdTaxa model of each locus of the library, or of the one
#' declared, and answers locus by locus with the three states of Module 14. It never combines
#' loci into one answer.
#'
#' @details
#' For each locus:
#' 1. The whole query is tested against the 20-mers of the locus on both strands, with the rule of
#'    the rest of Module 14 (share of 0.15, ratio of 3). If it matches, it is classified as it is
#'    (`path = "whole"`). This is the path of a Sanger sequence.
#' 2. If it does not match and it is longer than 1.5 times the longest library sequence of the
#'    locus, the region of the query with the most 20-mer hits in a window of that width is cropped
#'    and tested again (`path = "crop"`). `other_windows` counts the other windows with at least
#'    half as many hits, since an inverted repeat or an rDNA array can hold more than one copy.
#' 3. The region is cut to the core of the locus, the span of alignment columns covered by half or
#'    more of its library sequences: beyond its first and last 20-mer of the core, the query keeps
#'    only as many bases as the core itself holds there (`core_trimmed` gives the bases removed). A
#'    segment held by one or two references only is left out, so it cannot name them.
#' 4. When IdTaxa assigns a genus (state 1 or 2) with 3 or more sequences in the locus, the region as it was before
#'    step 3 is cut to the core of that genus, with the same rule, and classified again if that is
#'    not the region already classified (`genus_core_trimmed` gives the bases removed from it). The
#'    core of a genus can be narrower than that of the locus (two long references of a genus of
#'    short sequences cannot then take the queries of its absent species) or wider (a genus whose
#'    sequences are all longer than the core of the locus keeps them).
#' 5. State 3 is returned with its reason: `no_overlap` (no match), `short_overlap` (a region
#'    shorter than `min_overlap`) or `low_confidence` (IdTaxa's genus confidence under `threshold`).
#'
#' The model of each locus is IdTaxa trained on the whole library of the locus with a fixed seed,
#' the same model as the outgroup control of step 8. It is cached in `output_dir/models/` with the md5 of its
#' library file and trained again only when the library or the seed change. Each query has its own
#' seed, from `seed`, the locus and its identifier (the accession of a `Genus_species|accession`
#' name, the whole name otherwise). The random state of the session is left as it was.
#'
#' Each row carries, for its locus, the wrong-species rate of IdTaxa measured in step 10 with the
#' species present (`validation_ws_rate_species_present`, scheme E) and absent
#' (`validation_ws_rate_species_absent`, scheme G), when that table exists and was measured at the
#' same threshold.
#'
#' A locus whose library holds a single species cannot be trained: its rows are state 3 with reason
#' `single_species_library`.
#'
#' Raw reads (FASTQ) are not accepted: paired Illumina reads go to [identify_barcoding_reads()], a genome
#' assembly to [identify_barcoding_assembly()]. Aligned reads (BAM, CRAM, SAM) stop with the command that
#' converts them to FASTQ.
#'
#' @param query A FASTA or GenBank flat-file path (a GenBank record is named by its accession), a
#'   `Biostrings::DNAStringSet` or a named character vector of sequences.
#' @param locus Character or `NULL`. Loci to test; `NULL` tests every locus of the library.
#' @param library_dir Character. Directory of step 4, with the `LIB_<locus>.fasta` files.
#' @param metrics_dir Character. Directory of step 10, with
#'   `TABLE_barcoding_metrics_summary_idtaxa.csv`.
#' @param threshold_dir Character or `NULL`. Directory of step 9, with
#'   `TABLE_barcoding_species_threshold_idtaxa.csv`, written by
#'   `sweep_barcoding_threshold(method = "idtaxa")`: the species threshold of each locus
#'   (step 9). A row that IdTaxa names at species rank keeps the species only when its species
#'   confidence reaches that threshold; otherwise it is named at genus rank, with reason
#'   `below_species_threshold`, and keeps in `species_idtaxa` and `species_confidence` what IdTaxa
#'   reached. The value used is in the column `species_threshold`. Without the table, or for a locus
#'   it lacks, the species threshold is `threshold`, with a message.
#' @param genus_only_loci Character. Loci that answer at genus rank only: a row of
#'   one of them that IdTaxa names at species rank, over its species threshold, is named at genus rank,
#'   with reason `genus_only_locus`, and keeps in `species_idtaxa` and `species_confidence` what IdTaxa
#'   reached. Defaults to `"rbcL"`: on the library of this version, built from GenBank, the
#'   species answers of `rbcL` were right in 11 of 34 (single records, sets of records and plastomes),
#'   and its species threshold of step 9 is the floor of 60. `character(0)` lets every locus name a
#'   species.
#' @param output_dir Character. Where the table and the model cache are written.
#' @param run_name Character. Suffix of the output table, `TABLE_barcoding_identify_<run_name>.csv`.
#' @param threshold Numeric. IdTaxa confidence threshold. Defaults to 60, the operating threshold of
#'   the validation folds.
#' @param min_overlap Integer. Minimum length of the region to classify. Defaults to 100.
#' @param seed Integer. Seed of the models and of the queries. Defaults to 1, as in Tutorial 5.
#' @param processors Integer. Processors for `DECIPHER::IdTaxa()`.
#' @param sample Character or `NULL`. A name for the specimen when the sequences of `query` are
#'   several loci of one specimen: they are then one sample, with one report that reads them
#'   together. `NULL` (the default): each sequence is a sample of its own.
#' @param report Logical. Write the identification report ([report_barcoding_identification()]).
#'   The run record `RUN_<run_name>.csv` is written in any case.
#' @return Invisibly, the table of answers: one row per query and locus tested.
#' @seealso [run_barcoding_controls()], [sweep_barcoding_threshold()],
#'   [summarise_barcoding_metrics()].
#' @examples
#' \dontrun{
#' identify_barcoding_query("my_sequences.fasta")
#' identify_barcoding_query("my_plastome.fasta", run_name = "plastome")
#' }
#' @export
identify_barcoding_query <- function(query,
                                     locus = NULL,
                                     library_dir = file.path("11_barcoding", "4_library"),
                                     metrics_dir = file.path("11_barcoding", "11_metrics"),
                                     threshold_dir = file.path("11_barcoding", "9_threshold"),
                                     genus_only_loci = "rbcL",
                                     output_dir = file.path("11_barcoding", "10_identify"),
                                     run_name = "query",
                                     threshold = 60,
                                     min_overlap = 100L,
                                     seed = 1L,
                                     processors = 1L,
                                     sample = NULL,
                                     report = TRUE) {
  is_file <- is.character(query) && length(query) == 1L && is.null(names(query)) && file.exists(query)
  input_type <- "sequences"
  if (is_file) {
    first <- readLines(query, n = 1L, warn = FALSE)
    if (grepl("\\.(gb|gbk|gbff|genbank)$", query, ignore.case = TRUE) || (length(first) == 1L && startsWith(first, "LOCUS"))) {
      input_type <- "genbank"
    }
  }
  q <- .bc_identify_read_query(query)
  .bc_assert_output_dir(output_dir)
  lib <- .bc_library_from_dir(library_dir)
  loci_all <- sort(unique(lib$locus), method = "radix")
  if (is.null(locus)) {
    loci <- loci_all
  } else {
    missing_loci <- setdiff(locus, loci_all)
    if (length(missing_loci) > 0L) {
      stop("Locus not in the library: ", paste(missing_loci, collapse = ", "), ".", call. = FALSE)
    }
    loci <- loci_all[loci_all %in% locus]
  }
  restore_rng <- .bc_rng_state()
  on.exit(restore_rng(), add = TRUE)
  tab <- .bc_identify_table(q, loci, lib, library_dir, metrics_dir, output_dir, threshold, min_overlap, seed,
                            threshold_dir = threshold_dir, genus_only_loci = genus_only_loci)

  for (nm in unique(tab$query)) {
    if (all(tab$reason[tab$query == nm] %in% "no_overlap")) {
      message("Not assignable: no overlap with the library (", nm, ").")
    }
  }
  out_file <- file.path(output_dir, paste0("TABLE_barcoding_identify_", run_name, ".csv"))
  utils::write.csv(tab, out_file, row.names = FALSE)
  .bc_write_run_record(output_dir, run_name, input_path = if (is_file) query else "(sequences given in R)",
                       input_md5 = if (is_file) unname(tools::md5sum(query)) else NA_character_, input_type = input_type,
                       route = c(if (input_type == "genbank") "GenBank flat file read", "strand rule", "crop", "cut to locus core",
                                 "IdTaxa", "cut to genus core"),
                       library_dir = library_dir, loci = loci, models_dir = file.path(output_dir, "models"),
                       threshold = threshold, seed = seed, min_overlap = min_overlap, loci_declared = locus,
                       extra = if (!is.null(sample)) data.frame(kind = "setting", name = "sample", value = as.character(sample)))
  .bc_identify_banner(tab, out_file)
  if (isTRUE(report)) {
    report_barcoding_identification(run_name, results_dir = output_dir, library_dir = library_dir, metrics_dir = metrics_dir)
  }
  invisible(tab)
}

#' Identification table of step 10: every query against every locus, in the order of the queries
#'
#' Shared by [identify_barcoding_query()] and [identify_barcoding_assembly()]; the caller fixes and
#' restores the random state.
#' @noRd
.bc_identify_table <- function(q, loci, lib, library_dir, metrics_dir, output_dir, threshold, min_overlap, seed,
                               threshold_dir = NULL, genus_only_loci = "rbcL") {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  models_dir <- file.path(output_dir, "models")
  ids <- .bc_parse_header(names(q))$sid

  rows <- list()
  for (l in loci) {
    if (length(unique(lib$species[lib$locus == l])) < 2L) {
      # IdTaxa cannot be trained on one species: every query is state 3 for this locus, with its reason
      message("Locus ", l, ": the library holds one species only; IdTaxa cannot be trained and the locus is state 3 ",
              "(single_species_library).")
      for (i in seq_along(q)) {
        rows[[length(rows) + 1L]] <- cbind(
          data.frame(query = names(q)[i], locus = l, query_length = nchar(q[i]), .qi = i, stringsAsFactors = FALSE),
          data.frame(path = "none", region_start = NA_integer_, region_end = NA_integer_, region_length = NA_integer_,
                     other_windows = NA_integer_, orientation = NA_character_, core_trimmed = NA_integer_,
                     genus_core_trimmed = NA_integer_, stringsAsFactors = FALSE),
          .bc_prediction_row(3L, reason = "single_species_library"),
          data.frame(genus_idtaxa = NA_character_, species_idtaxa = NA_character_, genus_confidence = NA_real_,
                     species_confidence = NA_real_, identical_to_library = NA_character_, stringsAsFactors = FALSE))
      }
      next
    }
    wl <- .bc_identify_model(library_dir, lib, l, seed, models_dir)
    width <- floor(1.5 * max(nchar(wl$lib_seqs)))
    ident_seqs <- .bc_unmasked_seqs(library_dir, l, wl$lib_seqs)
    for (i in seq_along(q)) {
      r <- .bc_identify_one(unname(q[i]), ids[i], l, wl, width, threshold, min_overlap, seed)
      r$identical_to_library <- if (is.na(r$region_start)) NA_character_ else
        .bc_identical_to_library(substr(unname(q[i]), r$region_start, r$region_end), ident_seqs, min_overlap)
      rows[[length(rows) + 1L]] <- cbind(
        data.frame(query = names(q)[i], locus = l, query_length = nchar(q[i]), .qi = i,
                   stringsAsFactors = FALSE), r)
    }
  }
  tab <- do.call(rbind, rows)
  tab <- tab[order(tab$.qi, tab$locus, method = "radix"), , drop = FALSE]
  tab$threshold <- threshold
  tab <- .bc_apply_species_threshold(tab, .bc_species_thresholds(threshold_dir, loci, threshold))
  tab <- .bc_apply_genus_only(tab, genus_only_loci)
  tab <- .bc_genus_candidates(tab, lib)
  ctx <- .bc_identify_context(metrics_dir, loci, threshold)
  tab <- cbind(tab, ctx[match(tab$locus, ctx$locus), c("validation_ws_rate_species_present",
                                                        "validation_ws_rate_species_absent")])
  cols <- c("query", "locus", "query_length", "path", "region_start", "region_end",
            "region_length", "other_windows", "orientation", "state", "predicted_species",
            "predicted_genus", "candidates", "genus_idtaxa", "species_idtaxa", "genus_confidence",
            "species_confidence", "reason", "core_trimmed", "genus_core_trimmed", "identical_to_library", "threshold",
            "species_threshold", "validation_ws_rate_species_present",
            "validation_ws_rate_species_absent")
  tab <- tab[, cols]
  tab$query_length <- as.integer(tab$query_length)
  tab$region_start <- as.integer(tab$region_start)
  tab$region_end <- as.integer(tab$region_end)
  tab$region_length <- as.integer(tab$region_length)
  tab$other_windows <- as.integer(tab$other_windows)
  tab$core_trimmed <- as.integer(tab$core_trimmed)
  tab$genus_core_trimmed <- as.integer(tab$genus_core_trimmed)
  rownames(tab) <- NULL
  tab
}

#' @noRd
.bc_identify_banner <- function(tab, out_file) {
  cat("\n  ====================================================\n")
  cat("    Barcoding Identification Complete \U0001F335\n")
  cat("  ====================================================\n")
  cat("    Queries:          ", length(unique(tab$query)), "\n")
  cat("    Loci tested:      ", length(unique(tab$locus)), "\n")
  for (s in 1:3) cat("    State ", s, " rows:     ", sum(tab$state == s), "\n", sep = "")
  cat("    Table:            ", out_file, "\n")
  cat("  ====================================================\n\n")
  invisible(NULL)
}
