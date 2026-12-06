# -------------------------------------------------------------
# PhyloCactus: identification rates of the library against its own records, with two baselines
# [OPTIONAL ANALYSIS]
# -------------------------------------------------------------
# NOTE: This script is optional. It is not run during package builds, and Tutorial 6 does not run it:
# its section "How well this version identifies" reports the tables this script writes.
#
# Question. What does identify_barcoding_query(), the path a user takes, answer to one Sanger record
# of the library when every record of its own specimen is out of the library, and how does that
# compare with two answers without threshold on the same queries, the top hit of BLAST and the
# nearest neighbour?
#
# Queries. The library records themselves, as the unmasked sequence of step 1
# (UNMASKED_<locus>.fasta). Per locus, up to 20 records per genus, drawn with set.seed(1) over the
# loci and genera in alphabetical order.
#
# Own specimen set aside. A query is identified with every library record of its own specimen
# removed. identify_barcoding_query() trains IdTaxa on the library of each locus, so a library per
# query would mean one training per query; the queries are therefore put in groups in which no two
# queries share a species (the k-th query of a species goes to group k), and each group is identified
# against the library without the specimens of all its queries, one training per locus and group.
# The specimen of a record is its species (cut to the binomial) with the key of its GenBank
# specimen_voucher (collector surname and number when the voucher holds both, else the voucher in
# letters and digits, lower case); failing a voucher, the species with the isolate; failing both, the
# accession itself. The vouchers and isolates are read from GenBank once (package rentrez) and kept in
# TABLE_specimens.csv.
#
# Strata. A species is "present" when the library holds it once the records of the query's own
# specimen are set aside, and "absent" otherwise.
#
# Answers.
#   IdTaxa: identify_barcoding_query() with the defaults of Tutorial 6, the species thresholds of step
#   9 (11_barcoding/9_threshold) and rbcL at genus rank only (genus_only_loci = "rbcL").
#   BLAST top hit: BLAST+ blastn, task megablast, default scoring and e-value, -max_hsps 1,
#   -max_target_seqs 5000 so that every hit tied at the top is seen, against a database of the
#   training records of the locus and group (their unmasked sequences); no identity or coverage
#   threshold. At the highest bitscore, one species is state 1 (that species), several species of one
#   genus state 2 (the genus), species of several genera state 3; no hit is state 3 (the "best match"
#   of Meier et al. 2006, Systematic Biology 55: 715-728).
#   Nearest neighbour without threshold: the add path of step 7 for one query (MAFFT --add
#   --keeplength --auto into the training alignment of LIB_<locus>.fasta without the removed records,
#   p-distance "raw", at least 100 comparable positions, the three states of step 7); the remoteness
#   threshold of step 9 is not applied.
# Outcomes: species correct, genus correct, no answer, wrong species, wrong genus (a conflict between
# loci does not exist for one record). Species are compared as binomials.
#
# Writes, in 11_barcoding/12_identification_rates/ (refuses if TABLE_rates_rows.csv is there):
#   TABLE_specimens.csv          voucher, isolate and BioSample of every GenBank record of the library
#   TABLE_rates_rows.csv         one row per query: locus, group, stratum, true species and genus, and
#                                the answer and outcome of each method
#   TABLE_rates.csv              per method and stratum (and over both): counts of the five outcomes,
#                                rates per query, precision of the species and genus answers and the
#                                genus right at any rank. The rows IdTaxa, BLAST_top_hit and
#                                NN_no_threshold are rows 1 to 3 of Table 7 of the article and the two
#                                tables of the section "How well this version identifies" of Tutorial 6
#   TABLE_rates_by_locus.csv     the same per locus and stratum
#   TABLE_rates_paired.csv       IdTaxa against each baseline, query by query
#   TABLE_rates_timing.csv       seconds per locus and method
#   RESULT_rates.txt             the counts and the figures quoted in the text
# The other rows of Table 7 (Sanger records of one specimen, plastomes, Illumina reads, records left
# out of the mining) come from other measurements and are not written here.
#
# Needs the library of Tutorial 5 in the tutorial folder (11_barcoding/4_library/, step 4, and
# 11_barcoding/9_threshold/, step 9), blastn and makeblastdb (BLAST+) and mafft on the PATH, and a
# network connection the first time (rentrez). The reference run (library of 2026-10-13, 4811 queries
# over 15 loci in 173 groups) took about one hour for the baselines on 8 workers of the Mac (nearest
# neighbour 58 min, BLAST 4 min), besides the IdTaxa trainings of each locus and group.
# -------------------------------------------------------------
library(PhyloCactus)

tutorial_dir <- Sys.getenv("PHYLOCACTUS_TUTORIAL", "~/Desktop/PhyloCactus_Tutorial")
setwd(tutorial_dir)

lib_dir     <- file.path("11_barcoding", "4_library")
out_dir     <- file.path("11_barcoding", "12_identification_rates")
spec_file   <- file.path(out_dir, "TABLE_specimens.csv")
per_genus   <- 20L
workers     <- as.integer(Sys.getenv("PHYLOCACTUS_WORKERS", "8"))  # R processes for the nearest neighbour
SEED        <- 1L

if (file.exists(file.path(out_dir, "TABLE_rates_rows.csv"))) {
  stop(file.path(out_dir, "TABLE_rates_rows.csv"), " already exists: move it away before running again.")
}
for (p in c("blastn", "makeblastdb", "mafft")) if (!nzchar(Sys.which(p))) stop(p, " not found on the PATH")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
work <- file.path(out_dir, "work")
dir.create(work, showWarnings = FALSE)
t_start <- Sys.time()

# -------------------------------------------------------------
# Specimens and library
# -------------------------------------------------------------
norm_key <- function(x) gsub("[^a-z0-9]", "", tolower(ifelse(is.na(x), "", x)))
voucher_key <- function(v) {
  v <- tolower(ifelse(is.na(v), "", v))
  ifelse(grepl("[a-z]{3,}", v) & grepl("[0-9]", v),
         paste0(sub(".*?([a-z]{3,}).*", "\\1", v, perl = TRUE), "#", sub("^[^0-9]*([0-9]+).*$", "\\1", v)),
         gsub("[^a-z0-9]", "", v))
}
binomial <- function(x) sub("_(subsp|ssp|var|subvar|f|fo|forma)[.]?_.*$", "", x)

# specimen_voucher, isolate and BioSample of GenBank accessions, by batches of 200
fetch_specimens <- function(sids, file) {
  rows <- list()
  for (b in split(unique(sids), ceiling(seq_along(unique(sids)) / 200))) {
    txt <- NULL
    for (try in 1:3) {
      txt <- tryCatch(rentrez::entrez_fetch("nuccore", id = b, rettype = "gb", retmode = "text"), error = function(e) NULL)
      if (!is.null(txt)) break
      Sys.sleep(3 * try)
    }
    if (is.null(txt)) stop("GenBank did not answer for a batch starting at ", b[1])
    for (r in strsplit(txt, "\n//\n", fixed = TRUE)[[1]]) {
      acc <- sub("(?s).*\nVERSION +([^ \n]+).*", "\\1", r, perl = TRUE)
      if (!grepl("^[A-Z]+_?[0-9]+\\.[0-9]+$", acc)) next
      q <- function(tag) {
        m <- regmatches(r, regexpr(paste0("/", tag, "=\"[^\"]*\""), r))
        if (length(m)) gsub("\\s+", " ", sub(paste0("^/", tag, "=\""), "", sub("\"$", "", m))) else ""
      }
      bs <- regmatches(r, regexpr("BioSample: *SAM[A-Z]+[0-9]+", r))
      rows[[length(rows) + 1L]] <- data.frame(sid = acc, voucher = q("specimen_voucher"), isolate = q("isolate"),
                                              biosample = if (length(bs)) sub("BioSample: *", "", bs) else "",
                                              stringsAsFactors = FALSE)
    }
    Sys.sleep(0.4)
  }
  out <- do.call(rbind, rows)
  utils::write.csv(out, file, row.names = FALSE)
  out
}

lib <- PhyloCactus:::.bc_library_from_dir(lib_dir)
if (any(startsWith(lib$sid, "own:"))) {
  stop("The library holds records of the user's own samples (own:). Their specimens are not in GenBank; ",
       "this script measures the library built from GenBank alone.")
}
specimens <- if (file.exists(spec_file)) {
  utils::read.csv(spec_file, stringsAsFactors = FALSE, colClasses = "character")
} else {
  message("Reading the vouchers of ", length(unique(lib$sid)), " records from GenBank into ", spec_file)
  fetch_specimens(lib$sid, spec_file)
}
lib$species_binomial <- binomial(lib$species)
lib$genus <- sub("_.*$", "", lib$species_binomial)
sp <- specimens[match(lib$sid, specimens$sid), , drop = FALSE]
v <- voucher_key(sp$voucher)
iso <- norm_key(sp$isolate)
lib$specimen <- ifelse(nzchar(v), paste(lib$species_binomial, "v", v),
                ifelse(nzchar(iso), paste(lib$species_binomial, "i", iso), paste("acc", sub("\\.[0-9]+$", "", lib$sid))))

unmasked <- function(locus) {
  u <- Biostrings::readDNAStringSet(file.path(lib_dir, paste0("UNMASKED_", locus, ".fasta")))
  stats::setNames(as.character(u), PhyloCactus:::.bc_parse_header(names(u))$sid)
}

# A library folder without the given sids, for one locus (LIB and UNMASKED files)
reduced_library <- function(locus, drop_sids, dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  for (pre in c("LIB_", "UNMASKED_")) {
    f <- file.path(lib_dir, paste0(pre, locus, ".fasta"))
    if (!file.exists(f)) next
    s <- Biostrings::readDNAStringSet(f)
    keep <- !PhyloCactus:::.bc_parse_header(names(s))$sid %in% drop_sids
    Biostrings::writeXStringSet(s[keep], file.path(dir, basename(f)))
  }
  invisible(dir)
}

outcome <- function(state, pred_species, pred_genus, true_species, true_genus) {
  same <- function(a, b) !is.na(a) & !is.na(b) & a == b
  ifelse(state %in% 1L & same(pred_species, true_species), "species_correct",
  ifelse(state %in% 1L, "wrong_species",
  ifelse(state %in% 2L & same(pred_genus, true_genus), "genus_correct",
  ifelse(state %in% 2L, "wrong_genus", "abstention"))))
}

# -------------------------------------------------------------
# Queries and groups
# -------------------------------------------------------------
set.seed(SEED)
qs <- list()
for (l in sort(unique(lib$locus), method = "radix")) {
  d <- lib[lib$locus == l, , drop = FALSE]
  for (g in sort(unique(d$genus), method = "radix")) {
    x <- d[d$genus == g, , drop = FALSE]
    qs[[length(qs) + 1L]] <- x[if (nrow(x) > per_genus) sort(sample.int(nrow(x), per_genus)) else seq_len(nrow(x)), , drop = FALSE]
  }
}
qs <- do.call(rbind, qs)
qs$group <- NA_integer_
for (l in unique(qs$locus)) {
  qs$group[qs$locus == l] <- stats::ave(seq_len(sum(qs$locus == l)), qs$species_binomial[qs$locus == l], FUN = seq_along)
}
message(nrow(qs), " queries over ", length(unique(qs$locus)), " loci in ", nrow(unique(qs[c("locus", "group")])), " groups")

# -------------------------------------------------------------
# IdTaxa, BLAST top hit and nearest neighbour, one locus and group at a time
# -------------------------------------------------------------
tie_answer <- function(sp) {
  sp <- sort(unique(sp), method = "radix")
  gen <- unique(sub("_.*$", "", sp))
  if (length(sp) == 1L) list(state = 1L, species = sp, genus = gen)
  else if (length(gen) == 1L) list(state = 2L, species = NA_character_, genus = gen)
  else list(state = 3L, species = NA_character_, genus = NA_character_)
}

cl <- parallel::makePSOCKcluster(workers)
invisible(parallel::clusterEvalQ(cl, { suppressPackageStartupMessages(library(PhyloCactus)); NULL }))

rows <- list()
timing <- list()
for (l in sort(unique(qs$locus), method = "radix")) {
  un <- unmasked(l)
  dna <- ape::read.dna(file.path(lib_dir, paste0("LIB_", l, ".fasta")), format = "fasta", as.matrix = TRUE)
  rownames(dna) <- PhyloCactus:::.bc_parse_header(rownames(dna))$sid
  sp_bin <- stats::setNames(lib$species_binomial[lib$locus == l], lib$sid[lib$locus == l])
  t_id <- 0; t_blast <- 0; t_nn <- 0
  for (g in sort(unique(qs$group[qs$locus == l]))) {
    q <- qs[qs$locus == l & qs$group == g, , drop = FALSE]
    drop <- lib$sid[lib$locus == l & lib$specimen %in% q$specimen]
    train <- setdiff(lib$sid[lib$locus == l], drop)
    left <- lib[lib$locus == l & !lib$sid %in% drop, , drop = FALSE]
    gd <- file.path(work, paste0(l, "_g", g))

    # IdTaxa, through the identification path of a user
    t0 <- Sys.time()
    reduced_library(l, drop, file.path(gd, "lib"))
    id <- suppressMessages(identify_barcoding_query(stats::setNames(un[q$sid], q$sid), locus = l,
                                                    library_dir = file.path(gd, "lib"), metrics_dir = NULL,
                                                    threshold_dir = file.path("11_barcoding", "9_threshold"),
                                                    genus_only_loci = "rbcL",
                                                    output_dir = file.path(gd, "id"), run_name = "rates",
                                                    seed = SEED, report = FALSE))
    id <- id[match(q$sid, id$query), , drop = FALSE]
    t_id <- t_id + as.numeric(difftime(Sys.time(), t0, units = "secs"))

    # BLAST top hit
    t0 <- Sys.time()
    Biostrings::writeXStringSet(Biostrings::DNAStringSet(stats::setNames(gsub("-", "", un[train]), paste0("s", seq_along(train)))),
                                file.path(gd, "train.fasta"))
    Biostrings::writeXStringSet(Biostrings::DNAStringSet(stats::setNames(gsub("-", "", un[q$sid]), paste0("q", seq_len(nrow(q))))),
                                file.path(gd, "query.fasta"))
    if (system2("makeblastdb", c("-in", file.path(gd, "train.fasta"), "-dbtype", "nucl", "-out", file.path(gd, "db")),
                stdout = FALSE, stderr = FALSE) != 0) stop("makeblastdb failed for ", l, " group ", g)
    hits_file <- file.path(gd, "hits.tsv")
    if (system2("blastn", c("-task", "megablast", "-query", file.path(gd, "query.fasta"), "-db", file.path(gd, "db"),
                            "-outfmt", shQuote("6 qseqid sseqid pident length qlen evalue bitscore qcovhsp"),
                            "-max_hsps", "1", "-max_target_seqs", "5000", "-num_threads", as.character(workers),
                            "-out", hits_file), stdout = FALSE, stderr = FALSE) != 0) stop("blastn failed for ", l, " group ", g)
    h <- if (file.size(hits_file) > 0) utils::read.delim(hits_file, header = FALSE, stringsAsFactors = FALSE,
           col.names = c("qseqid", "sseqid", "pident", "length", "qlen", "evalue", "bitscore", "qcovhsp")) else NULL
    blast <- do.call(rbind, lapply(seq_len(nrow(q)), function(i) {
      x <- if (is.null(h)) NULL else h[h$qseqid == paste0("q", i), , drop = FALSE]
      if (is.null(x) || !nrow(x)) {
        return(data.frame(blast_state = 3L, blast_species = NA_character_, blast_genus = NA_character_,
                          blast_reason = "no_hit", blast_bitscore = NA_real_, blast_tied_hits = 0L))
      }
      top <- x[x$bitscore == max(x$bitscore), , drop = FALSE]
      a <- tie_answer(unname(sp_bin[train[as.integer(sub("^s", "", top$sseqid))]]))
      data.frame(blast_state = a$state, blast_species = a$species, blast_genus = a$genus,
                 blast_reason = if (a$state == 3L) "tie_across_genera" else NA_character_,
                 blast_bitscore = top$bitscore[1], blast_tied_hits = nrow(top))
    }))
    t_blast <- t_blast + as.numeric(difftime(Sys.time(), t0, units = "secs"))

    # Nearest neighbour without threshold, one MAFFT --add per query
    t0 <- Sys.time()
    train_aln <- PhyloCactus:::.bc_training_alignment(dna, train)
    pool <- PhyloCactus:::.bc_strand_pool(train_aln)
    nn <- do.call(rbind, parallel::parLapply(cl, unname(un[q$sid]), function(s, train_aln, sp, pool) {
      PhyloCactus:::.bc_classify_by_add(train_aln, sp, s, model = "raw", min_comparable = 100L, pool = pool,
                                        mafft_exec = "mafft", mafft_opts = "--auto")
    }, train_aln = train_aln, sp = sp_bin[train], pool = pool))
    t_nn <- t_nn + as.numeric(difftime(Sys.time(), t0, units = "secs"))

    rows[[length(rows) + 1L]] <- data.frame(
      locus = l, query = q$sid, group = g, removed_records = length(drop), training_records = length(train),
      true_species = q$species_binomial, true_genus = q$genus, specimen = q$specimen,
      stratum = ifelse(q$species_binomial %in% left$species_binomial, "present", "absent"),
      idtaxa_state = id$state, idtaxa_species = binomial(id$predicted_species), idtaxa_genus = id$predicted_genus,
      idtaxa_reason = id$reason, idtaxa_species_confidence = id$species_confidence,
      idtaxa_species_threshold = id$species_threshold,
      blast, nn_state = nn$state, nn_species = binomial(nn$predicted_species), nn_genus = nn$predicted_genus,
      nn_reason = nn$reason, nn_distance = nn$nn_distance, stringsAsFactors = FALSE)
    unlink(gd, recursive = TRUE)
  }
  timing[[length(timing) + 1L]] <- data.frame(locus = l, queries = sum(qs$locus == l),
                                              groups = length(unique(qs$group[qs$locus == l])),
                                              seconds_idtaxa = round(t_id, 1), seconds_blast = round(t_blast, 1),
                                              seconds_nn = round(t_nn, 1))
  message(sprintf("%s: %d queries, IdTaxa %.0f s, BLAST %.0f s, nearest neighbour %.0f s",
                  l, sum(qs$locus == l), t_id, t_blast, t_nn))
}
parallel::stopCluster(cl)
res <- do.call(rbind, rows)
res$idtaxa <- outcome(res$idtaxa_state, res$idtaxa_species, res$idtaxa_genus, res$true_species, res$true_genus)
res$blast <- outcome(res$blast_state, res$blast_species, res$blast_genus, res$true_species, res$true_genus)
res$nn <- outcome(res$nn_state, res$nn_species, res$nn_genus, res$true_species, res$true_genus)
utils::write.csv(res, file.path(out_dir, "TABLE_rates_rows.csv"), row.names = FALSE)

# -------------------------------------------------------------
# Rates per query and per answer
# -------------------------------------------------------------
lv <- c("species_correct", "genus_correct", "abstention", "wrong_species", "wrong_genus")
methods <- c(IdTaxa = "idtaxa", BLAST_top_hit = "blast", NN_no_threshold = "nn")
score <- function(idx, m) {
  o <- res[[m]][idx]
  n <- vapply(lv, function(x) sum(o == x), 0L)
  g_any <- res[[paste0(m, "_genus")]][idx]
  answered <- o != "abstention"
  g_right <- sum(answered & !is.na(g_any) & g_any == res$true_genus[idx])
  data.frame(queries = length(idx), as.list(n),
             rate_species_correct = round(n[["species_correct"]] / length(idx), 3),
             rate_wrong_species = round(n[["wrong_species"]] / length(idx), 3),
             rate_abstention = round(n[["abstention"]] / length(idx), 3),
             species_answers = n[["species_correct"]] + n[["wrong_species"]],
             precision_species = round(n[["species_correct"]] / max(1, n[["species_correct"]] + n[["wrong_species"]]), 3),
             genus_answers = n[["genus_correct"]] + n[["wrong_genus"]],
             precision_genus = round(n[["genus_correct"]] / max(1, n[["genus_correct"]] + n[["wrong_genus"]]), 3),
             answers = sum(answered), genus_right_any_rank = g_right,
             precision_genus_any_rank = round(g_right / max(1, sum(answered)), 3))
}
rate_tab <- function(by) {
  keys <- if (is.null(by)) list(all = seq_len(nrow(res))) else split(seq_len(nrow(res)), do.call(paste, c(res[by], sep = "\r")))
  do.call(rbind, lapply(names(methods), function(mn) do.call(rbind, lapply(keys, function(idx) {
    lab <- if (is.null(by)) data.frame(stratum = "both") else res[idx[1], by, drop = FALSE]
    cbind(data.frame(method = mn), lab, score(idx, methods[[mn]]))
  }))))
}
rates <- rbind(rate_tab("stratum"), rate_tab(NULL))
rates <- rates[order(match(rates$method, names(methods)), match(rates$stratum, c("present", "absent", "both"))), ]
utils::write.csv(rates, file.path(out_dir, "TABLE_rates.csv"), row.names = FALSE)
utils::write.csv(rate_tab(c("locus", "stratum")), file.path(out_dir, "TABLE_rates_by_locus.csv"), row.names = FALSE)
paired <- rbind(
  cbind(baseline = "BLAST_top_hit", as.data.frame(table(stratum = res$stratum, IdTaxa = res$idtaxa, other = res$blast))),
  cbind(baseline = "NN_no_threshold", as.data.frame(table(stratum = res$stratum, IdTaxa = res$idtaxa, other = res$nn))))
utils::write.csv(paired[paired$Freq > 0, ], file.path(out_dir, "TABLE_rates_paired.csv"), row.names = FALSE)
utils::write.csv(do.call(rbind, timing), file.path(out_dir, "TABLE_rates_timing.csv"), row.names = FALSE)

r <- function(m, s) rates[rates$method == m & rates$stratum == s, ]
fmt <- function(x) sprintf("%-16s %-8s %4d   %4d / %4d / %4d / %3d / %3d   %5.3f  %5.3f  %5.3f",
                           x$method, x$stratum, x$queries, x$species_correct, x$genus_correct, x$abstention,
                           x$wrong_species, x$wrong_genus, x$precision_species, x$precision_genus,
                           x$precision_genus_any_rank)
both <- r("IdTaxa", "both")
result <- c(
  "== Identification rates of the library against its own records, own specimen set aside ==",
  sprintf("PhyloCactus %s; %s; %s; workers %d", utils::packageVersion("PhyloCactus"),
          system2("blastn", "-version", stdout = TRUE)[1],
          tryCatch(system2("mafft", "--version", stdout = TRUE, stderr = TRUE)[1], error = function(e) "mafft"), workers),
  sprintf("Queries %d over %d loci, %d groups (present %d, absent %d)", nrow(res), length(unique(res$locus)),
          nrow(unique(res[c("locus", "group")])), sum(res$stratum == "present"), sum(res$stratum == "absent")),
  "Per query: species correct / genus correct / no answer / wrong species / wrong genus; per answer: precision",
  "of the species answers, of the genus answers, genus right among all answers",
  vapply(split(rates, seq_len(nrow(rates))), fmt, ""),
  sprintf("IdTaxa, both strata: %d of %d species answers wrong (%.1f %%)", both$wrong_species, both$species_answers,
          100 * both$wrong_species / max(1, both$species_answers)),
  sprintf("BLAST: no hit %d, tie across genera %d; nearest neighbour: no_match %d, tie_across_genera %d",
          sum(res$blast_reason %in% "no_hit"), sum(res$blast_reason %in% "tie_across_genera"),
          sum(res$nn_reason %in% "no_match"), sum(res$nn_reason %in% "tie_across_genera")),
  sprintf("Running time: %.1f min", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
writeLines(result, file.path(out_dir, "RESULT_rates.txt"))
unlink(work, recursive = TRUE)
cat(result, sep = "\n")
