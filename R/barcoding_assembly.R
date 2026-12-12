# ------------------------------------------------------------------------------
# Module 14, molecular identification (11_barcoding/), assembly step. PhyloCactus 0.5.0.
#
# Reads the same phylotaR workspace as the phylogeny (0_phylotaR_raw_Ingroup/), through the same
# function, and builds a library with every accession of every species: none of the three
# reductions to one sequence per species of the phylogeny is applied. Each sequence keeps its
# GenBank accession (sid) in the FASTA header, as Genus_species|sid.
# ------------------------------------------------------------------------------

#' Refuse an output directory inside the phylogeny's directories
#' @noRd
.bc_assert_output_dir <- function(output_dir) {
  parts <- strsplit(normalizePath(output_dir, mustWork = FALSE), "[/\\\\]")[[1]]
  hit <- parts[grepl("^0_phylotaR_raw_|^1_phylotaR_out_|^4_Cleaned$", parts)]
  if (length(hit) > 0) {
    stop("output_dir is inside a directory of the phylogeny, Modules 1 to 13 (", hit[1], "): ", output_dir,
         ". Module 14 writes only under its own directory.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Comparison key of clean_taxonomic_names(): spaces, hyphens and underscores collapsed
#' @noRd
.bc_checklist_key <- function(x) {
  x <- sub("\\|.*$", "", as.character(x))
  x <- gsub("[[:space:]_-]+", "_", trimws(x))
  gsub("^_+|_+$", "", x)
}

#' Checklist names, read as clean_taxonomic_names() reads them
#'
#' Every sheet of an Excel checklist except the `Facts` sheets, every rank, column `pureName`.
#' @noRd
.bc_read_checklist_names <- function(checklist_path) {
  if (grepl("\\.xlsx?$", checklist_path, ignore.case = TRUE)) {
    sheets <- readxl::excel_sheets(checklist_path)
    sheets <- sheets[!grepl("^facts", sheets, ignore.case = TRUE)]
    pure <- unlist(lapply(sheets, function(sh) {
      as.character(readxl::read_excel(checklist_path, sheet = sh)$pureName)
    }), use.names = FALSE)
  } else {
    pure <- as.character(utils::read.csv(checklist_path, stringsAsFactors = FALSE)$pureName)
  }
  unique(trimws(pure[!is.na(pure)]))
}

#' Taxonomic IDs of the Outgroup of Module 14
#'
#' The six genus-level NCBI Taxonomy IDs that the outgroup control queries the library with:
#' the three families that surround Cactaceae.
#'
#' - **Anacampserotaceae:** *Talinopsis* (107598), *Grahamia* (107617), *Anacampseros* (107583).
#' - **Portulacaceae:** *Portulaca* (3582).
#' - **Talinaceae:** *Talinum* (107600), *Talinella* (108056).
#'
#' *Talinopsis* is Anacampserotaceae, not Talinaceae, despite the name and the adjacent id.
#' *Amphipetalum* (1835425) is not requested: GenBank holds no nucleotide records for it, so the
#' request would only produce an empty download.
#'
#' **This is Module 14's own copy**. The phylogeny keeps its list in
#' `assemble_outgroup_phylotar()` and is not touched, so Module 14 runs without it. A test compares
#' the two and fails if they ever drift apart.
#'
#' @return Character vector of six taxonomic IDs.
#' @examples
#' barcoding_outgroup_taxids()
#' @export
barcoding_outgroup_taxids <- function() {
  c("107598", "107617", "107583", "3582", "107600", "108056")
}

#' What to mine, which is not the same as which parent resolves duplicates
#' @noRd
.bc_mining_taxids <- function(taxids, preferred_parent) {
  if (is.null(taxids)) preferred_parent else as.character(taxids)
}

#' Resolve the Names of a Set of Accessions, With or Without a Checklist
#'
#' Two behaviours, and the difference matters outside Cactaceae. With a checklist, the one the
#' branch uses for the ingroup: the checklist spelling for what matches and `NA` for what does
#' not. With `checklist_path = NULL`, no checklist at all: the GenBank names come back cleaned to
#' the `Genus_species` convention and nothing is dropped.
#'
#' The second is what the outgroup control needs. An outgroup query is, by construction, a
#' name that a checklist of Cactaceae does not hold, so resolving it against that checklist would
#' discard the whole control. The assembly of the ingroup keeps its checklist.
#'
#' @param genbank_names Character vector of names as GenBank writes them.
#' @param checklist_path Path to a checklist, a character vector of accepted names, or `NULL` for
#'   no checklist.
#' @return Character vector, one entry per input name.
#' @noRd
.bc_resolve_names <- function(genbank_names, checklist_path = NULL) {
  if (is.null(checklist_path) || (length(checklist_path) == 1L && is.na(checklist_path))) {
    cleaned <- gsub("[[:space:]]+", " ", trimws(as.character(genbank_names)))
    return(gsub(" ", "_", cleaned, fixed = TRUE))
  }
  name_vec <- if (length(checklist_path) == 1L && file.exists(checklist_path)) {
    .bc_read_checklist_names(checklist_path)
  } else {
    as.character(checklist_path)
  }
  .bc_match_names(genbank_names, name_vec)
}

#' Returns the checklist spelling with underscores for a name that matches, and `NA` for one that
#' does not. Synonyms are not resolved: the checklist holds accepted names only.
#' @noRd
.bc_match_names <- function(genbank_names, checklist_names) {
  checklist_names <- unique(trimws(checklist_names[!is.na(checklist_names)]))
  lookup <- stats::setNames(checklist_names, .bc_checklist_key(checklist_names))
  lookup <- lookup[!duplicated(names(lookup))]
  hit <- unname(lookup[.bc_checklist_key(genbank_names)])
  gsub("[[:space:]]+", "_", hit)
}

#' FASTA header of Module 14, Genus_species|sid
#' @noRd
.bc_header <- function(species, sid) paste0(species, "|", sid)

#' Species and sid from a branch header. Splits on "|" only, so hyphenated epithets survive.
#' @noRd
.bc_parse_header <- function(header) {
  data.frame(species = sub("\\|.*$", "", header),
             sid = sub("^[^|]*\\|", "", header),
             stringsAsFactors = FALSE)
}

#' Genus of an underscored binomial, ignoring a hybrid sign
#' @noRd
.bc_genus <- function(species) {
  tok <- strsplit(species, "_", fixed = TRUE)
  vapply(tok, function(t) {
    t <- t[!t %in% c("x", "X", "\u00d7")]
    if (length(t)) t[1] else NA_character_
  }, character(1))
}

#' Accessions whose name is not in the checklist, counted by GenBank name and locus
#'
#' `table()` over empty vectors drops both factor columns, so an empty result is built by hand and
#' keeps the three columns of the table.
#' @noRd
.bc_discarded_names <- function(kept) {
  d <- kept[is.na(kept$species), , drop = FALSE]
  if (nrow(d) == 0L) {
    return(data.frame(genbank_name = character(0), locus = character(0), accessions = integer(0),
                      stringsAsFactors = FALSE))
  }
  tab <- as.data.frame(table(genbank_name = d$genbank_name, locus = d$locus), stringsAsFactors = FALSE)
  tab <- tab[tab$Freq > 0, , drop = FALSE]
  names(tab)[names(tab) == "Freq"] <- "accessions"
  tab$accessions <- as.integer(tab$accessions)
  rownames(tab) <- NULL
  tab
}

#' Accession-level drop or flag report of step 1 (provisional_name, not_in_checklist, duplicate_name)
#' @noRd
.bc_dropped_or_flagged <- function(records, checklist_path = NULL, on_missing = c("drop", "flag")) {
  on_missing <- match.arg(on_missing)
  if (nrow(records) == 0L) {
    empty_rec <- records
    empty_rec$species <- character(0)
    return(list(dedup = empty_rec, retained = empty_rec, report = .empty_dropped_or_flagged_df()))
  }

  ls_key <- paste(records$locus, records$sid)
  is_dup_ls <- duplicated(ls_key)
  report_parts <- list()
  if (any(is_dup_ls)) {
    first_idx <- match(ls_key[is_dup_ls], ls_key)
    kept_cid <- records$cluster_id[first_idx]
    report_parts[[length(report_parts) + 1L]] <- data.frame(
      accession = as.character(records$sid[is_dup_ls]),
      original_name = as.character(records$genbank_name[is_dup_ls]),
      reason = rep("duplicate_name", sum(is_dup_ls)),
      locus = as.character(records$locus[is_dup_ls]),
      action = rep("dropped", sum(is_dup_ls)),
      selection_criterion = paste0("first_cluster_in_locus_retained (cluster_id=", kept_cid, ")"),
      stringsAsFactors = FALSE
    )
  }

  dedup <- records[!is_dup_ls, , drop = FALSE]
  dedup$species <- .bc_resolve_names(dedup$genbank_name, checklist_path)
  unmatched <- which(is.na(dedup$species))
  if (length(unmatched) > 0L) {
    report_parts[[length(report_parts) + 1L]] <- data.frame(
      accession = as.character(dedup$sid[unmatched]),
      original_name = as.character(dedup$genbank_name[unmatched]),
      reason = .classify_unmatched_taxonomic_name(dedup$genbank_name[unmatched]),
      locus = as.character(dedup$locus[unmatched]),
      action = rep(if (identical(on_missing, "drop")) "dropped" else "flagged", length(unmatched)),
      selection_criterion = rep(NA_character_, length(unmatched)),
      stringsAsFactors = FALSE
    )
  }

  if (identical(on_missing, "drop")) {
    retained <- dedup[!is.na(dedup$species), , drop = FALSE]
  } else {
    retained <- dedup
    if (length(unmatched) > 0L) {
      retained$species[unmatched] <- .bc_resolve_names(retained$genbank_name[unmatched], checklist_path = NULL)
    }
  }

  if (length(report_parts) > 0L) {
    report_df <- do.call(rbind, report_parts)
    report_df <- report_df[order(report_df$locus, report_df$reason, report_df$original_name, report_df$accession),
                           c("accession", "original_name", "reason", "locus", "action", "selection_criterion"),
                           drop = FALSE]
    rownames(report_df) <- NULL
  } else {
    report_df <- .empty_dropped_or_flagged_df()
  }

  list(dedup = dedup, retained = retained, report = report_df)
}

#' Resolve sids present in more than one cluster, with the rule of assemble_ingroup_phylotar()
#'
#' A sid in some cluster whose parent is `preferred_parent` is kept only there; otherwise it is kept
#' in the cluster with the lowest identifier.
#' @param records Data frame with `cluster_id` and `sid`, one row per cluster membership.
#' @param parent_of Named character vector: parent taxon of each cluster, named by cluster id.
#' @return List with `kept` and `removed` memberships.
#' @noRd
.bc_resolve_cluster_duplicates <- function(records, parent_of, preferred_parent = "3593") {
  prnt <- unname(parent_of[as.character(records$cluster_id)])
  dup <- records$sid %in% records$sid[duplicated(records$sid)]
  keep <- rep(TRUE, nrow(records))
  if (any(dup)) {
    groups <- split(which(dup), records$sid[dup])
    for (ix in groups) {
      if (any(prnt[ix] == preferred_parent, na.rm = TRUE)) {
        keep[ix] <- prnt[ix] %in% preferred_parent
      } else {
        keep[ix] <- records$cluster_id[ix] == min(records$cluster_id[ix])
      }
    }
  }
  list(kept = records[keep, , drop = FALSE], removed = records[!keep, , drop = FALSE])
}

#' Apply the curated accession exclusions, by (cluster, sid) pair
#'
#' A row whose pair does not exist in `records` removes nothing and is reported in `missing_pairs`.
#' @param removed_auto Memberships already removed as cluster duplicates, to count the effective
#'   exclusions.
#' @noRd
.bc_apply_manual_exclusions <- function(records, exclusions, removed_auto = NULL) {
  rec_key <- paste(records$cluster_id, records$sid)
  exc_key <- unique(paste(as.integer(exclusions$cluster_id), exclusions$sid))
  existing <- exc_key[exc_key %in% rec_key]
  auto_key <- if (is.null(removed_auto)) character(0) else paste(removed_auto$cluster_id, removed_auto$sid)
  exc_cluster <- as.integer(sub(" .*$", "", exc_key))
  list(
    kept = records[!rec_key %in% exc_key, , drop = FALSE],
    excluded_keys = existing,
    missing_pairs = setdiff(exc_key, rec_key),
    counts = list(
      n_file = length(exc_key),
      n_in_clusters = sum(exc_cluster %in% records$cluster_id),
      n_existing = length(existing),
      n_effective = length(setdiff(existing, auto_key))
    )
  )
}

#' Accession registry: one row per (locus, sid), no sid in two loci
#' @noRd
.bc_build_registry <- function(records) {
  req <- c("cluster_id", "sid", "locus", "species", "genbank_name")
  miss <- setdiff(req, names(records))
  if (length(miss) > 0) stop("Registry input lacks columns: ", paste(miss, collapse = ", "), call. = FALSE)
  r <- records[!duplicated(paste(records$locus, records$sid)), req, drop = FALSE]
  multi <- unique(r$sid[duplicated(r$sid)])
  if (length(multi) > 0) {
    stop("A sid is assigned to more than one locus: ", paste(utils::head(multi, 10), collapse = ", "), call. = FALSE)
  }
  out <- data.frame(
    sid = r$sid,
    species = r$species,
    genus = .bc_genus(r$species),
    locus = r$locus,
    cluster_id = as.integer(r$cluster_id),
    genbank_name = r$genbank_name,
    stringsAsFactors = FALSE
  )
  out <- out[order(out$locus, out$species, out$sid), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Locus name of every cluster, keeping the clusters whose gene is not recognised
#'
#' A cluster with no standardized marker name is kept under the provisional name `cluster_<ID>` and
#' listed with the GenBank description of its seed.
#' @param clusters Data frame with `ID`, `Marker_std` and `Description` (seed description).
#' @return List with `map` (`ID`, `Marker_std`, `provisional_locus`) and `unnamed` (`ID`, `locus`,
#'   `seed_description`).
#' @noRd
.bc_name_clusters <- function(clusters) {
  id <- as.character(clusters$ID)
  marker <- trimws(as.character(clusters$Marker_std))
  provisional <- is.na(marker) | !nzchar(marker)
  marker[provisional] <- paste0("cluster_", id[provisional])
  desc <- if ("Description" %in% names(clusters)) as.character(clusters$Description) else rep(NA_character_, length(id))
  list(
    map = data.frame(ID = id, Marker_std = marker, provisional_locus = provisional, stringsAsFactors = FALSE),
    unnamed = data.frame(ID = id[provisional], locus = marker[provisional], seed_description = desc[provisional],
                         stringsAsFactors = FALSE)
  )
}

#' Flag the loci named provisionally after their cluster (`cluster_<ID>`)
#' @noRd
.bc_flag_provisional <- function(tab) {
  if (is.null(tab)) return(tab)
  tab$provisional_locus <- grepl("^cluster_[0-9]+$", as.character(tab$locus))
  tab
}

#' Cluster funnel of step 1: how many clusters survive each stage
#' @noRd
.bc_cluster_funnel <- function(n_workspace, n_selected, n_with_sequences, marker_map) {
  data.frame(
    stage = c("clusters_in_workspace", "clusters_over_min_species", "clusters_with_sequences",
              "clusters_named", "clusters_unnamed_kept", "assembled_loci"),
    n = as.integer(c(n_workspace, n_selected, n_with_sequences, sum(!marker_map$provisional_locus),
                     sum(marker_map$provisional_locus), length(unique(marker_map$Marker_std)))),
    stringsAsFactors = FALSE
  )
}

#' The five context columns of the validation, per locus
#'
#' A species has replication in a locus when it has two or more distinct accessions in that locus.
#' Nothing is counted across loci.
#' @noRd
.bc_locus_summary <- function(registry) {
  loci <- sort(unique(registry$locus))
  do.call(rbind, lapply(loci, function(l) {
    d <- registry[registry$locus == l, , drop = FALSE]
    n_by_sp <- table(d$species)
    sp_by_gen <- tapply(d$species, d$genus, function(x) length(unique(x)))
    data.frame(
      locus = l,
      total_species = length(n_by_sp),
      species_with_replicate = sum(n_by_sp >= 2L),
      total_accessions = nrow(d),
      total_genera = length(sp_by_gen),
      genera_with_2plus_species = sum(sp_by_gen >= 2L),
      stringsAsFactors = FALSE
    )
  }))
}

#' Write one FASTA per locus, headers Genus_species|sid
#' @param sequences Character vector of sequences named by sid.
#' @noRd
.bc_write_locus_fastas <- function(registry, sequences, out_dir) {
  .bc_assert_output_dir(out_dir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  miss <- setdiff(registry$sid, names(sequences))
  if (length(miss) > 0) stop("No sequence for sid: ", paste(utils::head(miss, 10), collapse = ", "), call. = FALSE)
  paths <- character(0)
  for (l in sort(unique(registry$locus))) {
    d <- registry[registry$locus == l, , drop = FALSE]
    seqs <- Biostrings::DNAStringSet(toupper(unname(sequences[d$sid])))
    names(seqs) <- .bc_header(d$species, d$sid)
    f <- file.path(out_dir, paste0(l, ".fasta"))
    Biostrings::writeXStringSet(seqs, f)
    paths <- c(paths, f)
  }
  invisible(paths)
}

#' Seed metadata with a cache of Module 14: only seeds missing from the cache are fetched
#'
#' A seed whose fetch failed is not cached, so the next run tries again.
#' @noRd
.bc_seed_metadata_cached <- function(seeds, cache_csv, fetcher = cp_fetch_seed_metadata, ...) {
  seeds <- as.character(seeds)
  cached <- if (file.exists(cache_csv)) {
    utils::read.csv(cache_csv, stringsAsFactors = FALSE, colClasses = "character")
  } else {
    data.frame(Seed = character(0), Species = character(0), Description = character(0), stringsAsFactors = FALSE)
  }
  missing <- setdiff(unique(seeds), cached$Seed)
  if (length(missing) > 0) {
    fetched <- as.data.frame(fetcher(missing, ...), stringsAsFactors = FALSE)[, c("Seed", "Species", "Description")]
    fetched <- fetched[!(is.na(fetched$Species) & is.na(fetched$Description)), , drop = FALSE]
    cached <- rbind(cached, fetched)
    dir.create(dirname(cache_csv), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(cached, cache_csv, row.names = FALSE)
  }
  idx <- match(seeds, cached$Seed)
  tibble::tibble(Seed = seeds, Species = cached$Species[idx], Description = cached$Description[idx])
}

#' Compare Module 14's cluster-to-locus assignment with the phylogeny's
#' @noRd
.bc_compare_marker_maps <- function(branch, phylogeny) {
  b <- data.frame(ID = as.character(branch$ID), marker_branch = trimws(as.character(branch$Marker_std)),
                  stringsAsFactors = FALSE)
  p <- data.frame(ID = as.character(phylogeny$ID), marker_phylogeny = trimws(as.character(phylogeny$Marker_std)),
                  stringsAsFactors = FALSE)
  m <- merge(b, p, by = "ID", all = TRUE)
  m$state <- ifelse(is.na(m$marker_phylogeny), "branch_only",
              ifelse(is.na(m$marker_branch), "phylogeny_only",
              ifelse(m$marker_branch == m$marker_phylogeny, "same", "different")))
  m <- m[order(suppressWarnings(as.integer(m$ID)), m$ID), , drop = FALSE]
  rownames(m) <- NULL
  m
}

#' Assemble the Reference Library of Module 14
#'
#' Builds the multi-accession reference library of the molecular diagnostic section from the
#' `phylotaR` workspace shared with the phylogeny. The workspace is read, or created with the same
#' `phylotaR` call as [assemble_ingroup_phylotar()] when it does not exist, so either branch can run
#' first. Clusters are selected with the phylogeny's criterion (more than `min_species` species).
#' Sequences present in several clusters are resolved with the phylogeny's rule and the curated
#' accession exclusions are applied, but none of the reductions to one sequence per species is: every
#' accession of every species is kept. Each cluster is assigned to a locus with the same code as the
#' phylogeny, from GenBank metadata cached under `output_dir/cache/`. Names are reconciled against the
#' checklist with the rule of [clean_taxonomic_names()]; by default (`on_missing = "drop"`), names
#' that do not match are dropped and classified per accession in `TABLE_barcoding_dropped_or_flagged.csv`
#' (`"provisional_name"`, `"not_in_checklist"` or `"duplicate_name"`), alongside
#' `TABLE_barcoding_checklist_provenance.json`. Synonyms and approximate matches are not resolved.
#'
#' @param wd_path Character. The `phylotaR` workspace, shared with the phylogeny (e.g.
#'   `0_phylotaR_raw_Ingroup`).
#' @param output_dir Character. Root of Module 14. Refused if it lies inside a directory of the
#'   phylogeny. Defaults to `"11_barcoding"`.
#' @param target_genes_file,genes_map_file Character. Marker definitions; default to the files
#'   distributed with the package, as in [assemble_ingroup_phylotar()].
#' @param manual_exclusions_file Character. Curated accession exclusions; defaults to
#'   `inst/extdata/manual_exclusions_ingroup.csv`.
#' @param apply_manual_exclusions Logical. Apply the curated exclusions? Defaults to `TRUE`.
#' @param checklist_path Character. Accepted checklist (Korotkova *et al*. 2021); `NULL`, the default,
#'   uses the local copy named by `phylocactus_checklist()`. `NA` applies no checklist and keeps every
#'   GenBank name, cleaned to `Genus_species`: that is what the outgroup of the outgroup control needs, since a
#'   checklist of Cactaceae would discard every outgroup name.
#' @param min_species Integer. A cluster is retained when it holds more than this number of species.
#'   Defaults to `50`, as in the phylogeny.
#' @param extra_records_dir Character or `NULL`. A folder written by [extract_barcoding_plastome_loci()];
#'   its records are appended to their loci and the registry gains a `source` column (`phylotaR` or
#'   `genbank_plastome`). `NULL`, the default, leaves the step as it was.
#' @param own_dir Character or `NULL`. A folder of own data (`0_own/`): `SAMPLES.csv` (`sample`,
#'   `species`, `voucher`, `data_type`, `published`, `notes`) and one FASTA per library locus, named as
#'   the locus, with headers `>sample`. The records join their loci before the cut of long records,
#'   with the sid `own:<sample>:<locus>` and `source = "own"`; a record whose sample is not in the
#'   sheet, whose species is not in the checklist or whose locus is not in the registry is left out and
#'   listed in `TABLE_barcoding_own_left_out.csv`. `NULL`, the default, leaves the step as it was.
#' @param preferred_parent Character. NCBI Taxonomy ID of the focal ingroup, used to decide which
#'   cluster keeps a sid that sits in two. Defaults to `"3593"`.
#' @param taxids Character vector or `NULL`. What to mine from GenBank when the workspace of
#'   `wd_path` does not exist yet, which is what lets Module 14 run without the phylogeny having
#'   run first. `NULL` mines `preferred_parent`, the behaviour of earlier versions. Several IDs are mined
#'   together, as [barcoding_outgroup_taxids()] returns them for the outgroup control.
#' @param ncbi_dr Character or `NULL`. Directory of the BLAST+ binaries, used only when the workspace
#'   has to be created.
#' @param force_download Logical. Mine GenBank again even if the workspace exists. Defaults to `FALSE`.
#' @param mnsql,mxsql Integer. Shortest and longest sequence, in bases, that a new mining keeps
#'   (`phylotaR::setup()`); 100 and 5000 by default. Used only when GenBank is mined.
#' @param notify Logical. Send an email through [send_run_notification()] when step 1 ends, finished
#'   or failed, and another when a mining ends or fails (reading an existing workspace mines nothing).
#'   A notification that cannot be sent is reported and never fails the step. Defaults to `FALSE`.
#' @param notify_to,notify_credentials Passed to [send_run_notification()] as `to` and `credentials`.
#' @param on_missing Character. Action for accessions whose name is absent from the checklist: `"drop"`
#'   (default) excludes them from the registry and records `"dropped"`, whereas `"flag"` retains them
#'   under their cleaned GenBank name and records `"flagged"` in `TABLE_barcoding_dropped_or_flagged.csv`.
#' @param phylogeny_map_file Character or `NULL`. Cluster-to-locus table of the phylogeny, compared
#'   with Module 14's own when it exists. Defaults to
#'   `1_phylotaR_out_Ingroup/TABLE_CLUSTER_MARKER_ASSIGNMENT_INGROUP.csv` next to `wd_path`.
#' @return Invisibly, a list with `registry`, `summary`, `marker_map`, `comparison`, `funnel` and `counts`.
#'   Files written under `output_dir/1_assembly/`: one FASTA per locus,
#'   `TABLE_barcoding_accession_registry.csv`, `TABLE_barcoding_cluster_marker_assignment.csv`,
#'   `TABLE_barcoding_marker_assignment_comparison.csv` (when the phylogeny's table exists),
#'   `TABLE_barcoding_discarded_names.csv`, `TABLE_barcoding_dropped_or_flagged.csv`,
#'   `TABLE_barcoding_checklist_provenance.json` and `TABLE_barcoding_replication_summary_assembly.csv`.
#' @references
#' Korotkova, N., Aquino, D., Arias, S., Eggli, U., Franck, A., Gómez-Hinostrosa, C., Guerrero, P. C.,
#' Hernández, H. M., Kohlbecker, A., Köhler, M., Luther, K., Majure, L. C., Müller, A., Metzing, D.,
#' Nyffeler, R., Sánchez, D., Schlumpberger, B. O., & Berendsohn, W. G. (2021). Cactaceae at
#' Caryophyllales.org – a dynamic online species-level taxonomic backbone for the family.
#' *Willdenowia*, 51(2), 251-270. \doi{10.3372/wi.51.51208}
#' @examples
#' \dontrun{
#' assemble_barcoding_dataset(
#'   wd_path = "0_phylotaR_raw_Ingroup",
#'   output_dir = "11_barcoding"
#' )
#' }
#' @export
assemble_barcoding_dataset <- function(wd_path,
                                       output_dir = "11_barcoding",
                                       target_genes_file = NULL,
                                       genes_map_file = NULL,
                                       manual_exclusions_file = NULL,
                                       apply_manual_exclusions = TRUE,
                                       checklist_path = NULL,
                                       min_species = 50,
                                       preferred_parent = "3593",
                                       taxids = NULL,
                                       ncbi_dr = NULL,
                                       force_download = FALSE,
                                       mnsql = 100L,
                                       mxsql = 5000L,
                                       phylogeny_map_file = NULL,
                                       extra_records_dir = NULL,
                                       own_dir = NULL,
                                       notify = FALSE,
                                       notify_to = NULL,
                                       notify_credentials = NULL,
                                       on_missing = c("drop", "flag")) {
  on_missing <- match.arg(on_missing)
  .bc_assert_output_dir(output_dir)
  # Email when step 1 ends, finished or failed; the email of the mining is sent apart
  step_done <- FALSE
  if (isTRUE(notify)) {
    started <- Sys.time()
    on.exit(.bc_notify_step(ok = step_done, analysis = "barcoding assembly (step 1)", started = started,
                            outputs = c("Registry" = file.path(output_dir, "1_assembly", "TABLE_barcoding_accession_registry.csv"),
                                        "Log" = file.path(output_dir, "logs", "LOG_barcoding_assembly.txt")),
                            error_message = if (step_done) "" else geterrmessage(),
                            to = notify_to, credentials = notify_credentials), add = TRUE)
  }

  if (is.null(target_genes_file)) target_genes_file <- system.file("extdata", "target_genes.txt", package = "PhyloCactus")
  if (is.null(genes_map_file)) genes_map_file <- system.file("extdata", "genes_map.csv", package = "PhyloCactus")
  if (is.null(manual_exclusions_file)) manual_exclusions_file <- system.file("extdata", "manual_exclusions_ingroup.csv", package = "PhyloCactus")
  # NULL keeps the checklist of Cactaceae, the default of the ingroup.
  # NA is the way to ask for no checklist at all, which is what the outgroup control needs.
  if (is.null(checklist_path)) checklist_path <- phylocactus_checklist()
  if (is.null(phylogeny_map_file)) {
    phylogeny_map_file <- file.path(dirname(normalizePath(wd_path, mustWork = FALSE)), "1_phylotaR_out_Ingroup",
                                    "TABLE_CLUSTER_MARKER_ASSIGNMENT_INGROUP.csv")
  }
  files <- c(target_genes_file, genes_map_file, checklist_path)
  files <- files[!is.na(files)]
  for (f in files) {
    if (!nzchar(f) || !file.exists(f)) stop("Input file not found: ", f, call. = FALSE)
  }

  dir_asm <- file.path(output_dir, "1_assembly")
  dir_cache <- file.path(output_dir, "cache")
  dir_logs <- file.path(output_dir, "logs")
  for (d in c(dir_asm, dir_cache, dir_logs)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

  path_log <- file.path(dir_logs, "LOG_barcoding_assembly.txt")
  if (file.exists(path_log)) file.remove(path_log)
  log_message <- function(...) {
    msg <- paste0("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] ", paste(..., collapse = ""))
    cat(msg, "\n")
    write(msg, file = path_log, append = TRUE)
  }
  log_message("Assembling the molecular diagnostic library (no reduction to one sequence per species).")

  # Marker definitions, read as in assemble_ingroup_phylotar()
  markers_df <- utils::read.table(target_genes_file, header = TRUE, stringsAsFactors = FALSE)
  markers <- unique(cp_normalize_marker(as.character(markers_df$markers)))
  pattern <- cp_build_pattern(markers)
  genes_map_df <- utils::read.csv(genes_map_file, stringsAsFactors = FALSE) |>
    dplyr::mutate(search = cp_normalize_marker(search), replace = trimws(replace)) |>
    dplyr::distinct(search, .keep_all = TRUE)
  gene_lookup <- genes_map_df |> dplyr::select(search_gene = search, Gene_std = replace)
  marker_lookup <- genes_map_df |> dplyr::select(search_marker = search, Marker_std = replace)

  # 1. Workspace, shared with the phylogeny
  phylota <- .phylotar_load_or_mine(wd_path, preferred_parent = preferred_parent,
                                    txid = .bc_mining_taxids(taxids, preferred_parent), ncbi_dr = ncbi_dr,
                                    force_download = force_download, log_message = log_message,
                                    mnsql = mnsql, mxsql = mxsql,
                                    notify = notify, notify_to = notify_to, notify_credentials = notify_credentials)
  log_message("Workspace: ", length(phylota@cids), " clusters, ", length(phylota@sids), " sequences in clusters.")

  # 2. Clusters, with the phylogeny's criterion. The species count is taken on the reduced object, as
  # in assemble_ingroup_phylotar(); the records are then taken from the unreduced clusters.
  species_reduced <- phylotaR::drop_by_rank(phylota, rnk = "species", n = 1)
  cluster_ids <- species_reduced@cids
  # The clusters of one locus pooled before the cut, as in the phylogeny
  cluster_locus <- .cp_cluster_loci(phylota, pattern, genes_map_df, marker_lookup)
  cluster_species <- .cp_cluster_species(species_reduced)
  # Only the clusters that overlap the main cluster of their locus are pooled
  overlap <- .cp_cluster_overlap(phylota, cluster_locus, cluster_species)
  by_locus <- .cp_select_clusters_by_locus(cluster_species, cluster_locus, min_species, overlap = overlap)
  utils::write.csv(by_locus$table, file.path(dir_asm, "TABLE_barcoding_loci_over_min_species.csv"), row.names = FALSE)
  utils::write.csv(by_locus$fragments, file.path(dir_asm, "TABLE_barcoding_clusters_not_pooled.csv"), row.names = FALSE)
  log_message("Clusters not pooled with their locus (no overlap with its main cluster): ", nrow(by_locus$fragments))
  keep_clusters <- intersect(cluster_ids, as.character(by_locus$keep))
  selected <- phylotaR::drop_clstrs(phylota, cid = keep_clusters)
  log_message("Clusters of loci with more than ", min_species, " species (clusters of one locus pooled): ",
              length(selected@cids))

  records <- do.call(rbind, lapply(selected@cids, function(cid) {
    data.frame(cluster_id = as.integer(cid), sid = as.character(selected@clstrs[[cid]]@sids),
               stringsAsFactors = FALSE)
  }))
  log_message("Cluster memberships: ", nrow(records), "; distinct sids: ", length(unique(records$sid)))

  # 3. Accession-level filters of the phylogeny, unchanged
  parent_of <- vapply(selected@cids, function(cid) cp_get_cluster_parent(selected, cid), character(1))
  names(parent_of) <- selected@cids
  dd <- .bc_resolve_cluster_duplicates(records, parent_of, preferred_parent = preferred_parent)
  log_message("Redundant cluster memberships removed (not accessions): ", nrow(dd$removed))
  kept <- dd$kept
  counts_manual <- NULL
  if (isTRUE(apply_manual_exclusions) && nzchar(manual_exclusions_file) && file.exists(manual_exclusions_file)) {
    # The list is keyed by (locus, sid); its pairs in this workspace
    ex_pairs <- .cp_exclusion_pairs(utils::read.csv(manual_exclusions_file, stringsAsFactors = FALSE), records, cluster_locus)
    log_message("Manual exclusions: ", ex_pairs$counts$n_file, " (locus, accession) rows in the list; ",
                ex_pairs$counts$n_matched, " found in the selected clusters.")
    me <- .bc_apply_manual_exclusions(records, ex_pairs$pairs, removed_auto = dd$removed)
    kept <- kept[!paste(kept$cluster_id, kept$sid) %in% me$excluded_keys, , drop = FALSE]
    counts_manual <- me$counts
    log_message("Manual exclusions: ", me$counts$n_file, " (cluster, accession) pairs from the list; ", me$counts$n_in_clusters,
                " in the selected clusters; ", me$counts$n_existing, " whose (cluster, sid) pair exists; ",
                me$counts$n_effective, " effective.")
    if (length(me$missing_pairs) > 0) {
      log_message("Exclusion rows whose pair does not exist: ", paste(me$missing_pairs, collapse = "; "))
    }
  } else if (!isTRUE(apply_manual_exclusions)) {
    log_message("Manual exclusions DISABLED (apply_manual_exclusions = FALSE).")
  }

  txids <- vapply(kept$sid, function(s) as.character(selected@sqs[[s]]@txid), character(1), USE.NAMES = FALSE)
  kept$genbank_name <- cp_clean_species_name(phylotaR::get_tx_slot(selected, txid = txids, slt_nm = "scnm"))

  # 4. Cluster-to-locus assignment, with the phylogeny's code and Module 14's own caches
  metadata <- cp_download_all_metadata(unique(kept$sid),
                                       file.path(dir_cache, "CACHE_GENBANK_METADATA_BARCODING.csv"),
                                       batch_size = 200, sleep_time = 0.5, max_retries = 5,
                                       log_message = log_message)
  df_meta <- data.frame(cluster_id = kept$cluster_id, species = kept$genbank_name, sid = kept$sid,
                        stringsAsFactors = FALSE) |>
    dplyr::left_join(metadata, by = "sid") |>
    cp_annotate_marker_text(pattern = pattern, genes_map_df = genes_map_df)

  cleaned_clstrs <- selected@clstrs
  for (i in seq_along(cleaned_clstrs@clstrs)) {
    cid <- names(cleaned_clstrs@clstrs)[i]
    cleaned_clstrs@clstrs[[i]]@sids <- intersect(cleaned_clstrs@clstrs[[i]]@sids,
                                                 kept$sid[kept$cluster_id == as.integer(cid)])
  }
  selected_clean <- selected
  selected_clean@clstrs <- cleaned_clstrs
  nonempty <- as.character(sort(unique(kept$cluster_id)))
  phylota_final <- phylotaR::drop_clstrs(phylota = selected_clean, cid = nonempty)
  log_message("Clusters with sequences after the accession-level filters: ", length(phylota_final@cids))

  smmry <- phylotaR::summary(phylota_final) |> dplyr::mutate(ID = as.integer(ID))
  cluster_gene_summary <- cp_summarise_cluster_markers(df_meta) |> dplyr::mutate(cluster_id = as.integer(cluster_id))
  smmry <- smmry |> dplyr::left_join(cluster_gene_summary, by = c("ID" = "cluster_id"))
  seed_meta <- .bc_seed_metadata_cached(smmry$Seed, file.path(dir_cache, "CACHE_SEED_METADATA_BARCODING.csv"),
                                        log_message = log_message)
  smmry <- .cp_enrich_cluster_summary(smmry, seed_meta, pattern, gene_lookup, marker_lookup)

  # Clusters whose gene is not recognised in target_genes.txt stay in the funnel under a provisional
  # name, so a locus that is new in GenBank is not lost at this point.
  named <- .bc_name_clusters(data.frame(ID = smmry$ID, Marker_std = smmry$Marker_std,
                                        Description = smmry$Description, stringsAsFactors = FALSE))
  marker_map <- named$map
  if (nrow(named$unnamed) > 0) {
    log_message("Clusters with no recognised gene, kept under a provisional name: ",
                paste(named$unnamed$locus, collapse = ", "))
  }
  utils::write.csv(named$unnamed, file.path(dir_asm, "TABLE_barcoding_unnamed_clusters.csv"), row.names = FALSE)
  utils::write.csv(marker_map, file.path(dir_asm, "TABLE_barcoding_cluster_marker_assignment.csv"), row.names = FALSE)
  funnel <- .bc_cluster_funnel(n_workspace = length(phylota@cids), n_selected = length(selected@cids),
                               n_with_sequences = length(phylota_final@cids), marker_map = marker_map)
  utils::write.csv(funnel, file.path(dir_asm, "TABLE_barcoding_cluster_funnel.csv"), row.names = FALSE)

  comparison <- NULL
  if (file.exists(phylogeny_map_file)) {
    comparison <- .bc_compare_marker_maps(marker_map, utils::read.csv(phylogeny_map_file, stringsAsFactors = FALSE))
    utils::write.csv(comparison, file.path(dir_asm, "TABLE_barcoding_marker_assignment_comparison.csv"), row.names = FALSE)
    tab <- table(comparison$state)
    log_message("Comparison with the phylogeny's assignment: ",
                paste(names(tab), as.integer(tab), sep = " ", collapse = "; "))
  } else {
    log_message("No cluster-to-locus table of the phylogeny found; no comparison written.")
  }

  kept$locus <- marker_map$Marker_std[match(as.character(kept$cluster_id), marker_map$ID)]
  kept <- kept[!is.na(kept$locus), , drop = FALSE]

  # 5. Names, with the rule of clean_taxonomic_names(), checklist provenance JSON and accession report
  n_chk_names <- if (is.null(checklist_path) || (length(checklist_path) == 1L && is.na(checklist_path))) {
    0L
  } else if (length(checklist_path) == 1L && file.exists(checklist_path)) {
    length(.bc_read_checklist_names(checklist_path))
  } else {
    length(unique(trimws(as.character(checklist_path)[!is.na(checklist_path)])))
  }
  .write_checklist_provenance_json(
    json_path = file.path(dir_asm, "TABLE_barcoding_checklist_provenance.json"),
    checklist_path = checklist_path,
    n_checklist_names = n_chk_names
  )

  df_res <- .bc_dropped_or_flagged(kept, checklist_path = checklist_path, on_missing = on_missing)
  kept <- df_res$dedup
  discarded <- kept[is.na(kept$species), , drop = FALSE]
  discarded_tab <- .bc_discarded_names(kept)
  utils::write.csv(discarded_tab, file.path(dir_asm, "TABLE_barcoding_discarded_names.csv"), row.names = FALSE)
  utils::write.csv(df_res$report, file.path(dir_asm, "TABLE_barcoding_dropped_or_flagged.csv"), row.names = FALSE)
  if (identical(on_missing, "drop")) {
    log_message("Accessions dropped because their name is not in the checklist: ", nrow(discarded),
                " in ", length(unique(discarded$genbank_name)), " names.")
  } else {
    log_message("Accessions flagged because their name is not in the checklist (retained under on_missing = \"flag\"): ",
                nrow(discarded), " in ", length(unique(discarded$genbank_name)), " names.")
  }

  # 6. Registry, FASTA files and per-locus summary
  registry <- .bc_build_registry(df_res$retained)
  sequences <- vapply(registry$sid, function(s) rawToChar(selected@sqs[[s]]@sq), character(1))
  names(sequences) <- registry$sid
  # Own data: records of own_dir join their loci before the cut of long records
  if (!is.null(own_dir)) {
    own <- .bc_own_records(own_dir, checklist_path, loci = unique(registry$locus))
    utils::write.csv(own$left_out, file.path(dir_asm, "TABLE_barcoding_own_left_out.csv"), row.names = FALSE)
    log_message("Own records from ", own_dir, ": ", nrow(own$registry), " added; ", nrow(own$left_out),
                " left out (TABLE_barcoding_own_left_out.csv).")
    registry$source <- "phylotaR"
    registry <- rbind(registry, own$registry)
    registry <- registry[order(registry$locus, registry$species, registry$sid), , drop = FALSE]
    rownames(registry) <- NULL
    sequences <- c(sequences, own$sequences)[registry$sid]
  }
  # Records over 2000 bases cut to the extent of the shorter records of their locus
  cut <- .bc_cut_long_records(registry, sequences)
  utils::write.csv(cut$table, file.path(dir_asm, "TABLE_barcoding_long_records_cut.csv"), row.names = FALSE)
  log_message("Records over 2000 bases: ", sum(cut$table$action == "cut"), " cut to the extent of their locus, ",
              sum(cut$table$action == "no_overlap"), " left out.")
  registry <- cut$registry
  sequences <- cut$sequences
  # Extra records from GenBank plastomes; NULL adds none
  extra <- .bc_add_extra_records(registry, sequences, extra_records_dir)
  if (!is.null(extra_records_dir)) {
    log_message("Extra records from ", extra_records_dir, ": ", nrow(extra$registry) - nrow(registry), ".")
  }
  registry <- extra$registry
  sequences <- extra$sequences
  utils::write.csv(registry, file.path(dir_asm, "TABLE_barcoding_accession_registry.csv"), row.names = FALSE)
  .bc_write_locus_fastas(registry, sequences, dir_asm)

  summary_tab <- .bc_locus_summary(registry)
  utils::write.csv(summary_tab, file.path(dir_asm, "TABLE_barcoding_replication_summary_assembly.csv"), row.names = FALSE)
  log_message("Registry: ", nrow(registry), " accessions of ", length(unique(registry$species)), " species in ",
              length(unique(registry$locus)), " loci.")
  step_done <- TRUE

  invisible(list(
    registry = registry,
    summary = summary_tab,
    marker_map = marker_map,
    comparison = comparison,
    funnel = funnel,
    counts = list(clusters_selected = length(selected@cids), memberships = nrow(records),
                  sids = length(unique(records$sid)), redundant_removed = nrow(dd$removed),
                  manual = counts_manual, discarded_accessions = nrow(discarded))
  ))
}

#' The email of step 1, composed and sent; a failure to send is reported, never raised
#' @noRd
.bc_notify_step <- function(ok, analysis, started, outputs, error_message, to, credentials,
                            send_fn = send_run_notification) {
  note <- .compose_run_notification(analysis = analysis, status = if (isTRUE(ok)) "finished" else "failed",
                                    started = started, outputs = outputs,
                                    error_message = if (isTRUE(ok)) NULL else trimws(error_message))
  tryCatch(send_fn(note$subject, note$body, to = to, credentials = credentials),
           error = function(e) message("The email of step 1 was not sent: ", conditionMessage(e)))
  invisible(NULL)
}
