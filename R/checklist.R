# ============================================================
# The checklist of Caryophyllales.org, read from a local path
# ============================================================

# md5 and export date of CactaceaeFullList_2026_07_01_Beatriz_Merino.xlsx, the checklist read by the reference run
# (inst/extdata of 0.5.2 and PROVENANCE.csv of the run of 13 to 15-10-2026)
.phylocactus_checklist_md5 <- "0ab7855cef6fe7db0e0105646d5fee08"
.phylocactus_checklist_export_date <- "2026-07-01"

#' Path to the checklist of Cactaceae (Korotkova et al. 2021)
#'
#' Returns the path of the local copy of the taxonomic checklist of Caryophyllales.org
#' that the modules read to reconcile species names. The checklist is not distributed with the package:
#' its use for this work is permitted, its redistribution is not. A user requests it from the team of
#' Caryophyllales.org (<https://caryophyllales.org>), who send it as an Excel workbook with one sheet
#' per family (`Cactaceae`, `Anacampserotaceae`) and their `Facts_` sheets, and names it in
#' `~/.Renviron` (opened with `usethis::edit_r_environ()`):
#'
#' `PHYLOCACTUS_CHECKLIST="/path/to/CactaceaeFullList_2026_07_01_Beatriz_Merino.xlsx"`
#'
#' The path is taken, in this order, from `path` and from the environment variable
#' `PHYLOCACTUS_CHECKLIST`. The function reports the md5 of the file and warns when it differs from
#' that of the checklist read by the reference run of the tutorials (version of 2026-07-01, md5
#' `0ab7855cef6fe7db0e0105646d5fee08`): Caryophyllales.org updates the checklist, so a copy obtained
#' later gives other counts than the tutorials.
#'
#' @param path Character or `NULL`. Path to the checklist. `NULL` (the default) reads
#'   `PHYLOCACTUS_CHECKLIST`.
#' @return The path to the checklist, as given.
#' @references
#' Korotkova, N., Aquino, D., Arias, S., Eggli, U., Franck, A., Gómez-Hinostrosa, C., Guerrero, P. C., Hernández, H. M.,
#' Kohlbecker, A., Köhler, M., Luther, K., Majure, L. C., Müller, A., Metzing, D., Nyffeler, R., Sánchez, D., Schlumpberger, B. O.,
#' & Berendsohn, W. G. (2021). Cactaceae at Caryophyllales.org – a dynamic online species-level taxonomic backbone for the family.
#' *Willdenowia*, 51(2), 251-270. \doi{10.3372/wi.51.51208}
#' @examples
#' \dontrun{
#' checklist <- phylocactus_checklist()
#' readxl::excel_sheets(checklist)
#' }
#' @export
phylocactus_checklist <- function(path = NULL) {
  if (is.null(path) || !nzchar(path)) path <- Sys.getenv("PHYLOCACTUS_CHECKLIST")
  if (!nzchar(path)) {
    stop("The checklist of Cactaceae is not distributed with PhyloCactus. Request it from the team of Caryophyllales.org ",
         "(Korotkova et al. 2021, Willdenowia 51(2): 251-270, doi:10.3372/wi.51.51208) and set its path in ",
         "~/.Renviron as PHYLOCACTUS_CHECKLIST=\"/path/to/checklist.xlsx\", or pass it as `path`.",
         call. = FALSE)
  }
  if (!file.exists(path)) stop("The checklist does not exist: ", path, call. = FALSE)
  md5 <- unname(tools::md5sum(path))
  message("Checklist: ", basename(path), " (md5 ", md5, ")")
  if (!identical(md5, .phylocactus_checklist_md5)) {
    warning("The checklist ", basename(path), " (md5 ", md5, ") is not the one read by the reference run ",
            "(CactaceaeFullList_2026_07_01_Beatriz_Merino.xlsx, md5 ", .phylocactus_checklist_md5, "); ",
            "species counts will differ from those of the tutorials.", call. = FALSE)
  }
  path
}

#' Parse YYYY-MM-DD export date from checklist md5 or filename
#' @noRd
.checklist_export_date_from_file <- function(checklist_path, checklist_md5) {
  if (!is.na(checklist_md5) && identical(checklist_md5, .phylocactus_checklist_md5)) {
    return(.phylocactus_checklist_export_date)
  }
  if (is.null(checklist_path) || length(checklist_path) != 1L || is.na(checklist_path) || !nzchar(checklist_path)) {
    return(NA_character_)
  }
  bn <- basename(checklist_path)
  m <- regexec("([0-9]{4})[-_]([0-9]{2})[-_]([0-9]{2})", bn)
  hit <- regmatches(bn, m)[[1]]
  if (length(hit) == 4L) {
    cand <- sprintf("%s-%s-%s", hit[2], hit[3], hit[4])
    dt <- suppressWarnings(as.Date(cand, format = "%Y-%m-%d"))
    if (!is.na(dt) && identical(format(dt, "%Y-%m-%d"), cand)) return(cand)
  }
  NA_character_
}

#' Build deterministic checklist provenance metadata record
#' @noRd
.checklist_provenance_record <- function(checklist_path, n_checklist_names, run_timestamp = Sys.time()) {
  if (is.null(checklist_path) || (length(checklist_path) == 1L && is.na(checklist_path))) {
    checklist_file <- NA_character_
    checklist_md5 <- NA_character_
    checklist_export_date <- NA_character_
    n_names <- 0L
  } else if (length(checklist_path) == 1L && nzchar(checklist_path) && file.exists(checklist_path)) {
    checklist_file <- basename(checklist_path)
    checklist_md5 <- unname(tools::md5sum(checklist_path))
    checklist_export_date <- .checklist_export_date_from_file(checklist_path, checklist_md5)
    n_names <- as.integer(n_checklist_names)
  } else {
    checklist_file <- NA_character_
    checklist_md5 <- NA_character_
    checklist_export_date <- NA_character_
    n_names <- as.integer(n_checklist_names)
  }
  pkg_ver <- tryCatch(as.character(utils::packageVersion("PhyloCactus")), error = function(e) NA_character_)
  ts_iso <- format(as.POSIXct(run_timestamp), "%Y-%m-%dT%H:%M:%S%z")
  list(
    checklist_file = checklist_file,
    checklist_export_date = checklist_export_date,
    checklist_md5 = checklist_md5,
    n_checklist_names = n_names,
    package_version = pkg_ver,
    run_timestamp = ts_iso
  )
}

#' Format a scalar R value as a JSON literal without external dependencies
#' @noRd
.json_scalar <- function(x) {
  if (is.null(x) || (length(x) == 1L && is.na(x))) return("null")
  if (is.logical(x)) return(if (isTRUE(x)) "true" else "false")
  if (is.integer(x)) return(sprintf("%d", x))
  if (is.numeric(x)) return(format(x, trim = TRUE, scientific = FALSE))
  s <- as.character(x)[1]
  s <- gsub("\\", "\\\\", s, fixed = TRUE)
  s <- gsub("\"", "\\\"", s, fixed = TRUE)
  s <- gsub("\n", "\\n", s, fixed = TRUE)
  s <- gsub("\r", "\\r", s, fixed = TRUE)
  s <- gsub("\t", "\\t", s, fixed = TRUE)
  paste0("\"", s, "\"")
}

#' Write per-run checklist provenance JSON alongside pipeline outputs
#' @noRd
.write_checklist_provenance_json <- function(json_path, checklist_path, n_checklist_names, run_timestamp = Sys.time(), extra_fields = list()) {
  rec <- .checklist_provenance_record(
    checklist_path = checklist_path,
    n_checklist_names = n_checklist_names,
    run_timestamp = run_timestamp
  )
  if (length(extra_fields) > 0L) {
    for (nm in names(extra_fields)) {
      rec[[nm]] <- extra_fields[[nm]]
    }
  }
  keys <- names(rec)
  body <- vapply(seq_along(keys), function(i) {
    comma <- if (i < length(keys)) "," else ""
    sprintf("  %s: %s%s", .json_scalar(keys[i]), .json_scalar(rec[[i]]), comma)
  }, character(1))
  lines <- c("{", body, "}")
  dir.create(dirname(json_path), recursive = TRUE, showWarnings = FALSE)
  writeLines(enc2utf8(lines), con = json_path, useBytes = TRUE)
  invisible(rec)
}

#' Read flat checklist provenance JSON written by .write_checklist_provenance_json() without external dependencies
#' @noRd
.read_checklist_provenance_json <- function(json_path) {
  if (!file.exists(json_path)) return(NULL)
  lines <- tryCatch(readLines(json_path, warn = FALSE, encoding = "UTF-8"), error = function(e) NULL)
  if (is.null(lines)) return(NULL)
  out <- list()
  for (ln in lines) {
    m <- regexec('^\\s*"([^"]+)":\\s*(.+?)\\s*,?\\s*$', ln)
    h <- regmatches(ln, m)[[1]]
    if (length(h) == 3L) {
      key <- h[2]
      val <- h[3]
      if (identical(val, "null")) {
        out[[key]] <- NA_character_
      } else if (identical(val, "true")) {
        out[[key]] <- TRUE
      } else if (identical(val, "false")) {
        out[[key]] <- FALSE
      } else if (grepl('^".*"$', val)) {
        s <- substring(val, 2L, nchar(val) - 1L)
        s <- gsub('\\"', '"', s, fixed = TRUE)
        s <- gsub("\\\\", "\\", s, fixed = TRUE)
        out[[key]] <- s
      } else if (grepl("^-?[0-9]+$", val)) {
        out[[key]] <- as.integer(val)
      } else {
        out[[key]] <- suppressWarnings(as.numeric(val))
      }
    }
  }
  if (length(out) == 0L) NULL else out
}

#' Detect open or provisional taxonomic nomenclature (sp., spp., aff., cf., hybr., hybrid formulas, isolate codes)
#' @noRd
.is_provisional_taxonomic_name <- function(x) {
  open_kw <- c("sp", "spp", "aff", "cf", "nr", "hybr", "hybrid", "indet",
               "unidentified", "uncultured", "environmental", "undetermined",
               "unknown", "ined", "nom", "inval", "nud", "isolate", "strain", "clone")
  vapply(as.character(x), function(nm) {
    if (is.na(nm)) return(TRUE)
    s <- trimws(sub("\\|.*$", "", nm))
    if (!nzchar(s)) return(TRUE)
    toks <- strsplit(s, "[[:space:]_]+")[[1]]
    toks <- toks[nzchar(toks)]
    if (length(toks) < 2L) return(TRUE)
    t_clean <- tolower(sub("\\.+$", "", gsub("^[()\\[\\]]+|[()\\[\\]]+$", "", toks, perl = TRUE)))
    if (any(t_clean %in% open_kw)) return(TRUE)
    if (any(t_clean %in% c("x", "\u00d7")) || any(startsWith(t_clean, "\u00d7"))) return(TRUE)
    if (any(grepl("[0-9]", toks))) return(TRUE)
    if (any(grepl("[A-Z()\\[\\]]", toks[-1L], perl = TRUE))) return(TRUE)
    FALSE
  }, logical(1), USE.NAMES = FALSE)
}

#' Classify unmatched taxonomic names into provisional_name vs not_in_checklist
#' @noRd
.classify_unmatched_taxonomic_name <- function(x) {
  ifelse(.is_provisional_taxonomic_name(x), "provisional_name", "not_in_checklist")
}

#' Canonical empty dropped-or-flagged accession table
#' @noRd
.empty_dropped_or_flagged_df <- function() {
  data.frame(
    accession = character(0),
    original_name = character(0),
    reason = character(0),
    locus = character(0),
    action = character(0),
    selection_criterion = character(0),
    stringsAsFactors = FALSE
  )
}
