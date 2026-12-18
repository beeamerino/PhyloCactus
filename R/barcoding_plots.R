# ------------------------------------------------------------------------------
# Module 14, molecular identification (11_barcoding/), figures of an identification drawn from the tables of
# its report. PhyloCactus 0.5.0.
#
# The report of an identification (report_barcoding_identification()) writes its answer per locus and
# the sampling of the named genera as CSV files. These functions draw the same figures from those
# tables, so that a figure can be drawn again without the library, as Tutorial 6 does with the tables
# distributed in extdata.
# ------------------------------------------------------------------------------

#' A table given as a data frame or as the path of a CSV file, with the columns a figure needs
#' @noRd
.bc_plot_table <- function(x, need, what) {
  if (is.character(x) && length(x) == 1L) {
    if (!file.exists(x)) stop("Not found: ", x, ".", call. = FALSE)
    x <- utils::read.csv(x, stringsAsFactors = FALSE)
  }
  if (!is.data.frame(x)) stop("The ", what, " must be a data frame or the path of a CSV file.", call. = FALSE)
  miss <- setdiff(need, names(x))
  if (length(miss)) stop("The ", what, " lacks the column", if (length(miss) > 1L) "s", " ", paste(miss, collapse = ", "), ".",
                         call. = FALSE)
  x
}

#' The rows of loci found in the query (the others have no region to show)
#' @noRd
.bc_plot_found <- function(t) {
  if (!"reason" %in% names(t)) return(t)
  t[!t$reason %in% c("no_overlap", "assembly_failed", "single_species_library"), , drop = FALSE]
}

#' Draw the answer of an identification
#'
#' Draws, from the tables the identification report writes, the locus-by-locus identification profile:
#' canonical plastid-then-nuclear locus order (`12` plastid loci alphabetical followed by `3` nuclear
#' loci alphabetical, separated by a dotted compartment rule), `IdTaxa` confidence at genus rank
#' (open circle) and species rank (filled circle) coloured by state (`1` Species, `2` Genus,
#' `3` No answer), the genus threshold as a dashed vertical line, per-locus species threshold ticks
#' (omitted on genus-only *rbcL* with an italic *genus rank only* annotation), and italic status
#' annotations (*short overlap*, *no overlap*, *low confidence*). When the sampling table is given,
#' the sampling of the named genera in the library (sequences per species and locus) is drawn below.
#'
#' @param answer Data frame or path. `REPORT_<run_name>_answer.csv`, or a table with its columns
#'   `query`, `locus`, `compartment`, `state`, `predicted_species`, `predicted_genus`,
#'   `genus_confidence` and `species_confidence` (plus optional `species_threshold` and `reason`).
#' @param sampling Data frame, path or `NULL`. `REPORT_<run_name>_sampling.csv`, or a table with its
#'   columns `genus`, `species`, `locus` and `sequences`; restricted to the genera named in `answer`.
#' @param threshold Numeric. The `IdTaxa` genus confidence threshold drawn as a dashed vertical line.
#'   Defaults to `60`.
#' @param max_species Integer. Above this number of species in the sampling, the species not named
#'   are gathered into one row per genus, whose cells count the species with sequences at each locus.
#'   Defaults to `40L`.
#' @return A `ggplot` object, or a `patchwork` object with the sampling below when `sampling` is
#'   given. Nothing is written.
#' @seealso [plot_barcoding_identification_summary()], [report_barcoding_identification()].
#' @examples
#' \dontrun{
#' plot_barcoding_identification("11_barcoding/10_identify/REPORT_MN517611.1_answer.csv",
#'                               sampling = "11_barcoding/10_identify/REPORT_MN517611.1_sampling.csv")
#' }
#' @export
plot_barcoding_identification <- function(answer, sampling = NULL, threshold = 60, max_species = 40L) {
  a <- .bc_plot_table(answer, c("query", "locus", "compartment", "state", "predicted_species", "predicted_genus",
                                "genus_confidence", "species_confidence"), "answer table")
  a$state <- suppressWarnings(as.integer(a$state))
  f <- .bc_plot_found(a)
  p <- .bc_report_answer_plot(a, threshold)
  if (is.null(sampling)) return(p)
  s <- .bc_plot_table(sampling, c("genus", "species", "locus", "sequences"), "sampling table")
  named_genera <- unique(stats::na.omit(f$predicted_genus[f$state %in% 1:2]))
  named_species <- unique(stats::na.omit(f$predicted_species[f$state %in% 1L]))
  if (length(named_genera) && any(s$genus %in% named_genera)) s <- s[s$genus %in% named_genera, , drop = FALSE]
  s <- .bc_plot_gather_sampling(s, named_species, max_species)
  n_rows <- length(unique(s$species))
  patchwork::wrap_plots(p, .bc_report_sampling_plot(s, named_species), ncol = 1, heights = c(1.15, max(0.55, n_rows / 18))) +
    phylocactus_panel_tags()
}

#' Sampling of many species: the species not named gathered into one row per genus
#' @noRd
.bc_plot_gather_sampling <- function(s, named_species, max_species) {
  s$sequences <- suppressWarnings(as.integer(s$sequences))
  if (length(unique(s$species)) <= max_species) return(s)
  keep <- s[s$species %in% named_species, , drop = FALSE]
  rest <- s[!s$species %in% named_species, , drop = FALSE]
  if (!nrow(rest)) return(keep)
  g <- do.call(rbind, lapply(split(rest, list(rest$genus, rest$locus), drop = TRUE), function(x) {
    n <- length(unique(x$species))
    data.frame(genus = x$genus[1], species = paste0(x$genus[1], ": ", n, " other species"), locus = x$locus[1],
               sequences = length(unique(x$species[x$sequences > 0])), stringsAsFactors = FALSE)
  }))
  rbind(keep[, names(g)], g)
}

#' The answer of one identification over its loci: one species, one genus, a conflict or none
#'
#' A conflict when the loci name more than one species, or more than one genus counting the genus of a
#' species named; one species only when it is the only species named and its genus the only genus named;
#' one genus when no species is named and one genus is. Shared by the summary plot and the sample sheet
#' (0.5.6, P2-03 and P2-11: both returned the species as soon as one was named, before looking at the
#' genera, or at the other species).
#' @return A list with `kind` (`"species"`, `"genus"`, `"conflict"` or `"none"`), `species` and `genus`.
#' @noRd
.bc_answer_over_loci <- function(f) {
  sp <- unique(stats::na.omit(f$predicted_species[f$state %in% 1L]))
  ge <- unique(c(stats::na.omit(f$predicted_genus[f$state %in% 1:2]), if (length(sp)) .bc_genus(sp)))
  kind <- if (length(sp) > 1L || length(ge) > 1L) "conflict" else
    if (length(sp) == 1L) "species" else if (length(ge) == 1L) "genus" else "none"
  list(kind = kind, species = sp, genus = ge)
}

#' The answer of one identification in words: one species, one genus, a conflict or no answer
#' @noRd
.bc_plot_answer_words <- function(f) {
  a <- .bc_answer_over_loci(f)
  switch(a$kind,
         species = paste0(gsub("_", " ", a$species), " (species)"),
         genus = paste0(a$genus, " (genus)"),
         conflict = "conflict",
         "no answer")
}

#' Draw the answers of several identifications side by side
#'
#' Displays one row per identification across the complete canonical locus grid (`12` plastid loci
#' alphabetical followed by `3` nuclear loci alphabetical, separated by a dotted compartment rule),
#' distinguishing present loci (`Species`, `Genus`, `No answer`) from `Locus not in query` (bordered
#' white tile when a locus had no overlap in the query or is absent from the query table). A cross
#' marks a locus named at genus rank only by rule (reason `genus_only_locus`, argument
#' `genus_only_loci` of [identify_barcoding_query()]). The summary reading of each identification
#' (one species, one genus, a conflict or no answer) is written next to its name. When a locus was
#' found in more than one region of a query, the cell shows its most informative row.
#'
#' @param answers Named list. Each element is the answer table of one identification
#'   (`REPORT_<run_name>_answer.csv` or its path, as in [plot_barcoding_identification()]); the names
#'   label the rows.
#' @return A `ggplot` object; its data hold one row per identification and locus in the grid, with the
#'   columns `example`, `locus`, `state` (`"1"`, `"2"`, `"3"` or `"not_in_query"`), `genus_only` and
#'   `answer`. Nothing is written.
#' @seealso [plot_barcoding_identification()].
#' @examples
#' \dontrun{
#' plot_barcoding_identification_summary(list(
#'   "MN517611.1" = "11_barcoding/10_identify/REPORT_MN517611.1_answer.csv",
#'   "LT745702.1" = "11_barcoding/10_identify/REPORT_LT745702.1_answer.csv"))
#' }
#' @export
plot_barcoding_identification_summary <- function(answers) {
  if (!is.list(answers) || is.data.frame(answers)) stop("answers must be a named list of answer tables.", call. = FALSE)
  if (is.null(names(answers)) || any(!nzchar(names(answers)))) {
    stop("answers must be a named list: the names label the rows.", call. = FALSE)
  }
  parsed <- lapply(names(answers), function(n) {
    a <- .bc_plot_table(answers[[n]], c("locus", "state", "predicted_species", "predicted_genus", "species_confidence"),
                        paste0("answer table '", n, "'"))
    a$state <- suppressWarnings(as.integer(a$state))
    if (!"reason" %in% names(a)) a$reason <- NA_character_
    f <- .bc_plot_found(a)
    if (nrow(f) > 0L) {
      conf <- ifelse(is.na(f$species_confidence), -1, f$species_confidence)
      f <- f[order(f$locus, f$state, -conf, method = "radix"), , drop = FALSE]
      f <- f[!duplicated(f$locus), , drop = FALSE]
    }
    list(name = n, all = a, found = f, answer = .bc_plot_answer_words(f))
  })
  total_found <- sum(vapply(parsed, function(x) nrow(x$found), integer(1)))
  if (total_found == 0L) stop("No locus was found in any of the identifications.", call. = FALSE)

  raw_loci <- unique(unlist(lapply(parsed, function(x) as.character(x$all$locus))))
  use_full_15 <- length(raw_loci) >= 10L && all(raw_loci %in% .bc_canonical_loci())
  grid_loci <- .bc_order_loci(if (use_full_15) union(.bc_canonical_loci(), raw_loci) else raw_loci)

  rows <- lapply(parsed, function(item) {
    f <- item$found
    idx <- match(grid_loci, f$locus)
    present <- !is.na(idx)
    st <- ifelse(present, as.character(f$state[idx]), "not_in_query")
    go <- ifelse(present, f$reason[idx] %in% "genus_only_locus", FALSE)
    data.frame(
      example = item$name,
      locus = grid_loci,
      state = st,
      genus_only = go,
      answer = item$answer,
      stringsAsFactors = FALSE
    )
  })
  d <- do.call(rbind, rows)
  rownames(d) <- NULL

  d$example <- factor(d$example, levels = rev(names(answers)))
  d$locus <- factor(d$locus, levels = grid_loci)
  d$state <- factor(d$state, levels = c("1", "2", "3", "not_in_query"))

  lab <- unique(d[, c("example", "answer")])
  ylab <- stats::setNames(paste0(lab$example, ": ", lab$answer), as.character(lab$example))

  tile_cols <- c(.bc_state_colours(), "not_in_query" = phylocactus_colours("support")[[">= 90"]])
  border_col <- phylocactus_colours("sequential")[["200"]]
  divider_col <- phylocactus_colours("neutral")[["text"]]
  n_nuc <- sum(grid_loci %in% .bc_nuclear_loci())
  n_pl <- length(grid_loci) - n_nuc

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$locus, y = .data$example)) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$state), colour = border_col,
                       linewidth = 0.35, width = 0.93, height = 0.88) +
    ggplot2::geom_point(data = d[d$genus_only, , drop = FALSE], shape = 4, size = 3,
                        colour = divider_col)
  if (n_pl > 0L && n_nuc > 0L) {
    p <- p + ggplot2::geom_vline(xintercept = n_pl + 0.5, colour = divider_col,
                                 linewidth = 0.45, linetype = "dotted")
  }
  p +
    ggplot2::scale_fill_manual(
      values = tile_cols,
      name = NULL,
      drop = FALSE,
      labels = c("1" = "Species", "2" = "Genus", "3" = "No answer", "not_in_query" = "Locus not in query")
    ) +
    ggplot2::scale_x_discrete(labels = .bc_format_locus_expr(grid_loci), drop = FALSE) +
    ggplot2::scale_y_discrete(labels = ylab) +
    ggplot2::labs(x = NULL, y = NULL, caption = "Cross: locus named at genus rank only (genus_only_locus).") +
    theme_phylocactus(base_size = 10) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      panel.grid = ggplot2::element_blank(),
      legend.position = "bottom"
    )
}
