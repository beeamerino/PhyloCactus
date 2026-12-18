# Decisions T6-5 of BMM (14-10, Phase 12, proposal of Tutorial 6): two exported functions draw, from the
# tables the identification report already writes (REPORT_<run>_answer.csv, REPORT_<run>_sampling.csv),
# the answer of one identification and the summary of several. Tutorial 6 draws its figures with them,
# so the vignette and the report show the same figure. Written before the code.

.plt_answer <- function(query = "q1") {
  data.frame(query = query,
             locus = c("ITS", "matK", "rbcL", "trnL-trnF"),
             compartment = c("nuclear", "plastid", "plastid", "plastid"),
             state = c(3L, 1L, 2L, 3L),
             predicted_species = c(NA, "Opuntia_alpha", NA, NA),
             predicted_genus = c(NA, "Opuntia", "Opuntia", NA),
             genus_confidence = c(NA, 95, 85, 30),
             species_confidence = c(NA, 80, 75, 20),
             species_threshold = c(60.9, 66.9, 60, 63.7),
             reason = c("no_overlap", NA, "genus_only_locus", "low_confidence"),
             stringsAsFactors = FALSE)
}

.plt_sampling <- function() {
  data.frame(genus = "Opuntia", species = rep(c("Opuntia_alpha", "Opuntia_beta"), each = 2),
             locus = rep(c("matK", "rbcL"), 2), sequences = c(3L, 1L, 0L, 2L), stringsAsFactors = FALSE)
}

test_that("plot_barcoding_identification() draws the answer per locus, and the sampling below it when given", {
  p <- plot_barcoding_identification(.plt_answer())
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork"))
  q <- plot_barcoding_identification(.plt_answer(), sampling = .plt_sampling())
  expect_true(inherits(q, "patchwork"))
})

test_that("plot_barcoding_identification() draws the genus threshold dashed line and per-locus species thresholds omitting rbcL", {
  p <- plot_barcoding_identification(.plt_answer(), threshold = 60)
  g <- if (inherits(p, "patchwork")) p[[1]] else p
  vl <- Filter(function(l) inherits(l$geom, "GeomVline"), g$layers)
  expect_gte(length(vl), 1L)
  xi <- function(l) if (!is.null(l$data$xintercept)) l$data$xintercept else l$aes_params$xintercept
  expect_true(any(vapply(vl, function(l) isTRUE(all.equal(xi(l), 60)), logical(1))))

  segs <- Filter(function(l) {
    inherits(l$geom, "GeomSegment") && !is.null(l$mapping$x) &&
      grepl("species_threshold", paste(deparse(l$mapping$x), collapse = ""), fixed = TRUE)
  }, g$layers)
  expect_length(segs, 1L)
  expect_false("rbcL" %in% segs[[1]]$data$locus)
  expect_setequal(segs[[1]]$data$locus, c("matK", "trnL-trnF", "ITS"))
})

test_that("plot_barcoding_identification() stops with the name of a missing column", {
  a <- .plt_answer()
  a$state <- NULL
  expect_error(plot_barcoding_identification(a), "state")
  s <- .plt_sampling()
  s$sequences <- NULL
  expect_error(plot_barcoding_identification(.plt_answer(), sampling = s), "sequences")
})

test_that("plot_barcoding_identification() reads the CSV files the report writes", {
  tmp <- withr::local_tempdir()
  fa <- file.path(tmp, "REPORT_run1_answer.csv"); fs <- file.path(tmp, "REPORT_run1_sampling.csv")
  utils::write.csv(.plt_answer(), fa, row.names = FALSE)
  utils::write.csv(.plt_sampling(), fs, row.names = FALSE)
  p <- plot_barcoding_identification(fa, sampling = fs)
  expect_true(inherits(p, "patchwork"))
})

test_that("the summary displays the complete locus grid and distinguishes Locus not in query from No answer", {
  b <- .plt_answer("q2")
  b$state <- c(3L, 3L, 3L, 2L); b$predicted_species <- NA; b$predicted_genus <- c(NA, NA, NA, "Cereus")
  b$reason <- c("no_overlap", "low_confidence", "low_confidence", NA)
  p <- plot_barcoding_identification_summary(list(first = .plt_answer(), second = b))
  expect_true(inherits(p, "ggplot"))
  d <- p$data
  expect_true(all(c("example", "locus", "state", "genus_only", "answer") %in% names(d)))
  expect_setequal(unique(as.character(d$example)), c("first", "second"))
  expect_identical(levels(d$locus), c("matK", "rbcL", "trnL-trnF", "ITS"))
  expect_equal(nrow(d), 8L)
  # ITS is no_overlap -> not_in_query, whereas trnL-trnF in first is low_confidence -> state 3 (No answer)
  expect_identical(as.character(d$state[d$example == "first" & d$locus == "ITS"]), "not_in_query")
  expect_identical(as.character(d$state[d$example == "first" & d$locus == "trnL-trnF"]), "3")
})

test_that("the summary over the 8 distributed Tutorial 6 examples yields 60 present tiles and 60 Locus not in query tiles", {
  ex_ids <- c("LT745702.1", "PZ714536.1", "OK340410.1", "OP189074.1",
              "MN517611.1", "MT387452.1", "GCA_024363205.1", "SRR26398994")
  paths <- stats::setNames(
    vapply(ex_ids, function(id) system.file("extdata", paste0("barcoding_example_", id, "_answer.csv"), package = "PhyloCactus"), ""),
    ex_ids
  )
  skip_if(any(!nzchar(paths)), "distributed barcoding example tables not installed")
  p <- plot_barcoding_identification_summary(as.list(paths))
  d <- p$data
  expect_equal(nrow(d), 120L)
  expect_identical(levels(d$locus), c(
    "atpB-rbcL", "matK", "ndhF-rpl32", "psbA-trnH", "psbE-petL", "psbJ-petA",
    "rbcL", "rpL16", "rpl32-trnL", "trnL-trnF", "trnQ-rps16", "trnS-trnG",
    "ITS", "pepC_like", "phyC"
  ))
  expect_equal(sum(d$state == "1"), 3L)
  expect_equal(sum(d$state == "2"), 7L)
  expect_equal(sum(d$state == "3"), 50L)
  expect_equal(sum(d$state == "not_in_query"), 60L)
})

test_that("the summary marks a row named at genus rank only and writes the answer of each example", {
  b <- .plt_answer("q2")
  b$state <- 3L; b$predicted_species <- NA; b$predicted_genus <- NA; b$reason <- "low_confidence"
  p <- plot_barcoding_identification_summary(list(first = .plt_answer(), second = b))
  d <- p$data
  expect_true(d$genus_only[d$example == "first" & d$locus == "rbcL"])
  expect_false(any(d$genus_only[d$locus != "rbcL"]))
  a1 <- unique(d$answer[d$example == "first"]); a2 <- unique(d$answer[d$example == "second"])
  expect_length(a1, 1L); expect_length(a2, 1L)
  expect_match(a1, "Opuntia alpha", fixed = TRUE)
  expect_match(a2, "no answer", fixed = TRUE)
})

test_that("the summary needs a named list of answer tables", {
  expect_error(plot_barcoding_identification_summary(list(.plt_answer())), "named")
  expect_error(plot_barcoding_identification_summary(.plt_answer()), "list")
})

test_that("neither function writes a file", {
  tmp <- withr::local_tempdir()
  withr::local_dir(tmp)
  plot_barcoding_identification(.plt_answer(), sampling = .plt_sampling())
  plot_barcoding_identification_summary(list(first = .plt_answer()))
  expect_length(list.files(tmp, recursive = TRUE, all.files = TRUE, no.. = TRUE), 0L)
})

# Added during the code (15-10), declared in the log: drawn from the real tables of MN517611.1, the
# sampling of Mammillaria (more than 100 species) was unreadable; above max_species, the species not
# named are gathered into one row per genus that counts them.
test_that("above max_species, the species not named are gathered into one row per genus", {
  s <- data.frame(genus = "Opuntia", species = rep(sprintf("Opuntia_sp%02d", 1:30), each = 2),
                  locus = rep(c("matK", "rbcL"), 30), sequences = rep(c(1L, 0L), 30), stringsAsFactors = FALSE)
  s$species[1:2] <- "Opuntia_alpha"
  q <- plot_barcoding_identification(.plt_answer(), sampling = s, max_species = 10)
  d <- q[[2]]$data
  expect_true("Opuntia_alpha" %in% d$species)
  other <- d[grepl("other species", d$species), , drop = FALSE]
  expect_equal(nrow(other), 2L)
  expect_equal(other$sequences[other$locus == "matK"], 29)
  expect_equal(other$sequences[other$locus == "rbcL"], 0)
  # Under max_species nothing is gathered
  q2 <- plot_barcoding_identification(.plt_answer(), sampling = s, max_species = 100)
  expect_false(any(grepl("other species", q2[[2]]$data$species)))
})
