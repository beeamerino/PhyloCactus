# Decisions E1 and E2 of BMM (15-10, Phase 12): one visual standard for every figure. E1, every
# colour of the package comes from one palette module, by role, validated with the palette validator
# of the dataviz method (categorical order, a diverging outcome scale blue, grey and red, one blue
# sequential ramp, node support with filled symbols for strong support, the IUCN colours kept;
# neutral greys for lines, text and backgrounds). E2, one theme. Written before the code.

.es_tree <- function(...) {
  f <- testthat::test_path("..", "..", ...)
  skip_if(!file.exists(f), paste(file.path(...), "is not in this tree"))
  f
}

.es_r_files <- function() {
  d <- .es_tree("R")
  list.files(d, pattern = "\\.R$", full.names = TRUE)
}

.es_scripts <- function() {
  d <- system.file("scripts", package = "PhyloCactus")
  skip_if(!nzchar(d), "scripts not installed")
  list.files(d, pattern = "^tutorial-.*\\.R$", full.names = TRUE)
}

.es_vignettes <- function() {
  d <- .es_tree("vignettes")
  list.files(d, pattern = "\\.Rmd$", full.names = TRUE)
}

# Lines of R code only: roxygen and comments dropped
.es_code_lines <- function(f) {
  x <- readLines(f, warn = FALSE)
  x[!grepl("^\\s*#", x)]
}

test_that("the palette gives the colours of E1 by role, in their fixed order", {
  pc <- PhyloCactus::phylocactus_colours
  expect_identical(unname(pc("categorical")),
                   c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"))
  expect_identical(pc("outcome"), c("species correct" = "#1c5cab", "genus correct" = "#86b6ef", "abstention" = "#a8a79f",
                                    "wrong species" = "#ee8a85", "wrong genus" = "#b2182b"))
  expect_identical(pc("state"), c("1" = "#1c5cab", "2" = "#86b6ef", "3" = "#a8a79f"))
  # Magnitudes in greys, light to dark, from the neutral fill to the text grey (amendment of BMM, 15-10:
  # colour only for categories; everything else in grey)
  # The greys of the phylogeny figures of Tutorial 3 before 15-10 are the reference (BMM, 15-10: "toda la parte
  # del vignette de visualizacion de la filogenia estaba bien en colores"): grey95 to grey25 for magnitudes
  expect_identical(unname(pc("sequential")), c("#F2F2F2", "#D9D9D9", "#BFBFBF", "#999999", "#7F7F7F", "#595959", "#404040"))
  # Node support exactly as Tutorial 3 drew it (white, grey, black, steelblue)
  expect_identical(pc("support"), c(">= 90" = "#FFFFFF", "70-89" = "#BEBEBE", "< 70" = "#000000", "Constrained" = "#4682B4"))
  # Lines, text and backgrounds of the figures take the neutral greys of the palette, not R colour names;
  # marks of a single series take the mark grey (amendment of E1 by BMM, 15-10: "gris como relleno, no azul")
  # Tutorial 3: text grey20, HPD bars gray60, strips grey90, absence grey95, bars and points grey35
  expect_identical(pc("neutral"), c(text = "#333333", line = "#999999", rule = "#E5E5E5", fill = "#F2F2F2",
                                    mark = "#595959"))
  iucn <- pc("iucn")
  expect_identical(names(iucn), c("EX", "EW", "CR", "EN", "VU", "NT", "LC", "DD", "NE"))
  expect_identical(unname(iucn[c("CR", "EN", "VU", "LC")]), c("#D81E05", "#FC7F3F", "#F9E814", "#60C659"))
  expect_identical(pc("trees"),
                   c(FocalTree = "#1B7837", Amaral = "#8A9A12", Zuntini = "#C2185B",
                     deVos = "#48B058", Thompson = "#0E7C86", Carruthers = "#6A1B9A"))
  expect_error(pc("rainbow"))
})

test_that("the state colours of the report and of the plotting functions are the outcome scale (E1)", {
  expect_identical(PhyloCactus:::.bc_state_colours(), PhyloCactus::phylocactus_colours("state"))
  a <- data.frame(query = "q", locus = c("matK", "rbcL"), compartment = "plastid", state = c(1L, 2L),
                  predicted_species = c("Opuntia_a", NA), predicted_genus = "Opuntia", genus_confidence = c(90, 80),
                  species_confidence = c(80, 50), reason = c(NA, "genus_only_locus"), stringsAsFactors = FALSE)
  p <- PhyloCactus::plot_barcoding_identification_summary(list(x = a))
  sc <- Filter(function(s) "fill" %in% s$aesthetics, p$scales$scales)
  expect_length(sc, 1L)
  expect_identical(unname(sc[[1]]$palette(4))[1:3], unname(PhyloCactus::phylocactus_colours("state")))
  expect_identical(unname(sc[[1]]$palette(4))[4], "#FFFFFF")
})

test_that("presence and absence: grey25 against grey95 as in Tutorial 3, in every panel (E1, amendment of 15-10)", {
  n <- PhyloCactus::phylocactus_colours("neutral")
  s <- data.frame(genus = "Opuntia", species = c("Opuntia_a", "Opuntia_b"), locus = "matK", sequences = c(2L, 0L),
                  stringsAsFactors = FALSE)
  p <- PhyloCactus:::.bc_report_sampling_plot(s, "Opuntia_a")
  sc <- Filter(function(x) "fill" %in% x$aesthetics, p$scales$scales)[[1]]
  present <- PhyloCactus::phylocactus_colours("sequential")[["700"]]
  expect_identical(unname(sc$palette(2)[c("TRUE", "FALSE")]), unname(c(present, n[["fill"]])))
  t <- data.frame(path = "crop", core_trimmed = 0, genus_core_trimmed = 0, stringsAsFactors = FALSE)
  q <- PhyloCactus:::.bc_report_route_plot("plastome", t)
  sq <- Filter(function(x) "fill" %in% x$aesthetics, q$scales$scales)[[1]]
  expect_identical(unname(sq$palette(2)[c("run", "not run")]), unname(c(present, n[["fill"]])))
})

test_that("composite figures carry panel tags from one place, so their style changes in one line", {
  # A, B by default; options(phylocactus.tag_suffix = ")") gives A), B) in every composite figure
  a <- PhyloCactus::phylocactus_panel_tags()
  expect_identical(a$tag_levels, "A")
  expect_identical(a$tag_suffix, "")
  withr::local_options(phylocactus.tag_suffix = ")")
  expect_identical(PhyloCactus::phylocactus_panel_tags()$tag_suffix, ")")
  expect_identical(PhyloCactus:::.phylocactus_tag_labels(3), c("A)", "B)", "C)"))
})

test_that("every composite figure of R/ and of the scripts takes its tags from phylocactus_panel_tags()", {
  composite <- c("wrap_plots", "plot_grid")
  tagged <- c("phylocactus_panel_tags", ".phylocactus_tag_labels")
  units <- function(f) {
    ex <- as.list(parse(f, keep.source = FALSE))
    # In R/, a unit is a function definition; in a script, a top-level expression
    unlist(lapply(ex, function(e) if (is.call(e) && identical(e[[1]], as.name("<-")) && is.call(e[[3]]) &&
                                       identical(e[[3]][[1]], as.name("function"))) list(e[[3]]) else list(e)),
           recursive = FALSE)
  }
  for (f in c(setdiff(.es_r_files(), .es_r_files()[basename(.es_r_files()) == "palette.R"]), .es_scripts())) {
    for (u in units(f)) {
      nm <- all.names(u)
      if (any(composite %in% nm)) expect_true(any(tagged %in% nm), info = paste(basename(f), paste(deparse(u)[1], collapse = "")))
    }
    expect_false(any(grepl("tag_levels\\s*=", .es_code_lines(f))), info = paste(basename(f), "tag_levels written by hand"))
  }
})

test_that("no colour literal outside the palette module (E1)", {
  hex <- "#[0-9A-Fa-f]{6}\\b"
  for (f in setdiff(.es_r_files(), .es_r_files()[basename(.es_r_files()) == "palette.R"])) {
    x <- .es_code_lines(f)
    # The CSS of the HTML report is not a figure
    if (basename(f) == "barcoding_report.R") x <- x[!grepl("(background|color|border[a-z-]*):|solid #", x)]
    expect_false(any(grepl(hex, x)), info = basename(f))
  }
  for (f in c(.es_scripts(), .es_vignettes())) expect_false(any(grepl(hex, readLines(f, warn = FALSE))), info = basename(f))
})

test_that("no colour scale or named colour outside the palette (E1)", {
  bad_scale <- "scale_(fill|colou?r)_(viridis|brewer|distiller|grey|gray|fermenter|hue)"
  # A colour given by its R name (grey35, steelblue): every name of grDevices::colors() but white and black
  named_cols <- setdiff(grDevices::colors(), c("white", "black"))
  colour_args <- function(x) {
    m <- regmatches(x, gregexpr("\\b(fill|colou?r)\\s*=\\s*\"[A-Za-z0-9]+\"", x))
    v <- sub("^.*\"([A-Za-z0-9]+)\"$", "\\1", unlist(m))
    v[v %in% named_cols]
  }
  files <- c(setdiff(.es_r_files(), .es_r_files()[basename(.es_r_files()) == "palette.R"]), .es_scripts(), .es_vignettes())
  for (f in files) {
    x <- .es_code_lines(f)
    expect_false(any(grepl(bad_scale, x)), info = paste(basename(f), "colour scale"))
    expect_identical(colour_args(x), character(0), info = basename(f))
  }
})

test_that("a single series is drawn in the mark grey, never in a categorical colour (E1, amendment of 15-10)", {
  # A categorical colour tells categories apart; given as the constant fill or colour of a geom it
  # names no category. Single bars, histograms, segments, points and HPD bars take neutral grey.
  constant <- "\\b(fill|colou?r)\\s*=\\s*phylocactus_colours\\(\"categorical\"\\)"
  for (f in c(.es_r_files(), .es_scripts(), .es_vignettes())) {
    expect_false(any(grepl(constant, .es_code_lines(f))), info = basename(f))
  }
})

test_that("one theme: theme_phylocactus() in the package (E2)", {
  # The theme of BMM written in the script of Tutorial 3 before 15-10, moved into the package as it was
  # (T1 to T3 of BMM, 15-10): theme_minimal at base size 12, a light grey panel with a white grid, italic
  # axis titles; its colours come from the theme role of the palette
  expect_identical(PhyloCactus::phylocactus_colours("theme"),
                   c(panel = "#F5F5F5", grid = "#FFFFFF", ticks = "#B3B3B3", axis_title = "#333333", axis_text = "#4D4D4D",
                     title = "#262626", subtitle = "#666666", strip = "#E5E5E5"))
  th <- PhyloCactus::theme_phylocactus()
  expect_s3_class(th, "theme")
  expect_identical(th$text$size, 12)
  expect_identical(th$panel.background$fill, "#F5F5F5")
  expect_identical(th$panel.grid.major$colour, "#FFFFFF")
  expect_identical(th$panel.grid.major$linewidth, 0.6)
  expect_identical(th$panel.grid.minor$linewidth, 0.3)
  expect_identical(th$axis.title$face, "italic")
  expect_identical(th$axis.title$colour, "#333333")
  expect_identical(th$axis.text$colour, "#4D4D4D")
  expect_identical(th$strip.background$fill, "#E5E5E5")
  expect_identical(th$strip.text$face, "bold")
})
