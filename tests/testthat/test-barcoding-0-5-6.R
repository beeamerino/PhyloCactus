# 0.5.6, findings P2-02, P2-03, P2-04 and P2-11 of the audit of 2026-12-04.

test_that("a row moved to genus rank by a rule lists the species of the genus in the library (P2-02)", {
  lib <- data.frame(locus = c(rep("matK", 6), "ITS"),
                    species = c("Pseudorhipsalis_amazonica", "Pseudorhipsalis_ramulosa", "Pseudorhipsalis_alata",
                                "Pseudorhipsalis_alata", "Rhipsalis_baccifera", "Lepismium_cruciforme",
                                "Pseudorhipsalis_acuminata"),
                    stringsAsFactors = FALSE)
  tab <- data.frame(locus = c("matK", "matK", "matK"), state = c(2L, 2L, 1L),
                    reason = c("below_species_threshold", NA, NA),
                    predicted_genus = c("Pseudorhipsalis", "Rhipsalis", "Lepismium"),
                    candidates = c("Pseudorhipsalis_amazonica", "Rhipsalis_baccifera", "Lepismium_cruciforme"),
                    stringsAsFactors = FALSE)
  out <- PhyloCactus:::.bc_genus_candidates(tab, lib)
  # The species of the genus among the matK records only (not the ITS one), each once, sorted
  expect_equal(out$candidates[1], "Pseudorhipsalis_alata|Pseudorhipsalis_amazonica|Pseudorhipsalis_ramulosa")
  # A row IdTaxa itself named at genus rank, and a row of state 1, are left as they are
  expect_equal(out$candidates[2:3], tab$candidates[2:3])
  tab$reason[1] <- "genus_only_locus"
  expect_equal(PhyloCactus:::.bc_genus_candidates(tab, lib)$candidates[1],
               "Pseudorhipsalis_alata|Pseudorhipsalis_amazonica|Pseudorhipsalis_ramulosa")
})

.ans <- function(state, species, genus) {
  data.frame(state = state, predicted_species = species, predicted_genus = genus, stringsAsFactors = FALSE)
}

test_that("one species and another genus named by another locus is a conflict (P2-03)", {
  words <- PhyloCactus:::.bc_plot_answer_words
  # The probe of P2: matK Echinopsis chiloensis at species rank, ITS Eriosyce at genus rank
  expect_equal(words(.ans(c(1L, 2L), c("Echinopsis_chiloensis", NA), c("Echinopsis", "Eriosyce"))), "conflict")
  expect_equal(words(.ans(c(1L, 1L), c("Echinopsis_chiloensis", "Echinopsis_aurea"), c("Echinopsis", "Echinopsis"))), "conflict")
  # One species, and its own genus named by another locus
  expect_equal(words(.ans(c(1L, 2L, 3L), c("Echinopsis_chiloensis", NA, NA), c("Echinopsis", "Echinopsis", NA))),
               "Echinopsis chiloensis (species)")
  expect_equal(words(.ans(c(2L, 3L), c(NA, NA), c("Eriosyce", NA))), "Eriosyce (genus)")
  expect_equal(words(.ans(3L, NA, NA)), "no answer")
})

test_that("the declared species is compared with the answer over all loci (P2-11)", {
  cmp <- PhyloCactus:::.bc_declared_comparison
  two <- .ans(c(1L, 1L), c("Echinopsis_chiloensis", "Echinopsis_aurea"), c("Echinopsis", "Echinopsis"))
  # Up to 0.5.5: "species agrees", because the declared species was among those named
  expect_equal(cmp(two, "Echinopsis chiloensis"), "conflict")
  expect_equal(cmp(.ans(c(1L, 2L), c("Echinopsis_chiloensis", NA), c("Echinopsis", "Eriosyce")), "Echinopsis chiloensis"),
               "conflict")
  one <- .ans(c(1L, 2L), c("Echinopsis_chiloensis", NA), c("Echinopsis", "Echinopsis"))
  expect_equal(cmp(one, "Echinopsis chiloensis"), "species agrees")
  expect_equal(cmp(one, "Echinopsis aurea"), "disagrees")
  expect_equal(cmp(.ans(2L, NA, "Echinopsis"), "Echinopsis aurea"), "genus agrees")
  expect_equal(cmp(.ans(2L, NA, "Eriosyce"), "Echinopsis aurea"), "disagrees")
  expect_equal(cmp(.ans(3L, NA, NA), "Echinopsis aurea"), "not assigned")
  expect_equal(cmp(one, NA), "not declared")
})

test_that("identify_barcoding_samples() passes threshold_dir and genus_only_loci to every route (P2-04)", {
  f <- formals(identify_barcoding_samples)
  expect_true(all(c("threshold_dir", "genus_only_loci") %in% names(f)))
  expect_equal(eval(f$genus_only_loci), "rbcL")
  # The default is 9_threshold beside library_dir
  lib <- file.path("elsewhere", "4_library")
  expect_equal(eval(f$threshold_dir, list(library_dir = lib)), file.path("elsewhere", "9_threshold"))
  body_txt <- paste(deparse(body(identify_barcoding_samples)), collapse = " ")
  expect_equal(lengths(regmatches(body_txt, gregexpr("threshold_dir = threshold_dir", body_txt, fixed = TRUE))), 3L)
  expect_equal(lengths(regmatches(body_txt, gregexpr("genus_only_loci = genus_only_loci", body_txt, fixed = TRUE))), 3L)
})
