# Tutorial 3: Visualization and metadata integration

## Abstract

Macroevolutionary and conservation analyses of megadiverse plant
radiations depend on linking phylogenetic trees of more than a thousand
terminals to taxonomic checklists and extinction-risk assessments, yet
those repositories rarely apply identical species circumscriptions or
uniform sampling effort. Roughly 31% of assessed **Cactaceae** species
face extinction risk from illegal collection and dryland conversion
(Goettsch *et al*., 2015). Opportunistic GenBank deposition therefore
raises a direct empirical question: whether micro-endemic and threatened
cacti are disproportionately absent from public alignments or placed on
weakly supported single-locus branches.

Stage 3 of `PhyloCactus` (`0.5.10`, Modules 11 and 12) integrates the
partitioned supermatrix, maximum-likelihood (ML) tree, Felsenstein
bootstrap proportions (`FBP`) and `TreeAnnotator` chronogram produced in
[Tutorial
1](https://beeamerino.github.io/PhyloCactus/articles/tutorial-1-cactus-phylogeny-prep.html)
and [Tutorial
2](https://beeamerino.github.io/PhyloCactus/articles/tutorial-2-cactus-phylogeny-inference.html)
with accepted taxonomy and conservation records. Module 11 reconciles
every supermatrix taxon against the Caryophyllales.org checklist
(Korotkova *et al*., 2021) and queries species-level assessments from
the IUCN Red List API via `rredlist` (Gearty & Chamberlain, 2025) to
audit sequenced terminals alongside unsequenced conservation gaps.
Module 12 renders seventeen diagnostic and publication graphics in
`ggplot2` and `ggtree` (Yu *et al*., 2017) spanning locus completeness,
supermatrix partition geometry, constrained versus empirical nodal
support, divergence times, and national endemism, threat and habitat
distributions.

## Complete pipeline execution workflow

### Setup: creating a clean workspace

Modules 11 and 12 require CRAN data-wrangling and plotting packages
alongside `rredlist` (Gearty & Chamberlain, 2025) for live IUCN Red List
v4 queries; running the block below installs any missing CRAN
prerequisites before execution begins.

``` r

required_pkgs <- c("dplyr", "tidyr", "stringr", "readr", "ggplot2", "forcats", "purrr", "scales", "ggrepel", "rredlist")
new_pkgs <- required_pkgs[!(required_pkgs %in% installed.packages()[,"Package"])]
if (length(new_pkgs)) install.packages(new_pkgs)
```

Live queries to the IUCN Red List API authenticate with a personal token
obtained by calling
[`rredlist::rl_use_iucn()`](https://docs.ropensci.org/rredlist/reference/rl_use_iucn.html).
Store the issued token inside `~/.Renviron`
(`usethis::edit_r_environ()`) as `IUCN_REDLIST_KEY="your_api_key"` and
restart the R session so
[`get_iucn_data()`](https://beeamerino.github.io/PhyloCactus/reference/get_iucn_data.md)
detects it automatically.

### Data setup and preprocessing

Copying `tutorial-3-cactus-phylogeny-visualization.R` into
`~/Desktop/PhyloCactus_Tutorial` places the standalone Stage 3 script
directly above the `6_Concatenated/`, `7_Phylogenetics/` and `8_Dating/`
output directories generated in Tutorials 1 and 2.

``` r

tutorial_dir <- path.expand("~/Desktop/PhyloCactus_Tutorial")
setwd(tutorial_dir)

# Copy the standalone Stage 3 tutorial script into the workspace
file.copy(
  system.file("scripts", "tutorial-3-cactus-phylogeny-visualization.R", package = "PhyloCactus"),
  file.path(tutorial_dir, "tutorial-3-cactus-phylogeny-visualization.R")
)
```

### Module 11: taxonomic reconciliation and IUCN metadata enrichment

Module 11 reads the concatenated species summary, ML tree and Scheme 1
chronogram from [Tutorial 2: Phylogenetic inference and divergence time
estimation](https://beeamerino.github.io/PhyloCactus/articles/tutorial-2-cactus-phylogeny-inference.html)
and joins them against the Caryophyllales.org checklist
([`phylocactus_checklist()`](https://beeamerino.github.io/PhyloCactus/reference/phylocactus_checklist.md)).

#### Species record

The unified species table links every accepted cactus binomial to its
locus occupancy, terminal status in the ML tree and chronogram, and IUCN
Red List category. From that single registry, researchers can extract
threatened species lacking public DNA sequences
(`TABLE_conservation_prioritization_gaps.csv`) and test whether locus
completeness differs across extinction-risk categories. The same table
also supplies species-level inputs for phylogenetic conservation
prioritization metrics such as EDGE scores (Isaac *et al*., 2007).

Reconciliation against the `2026-07-01` Caryophyllales.org export
(`1,965` accepted Cactaceae species) combined with the `28`
Portulacineae outgroup terminals yields `1,993` tracked species. Of
those `1,993` taxa, `1,218` (`1,190` ingroup and `28` outgroup) carry
sequence alignments in the Stage 1 supermatrix. Exactly `1,208` (`1,180`
ingroup and `28` outgroup) appear as distinct terminals in the ML tree
and chronogram after `RAxML-NG` collapsed `10` ingroup species with
identical concatenated sequences. The remaining `775` accepted Cactaceae
species lack curated GenBank sequences for the 13 supermatrix loci,
including `102` species classified as threatened (`CR`, `EN` or `VU`) on
the IUCN Red List.

Attaching the required packages and running the reconciliation block
below builds the master taxon registry across checklist, supermatrix and
tree outputs.

``` r

# ============================================================
# LIBRARIES
# ============================================================
library(PhyloCactus)
library(dplyr)
library(tidyr)
library(stringr)
library(readr)
library(ggplot2)
library(forcats)
library(purrr)
library(scales)

dir.create("9_Visualization/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("9_Visualization/tables", showWarnings = FALSE, recursive = TRUE)

# ============================================================
# INPUT FILES (Referenced from tutorial root paths)
# ============================================================
species_file <- "6_Concatenated/final_tables/TABLE_final_species_alignment_summary.csv"
output_file <- "9_Visualization/tables/TABLE_species_all_data.csv"
prioritization_file <- "9_Visualization/tables/TABLE_conservation_prioritization_gaps.csv"
marker_stats_file <- "6_Concatenated/final_tables/TABLE_marker_statistics.csv"
marker_ranges_file <- "6_Concatenated/final_tables/TABLE_marker_ranges.tsv"

# Canonical inputs that do not change across runs
# The checklist is read from the local path in PHYLOCACTUS_CHECKLIST
accepted_list_file <- phylocactus_checklist()
constraints_csv_path <- system.file("extdata", "cactus_constraints.csv", package = "PhyloCactus")

# Tree outputs from Modules 9 and 10
supp_tree_file <- if (file.exists("7_Phylogenetics/cactus_support.raxml.support")) {
  "7_Phylogenetics/cactus_support.raxml.support"
} else {
  "7_Phylogenetics/cactus.raxml.bestTree"
}
dated_tree_file <- "8_Dating/Zuntini2024_young/BestTree_treePL.tree"  # calibration scheme 1 (Tutorial 2, Module 10)
chrono_file <- "8_Dating/Zuntini2024_young/dated_summary_hpd.tree"

# ============================================================
# LOAD SPECIES TABLE & ACCEPTED CHECKLIST
# ============================================================
message("Reading species genetics table from supermatrix outputs...")
species_summary <- read_csv(species_file, show_col_types = FALSE) %>%
  mutate(species_clean = str_replace_all(species, "_", " "))

message("Reading accepted checklist...")
if (grepl("\\.xlsx?$", accepted_list_file, ignore.case = TRUE)) {
  sheets <- readxl::excel_sheets(accepted_list_file)
  checklist_sheets <- sheets[!grepl("^facts", sheets, ignore.case = TRUE)]
  list_df <- lapply(checklist_sheets, function(sh) {
    df <- readxl::read_excel(accepted_list_file, sheet = sh)
    df$family_sheet <- sh
    df
  })
  accepted_list <- dplyr::bind_rows(list_df)
} else {
  accepted_list <- read.csv(accepted_list_file, stringsAsFactors = FALSE)
  if (!"family_sheet" %in% names(accepted_list)) accepted_list$family_sheet <- "Cactaceae"
}

# Normalize names to the format of the alignment keys
normalize_species <- function(x) {
  x |>
    stringr::str_replace_all("\u00d7", "") |>
    stringr::str_replace_all("\\bx[[:space:]]+", "") |>
    stringr::str_trim() |>
    stringr::str_replace_all("[ -]+", "_")
}

accepted_species_table <- accepted_list %>%
  filter(tolower(family_sheet) == "cactaceae", RANK == "Species") %>%
  mutate(pureName = str_squish(as.character(pureName)),
         fullName = str_squish(as.character(fullName))) %>%
  filter(!str_detect(pureName, regex("\\b(subsp|ssp|var|forma|f\\.|subg|sect|ser|cf\\.|aff\\.|sp\\.|spp\\.|nr\\.)\\b", ignore_case = TRUE))) %>%
  mutate(species = normalize_species(pureName)) %>%
  filter(nzchar(species)) %>%
  select(species, checklist_pureName = pureName, checklist_fullName = fullName,
         checklist_author = author, checklist_rank = RANK, checklist_taxon = taxon, checklist_uuid = uuid) %>%
  distinct(species, .keep_all = TRUE)

message("Reading tree terminals...")
ml_tree_tips <- ape::read.tree(supp_tree_file)$tip.label
chrono_tips <- if (file.exists(dated_tree_file)) {
  ape::read.tree(dated_tree_file)$tip.label
} else if (file.exists(chrono_file)) {
  as.phylo(treeio::read.beast(chrono_file))$tip.label
} else {
  ml_tree_tips
}

# Identify identical sequence groups collapsed during ML tree inference
raxml_log <- "7_Phylogenetics/cactus.raxml.log"
rx_lines <- if (file.exists(raxml_log)) readLines(raxml_log) else character(0)
warn_lines <- rx_lines[grepl("are exactly identical", rx_lines)]
collapsed_taxa <- if (length(warn_lines) > 0) {
  unique(stringr::str_match(warn_lines, "and ([A-Za-z0-9_]+) are")[, 2])
} else if (file.exists("6_Concatenated/logs_and_qc/SUPP_TABLE_identical_sequence_groups.csv")) {
  read_csv("6_Concatenated/logs_and_qc/SUPP_TABLE_identical_sequence_groups.csv", show_col_types = FALSE)$taxon
} else {
  setdiff(species_summary$species, ml_tree_tips)
}

message("Reconciling taxonomy, sequences, and phylogenetic terminals...")
species_summary <- species_summary %>%
  full_join(accepted_species_table, by = "species") %>%
  mutate(
    species_clean = if_else(!is.na(species_clean), species_clean, str_replace_all(species, "_", " ")),
    in_checklist = !is.na(checklist_pureName),
    in_alignment = !is.na(species_class),
    in_ml_tree = species %in% ml_tree_tips,
    in_chrono_tree = species %in% chrono_tips,
    is_outgroup = if_else(in_alignment, species_class == "outgroup", FALSE),
    is_ingroup = if_else(in_alignment, species_class == "ingroup", !is_outgroup),
    # Backward-compatible flags
    has_sequences = in_alignment,
    in_phylogeny = in_ml_tree,
    accepted_in_checklist = in_checklist,
    accepted_or_outgroup = in_checklist | is_outgroup,
    # Categorical pipeline status
    status_pipeline = case_when(
      is_outgroup ~ "outgroup_reference",
      in_checklist & in_alignment & in_chrono_tree ~ "sampled_and_dated",
      in_alignment & !in_ml_tree & (species %in% collapsed_taxa) ~ "sequenced_collapsed_duplicate",
      in_alignment & !in_ml_tree ~ "sequenced_unplaced",
      in_checklist & !in_alignment ~ "unsampled_checklist_gap",
      TRUE ~ "other"
    ),
    record_status = case_when(
      is_outgroup ~ "accepted_outgroup",
      in_ml_tree & in_checklist ~ "sampled_ingroup",
      in_ml_tree & !in_checklist ~ "rejected_ingroup_in_tree",
      in_alignment & in_checklist ~ "sequenced_not_in_tree",
      in_alignment & !in_checklist ~ "rejected_ingroup_no_tree",
      !in_alignment & in_checklist ~ "unsampled_ingroup",
      TRUE ~ "other"
    )
  ) %>%
  distinct(species, .keep_all = TRUE) %>%
  arrange(species_clean)
```

#### IUCN metadata enrichment

Every ingroup species in `species_summary` already carries its accepted
Caryophyllales.org binomial, so
[`get_iucn_data()`](https://beeamerino.github.io/PhyloCactus/reference/get_iucn_data.md)
queries the IUCN Red List API through `rredlist` across all `1,965`
checklist cacti and `28` outgroups. For each matched species, the query
retrieves its Red List category, assessment criteria, population trend,
national occurrences, country-level endemism flag, habitat classes,
threat classes, and use-and-trade records. Once written to
`9_Visualization/tables/TABLE_species_all_data.csv`, the integrated
table is cached locally so subsequent figure builds read from disk
without repeating HTTP calls, while
[`summarise_iucn_registry()`](https://beeamerino.github.io/PhyloCactus/reference/summarise_iucn_registry.md)
extracts redistributable category labels and aggregated country, threat
and habitat counts under Red List version `2026-1` (IUCN, 2026, accessed
`2026-10-15`).

``` r

# ============================================================
# RUN IUCN EXTRACTION OR LOAD INTEGRATED SPECIES TABLE
# ============================================================
if (file.exists(output_file)) {
  message("Reading integrated species table: ", output_file)
  species_summary_iucn <- read_csv(output_file, show_col_types = FALSE)
} else {
  message("Extracting IUCN data...")
  iucn_data <- purrr::map_dfr(species_summary$species_clean, PhyloCactus::get_iucn_data)
  species_summary_iucn <- species_summary %>%
    left_join(iucn_data, by = "species_clean")
  write_csv(species_summary_iucn, output_file)
}

# Export conservation prioritization table for unsampled gaps
TABLE_conservation_prioritization_gaps <- species_summary_iucn %>%
  filter(status_pipeline == "unsampled_checklist_gap", iucn_category %in% c("CR", "EN", "VU")) %>%
  mutate(genus = stringr::str_extract(species, "^[A-Za-z]+")) %>%
  select(species, species_clean, genus, iucn_category, iucn_category_name,
         iucn_criteria, iucn_population_trend, iucn_locations, iucn_endemic_locations,
         iucn_is_endemic, checklist_author, checklist_uuid) %>%
  arrange(factor(iucn_category, levels = c("CR", "EN", "VU")), genus, species)

write_csv(TABLE_conservation_prioritization_gaps, prioritization_file)

# Category of each species and counts: the tables the package distributes.
iucn_tables <- summarise_iucn_registry(output_file,
                                       redlist_version = "2026-1",
                                       access_date = "2026-10-15",
                                       output_dir = "9_Visualization/tables")
```

### Module 12: figures and summary tables

Module 12 renders seventeen figures styled with
[`theme_phylocactus()`](https://beeamerino.github.io/PhyloCactus/reference/theme_phylocactus.md),
[`phylocactus_colours()`](https://beeamerino.github.io/PhyloCactus/reference/phylocactus_colours.md)
and `ggtree` (Yu *et al*., 2017) across five analytical themes. Figures
1 to 3 examine taxon-by-locus sampling across the molecular dataset,
while Figures 4 and 5 characterize partition coordinates and
parsimony-informative site density across the 13,700-bp supermatrix.
Figures 6 to 9 display the constrained ML tree with `FBP` nodal support
and the Scheme 1 `treePL` chronogram at page scale (`8.5 x 11 in`) and
full-terminal poster scale (`36 x 48 in`). Figure 10 accounts for all
`1,993` tracked species across checklist, supermatrix and tree stages,
and Figures 11 to 17 link the dated phylogeny to IUCN Red List
categories, locus completeness, unsequenced threatened genera, national
endemism, threat processes and habitat classes.

``` r

library(PhyloCactus)
library(dplyr)
library(tidyr)
library(stringr)
library(readr)
library(ggplot2)
library(forcats)
library(purrr)
library(scales)

# Canonical 11-plastid + 2-nuclear locus order and plotmath formatter (italic genes, roman ITS)
plastid_loci_11 <- c("atpB_rbcL", "matK", "ndhF_rpl32", "psbA_trnH", "psbE_petL",
                     "rbcL", "rpL16", "rpl32_trnL", "trnL_trnF", "trnQ_rps16", "trnS_trnG")
nuclear_loci_2 <- c("ITS", "pepC_like")
canonical_loci_13 <- c(plastid_loci_11, nuclear_loci_2)

locus_parse_str <- function(x) {
  disp <- gsub("_", "-", as.character(x))
  ifelse(disp == "ITS", "\"ITS\"", paste0("italic(\"", disp, "\")"))
}
locus_expr <- function(x) parse(text = locus_parse_str(x))

# Reference outputs distributed with the package. The script in inst/scripts reads the same
# tables from the run directory.
species_summary_iucn <- read_csv(system.file("extdata", "phylocactus_table_species.csv", package = "PhyloCactus"),
                                 show_col_types = FALSE)

marker_stats <- read_csv(system.file("extdata", "phylocactus_table_markers.csv", package = "PhyloCactus"),
                         show_col_types = FALSE)
marker_cols <- intersect(canonical_loci_13, names(species_summary_iucn))

# Counts of the Red List (IUCN, 2026, version 2026-1) by country, threat class and habitat class
iucn_endemic_by_country <- read_csv(system.file("extdata", "phylocactus_table_iucn_endemic_by_country.csv",
                                                package = "PhyloCactus"), show_col_types = FALSE)
iucn_classes <- read_csv(system.file("extdata", "phylocactus_table_iucn_classes.csv", package = "PhyloCactus"),
                         show_col_types = FALSE)

TABLE_conservation_prioritization_gaps <- species_summary_iucn %>%
  filter(status_pipeline == "unsampled_checklist_gap", iucn_category %in% c("CR", "EN", "VU")) %>%
  mutate(genus = stringr::str_extract(species, "^[A-Za-z]+"))

# Summary of the dataset: species of the checklist, the supermatrix and the tree, and IUCN counts
TABLE_dataset_summary <- tibble(
  metric = c(
    "Total ingroup species in checklist",
    "Total species with sequences (supermatrix)",
    "Ingroup species with sequences (supermatrix)",
    "Outgroup species with sequences (supermatrix)",
    "Ingroup species sampled and dated in tree",
    "Outgroup reference species in tree",
    "Sequenced ingroup species collapsed duplicates",
    "Unsampled ingroup species (checklist gaps)",
    "Total species in final phylogeny",
    "Ingroup species mapped to IUCN assessment",
    "Ingroup species without IUCN assessment",
    "Threatened species in phylogeny (VU/EN/CR) (Ingroup)",
    "Threatened unsequenced species (VU/EN/CR) (Priority gaps)",
    "Endemic species in phylogeny (Ingroup)"
  ),
  value = c(
    sum(species_summary_iucn$in_checklist & species_summary_iucn$is_ingroup, na.rm = TRUE),
    sum(species_summary_iucn$in_alignment, na.rm = TRUE),
    sum(species_summary_iucn$is_ingroup & species_summary_iucn$in_alignment, na.rm = TRUE),
    sum(species_summary_iucn$is_outgroup & species_summary_iucn$in_alignment, na.rm = TRUE),
    sum(species_summary_iucn$status_pipeline == "sampled_and_dated", na.rm = TRUE),
    sum(species_summary_iucn$status_pipeline == "outgroup_reference", na.rm = TRUE),
    sum(species_summary_iucn$status_pipeline == "sequenced_collapsed_duplicate", na.rm = TRUE),
    sum(species_summary_iucn$status_pipeline == "unsampled_checklist_gap", na.rm = TRUE),
    sum(species_summary_iucn$in_ml_tree, na.rm = TRUE),
    sum(species_summary_iucn$is_ingroup & species_summary_iucn$iucn_found == TRUE, na.rm = TRUE),
    sum(species_summary_iucn$is_ingroup & (is.na(species_summary_iucn$iucn_found) | species_summary_iucn$iucn_found == FALSE), na.rm = TRUE),
    sum(species_summary_iucn$status_pipeline == "sampled_and_dated" & species_summary_iucn$iucn_category %in% c("VU", "EN", "CR"), na.rm = TRUE),
    sum(species_summary_iucn$status_pipeline == "unsampled_checklist_gap" & species_summary_iucn$iucn_category %in% c("VU", "EN", "CR"), na.rm = TRUE),
    iucn_classes$n[iucn_classes$field == "endemic_species_in_tree"]
  )
)
knitr::kable(TABLE_dataset_summary, caption = "Table 1. Summary of the dataset across the checklist, supermatrix, ML tree and IUCN Red List assessments.")
```

| metric                                                    | value |
|:----------------------------------------------------------|------:|
| Total ingroup species in checklist                        |  1965 |
| Total species with sequences (supermatrix)                |  1218 |
| Ingroup species with sequences (supermatrix)              |  1190 |
| Outgroup species with sequences (supermatrix)             |    28 |
| Ingroup species sampled and dated in tree                 |  1180 |
| Outgroup reference species in tree                        |    28 |
| Sequenced ingroup species collapsed duplicates            |    10 |
| Unsampled ingroup species (checklist gaps)                |   775 |
| Total species in final phylogeny                          |  1208 |
| Ingroup species mapped to IUCN assessment                 |  1114 |
| Ingroup species without IUCN assessment                   |   851 |
| Threatened species in phylogeny (VU/EN/CR) (Ingroup)      |   221 |
| Threatened unsequenced species (VU/EN/CR) (Priority gaps) |   102 |
| Endemic species in phylogeny (Ingroup)                    |   633 |

Table 1. Summary of the dataset across the checklist, supermatrix, ML
tree and IUCN Red List assessments. {.table}

#### Figure 1

Because the supermatrix aggregates public submissions deposited
independently over three decades, taxonomic coverage varies tenfold
across partitions. Four plastid loci (*matK*, *rpL16*, *trnL-trnF* and
*psbA-trnH*) exceed 500 sampled species each, whereas the two nuclear
loci (ITS and *pepC-like*) cover 310 and 120 species respectively. Most
phylogenetic characters therefore derive from the non-recombining
plastome, and the concatenated topology primarily reflects plastid
evolutionary history.

``` r

p1 <- ggplot(marker_stats, aes(x = reorder(marker, n_taxa), y = n_taxa)) +
  geom_col(fill = phylocactus_colours("neutral")[["mark"]], width = 0.7) +
  coord_flip() +
  scale_x_discrete(labels = locus_expr) +
  theme_phylocactus(base_size = 12) +
  labs(x = "Locus", y = "Number of species")
p1
```

![\*\*Figure 1.\*\* Number of species with sequence data across the 13
loci of the multilocus supermatrix (1,218 species: 1,190 ingroup and 28
outgroup; 11 plastid loci and two nuclear loci, ITS and
\*pepC-like\*).](tutorial-3-cactus-phylogeny-visualization_files/figure-html/marker_coverage-1.png)

**Figure 1.** Number of species with sequence data across the 13 loci of
the multilocus supermatrix (1,218 species: 1,190 ingroup and 28
outgroup; 11 plastid loci and two nuclear loci, ITS and *pepC-like*).

#### Figure 2

Unsampled cells vary widely across terminals as well as across loci.
More than half of the 1,208 tree terminals (`669`) carry three to five
loci, whereas `385` carry only one or two (`214` with a single locus),
leaving their intrageneric placement dependent on few
parsimony-informative sites. As shown in Tutorial 2 (Module 9), parent
nodes subtending single-locus terminals show lower median `FBP` (`49.5`)
than nodes subtending multi-locus terminals (`58`), accounting for many
of the weakly supported shallow bifurcations in Figure 6.

``` r

if ("retained_markers" %in% names(species_summary_iucn)) {
  p2 <- ggplot(species_summary_iucn %>% filter(in_ml_tree == TRUE), aes(x = retained_markers)) +
    geom_histogram(binwidth = 1, fill = phylocactus_colours("neutral")[["mark"]], color = "white") +
    scale_x_continuous(breaks = seq(1, 13, 1)) +
    theme_phylocactus(base_size = 12) +
    labs(x = "Number of loci", y = "Number of species")
  p2
}
```

![\*\*Figure 2.\*\* Distribution of sampled loci per species across the
1,208 terminals of the ML tree (1,180 ingroup and 28 outgroup).
Terminals carry 1 to 8 loci (median 3), and 214 carry a single
locus.](tutorial-3-cactus-phylogeny-visualization_files/figure-html/marker_completeness-1.png)

**Figure 2.** Distribution of sampled loci per species across the 1,208
terminals of the ML tree (1,180 ingroup and 28 outgroup). Terminals
carry 1 to 8 loci (median 3), and 214 carry a single locus.

#### Figure 3

While Figures 1 and 2 summarize marginal totals across loci and
terminals, the presence-absence tile grid in Figure 3 reveals how
unsampled cells cluster taxonomically across the supermatrix. Sorting
terminal rows alphabetically groups congeneric species into contiguous
horizontal bands, exposing clade-specific primer histories where an
entire genus was sequenced for *rpL16* or *trnL-trnF* by one taxonomic
monograph while remaining unsampled for nuclear *pepC-like* or
*ndhF-rpl32*.

``` r

heatmap_data <- species_summary_iucn %>%
  filter(in_ml_tree == TRUE) %>%
  select(species, all_of(marker_cols)) %>%
  pivot_longer(cols = all_of(marker_cols), names_to = "marker", values_to = "accession") %>%
  mutate(
    marker = factor(marker, levels = canonical_loci_13),
    present = accession != "-"
  )

p3 <- ggplot(heatmap_data, aes(x = marker, y = fct_rev(species), fill = present)) +
  scale_fill_manual(values = c(phylocactus_colours("neutral")[["fill"]], phylocactus_colours("sequential")[["700"]]),
                    name = "Present", labels = c("No", "Yes")) +
  geom_tile() +
  geom_vline(xintercept = 11.5, linetype = "dashed", colour = phylocactus_colours("neutral")[["line"]], linewidth = 0.35) +
  scale_x_discrete(labels = locus_expr) +
  theme_phylocactus(base_size = 10) +
  labs(x = "Locus", y = "Species") +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )
p3
```

![\*\*Figure 3.\*\* Locus presence-absence grid across the 1,208
terminals of the ML tree (rows ordered alphabetically by species) and
the 13 supermatrix partitions ordered into 11 alphabetical plastid loci
followed by two nuclear loci (ITS and \*pepC-like\*, separated by a
dashed vertical line). Dark grey denotes sequence presence and light
grey denotes
absence.](tutorial-3-cactus-phylogeny-visualization_files/figure-html/marker_heatmap-1.png)

**Figure 3.** Locus presence-absence grid across the 1,208 terminals of
the ML tree (rows ordered alphabetically by species) and the 13
supermatrix partitions ordered into 11 alphabetical plastid loci
followed by two nuclear loci (ITS and *pepC-like*, separated by a dashed
vertical line). Dark grey denotes sequence presence and light grey
denotes absence.

#### Figure 4

Each supermatrix partition receives an independent nucleotide
substitution model during ML search (Tutorial 2, Module 7), and Figure 4
maps the nucleotide coordinates of all 13 partitions across the 13,700
aligned columns. Partition width is heavily skewed toward plastid coding
regions, with *matK* (`2,466` bp) and *rbcL* (`1,552` bp) together
spanning `4,018` of the `13,700` supermatrix sites.

``` r

ranges_file <- system.file("extdata", "phylocactus_table_marker_ranges.tsv", package = "PhyloCactus")
if (file.exists(ranges_file)) {
  TABLE_marker_ranges <- read_tsv(ranges_file, show_col_types = FALSE)
  if ("marker" %in% names(TABLE_marker_ranges)) {
    TABLE_marker_ranges <- TABLE_marker_ranges %>%
      mutate(
        length = end - start + 1,
        marker_f = factor(marker, levels = rev(canonical_loci_13))
      )
    p4 <- ggplot(TABLE_marker_ranges) +
      geom_segment(aes(x = start, xend = end, y = marker_f, yend = marker_f),
                   linewidth = 6, color = phylocactus_colours("neutral")[["mark"]]) +
      scale_y_discrete(labels = locus_expr) +
      theme_phylocactus(base_size = 12) +
      labs(x = "Alignment position (bp)", y = "Locus")
    p4
  }
}
```

![\*\*Figure 4.\*\* Nucleotide coordinates of the 13 locus partitions
across the 13,700-bp concatenated supermatrix, ordered from top to
bottom into 11 plastid loci followed by nuclear ITS and
\*pepC-like\*.](tutorial-3-cactus-phylogeny-visualization_files/figure-html/supermatrix_structure-1.png)

**Figure 4.** Nucleotide coordinates of the 13 locus partitions across
the 13,700-bp concatenated supermatrix, ordered from top to bottom into
11 plastid loci followed by nuclear ITS and *pepC-like*.

#### Figure 5

Aligned partition width does not predict phylogenetic resolving power
across Cactaceae. Although *rbcL* (`1,552` bp, `167`
parsimony-informative sites) and *ndhF-rpl32* (`1,278` bp, `62` sites)
form two of the widest partitions, the `424`-bp intergenic spacer
*psbA-trnH* yields `223` parsimony-informative sites, outperforming both
longer regions. Meanwhile, *matK* supplies `906` parsimony-informative
sites (roughly one quarter of the supermatrix total) while also sampling
the largest number of species (`845`, Figure 1), making it the primary
plastid anchor of the concatenated topology.

``` r

if ("parsimony_informative" %in% names(marker_stats)) {
  p5 <- ggplot(marker_stats, aes(x = alignment_length, y = parsimony_informative)) +
    geom_point(size = 3.5, color = phylocactus_colours("neutral")[["mark"]]) +
    ggrepel::geom_text_repel(aes(label = locus_parse_str(marker)), parse = TRUE, size = 3.2,
                             color = phylocactus_colours("neutral")[["text"]],
                             min.segment.length = 0, seed = 1) +
    theme_phylocactus(base_size = 12) +
    labs(x = "Aligned length (bp)", y = "Parsimony-informative sites")
  p5
}
```

![\*\*Figure 5.\*\* Parsimony-informative sites plotted against aligned
partition length (bp) across the 13 supermatrix
loci.](tutorial-3-cactus-phylogeny-visualization_files/figure-html/marker_informativeness-1.png)

**Figure 5.** Parsimony-informative sites plotted against aligned
partition length (bp) across the 13 supermatrix loci.

#### Figure 6

Figure 6 distinguishes the 34 deep and group-monophyly nodes fixed by
the constraint tree (`Fixed by constraint tree`, steel blue) from the
1,171 internal bipartitions estimated freely from the sequence
alignments (`FBP` in white, grey and black). All clade bars at the three
outer annotation tiers sit on constrained nodes imposed by
`cactus_constraints.tree`, as do seven of the 19 clades of `>= 10`
terminals at the innermost tier (BCT, the three Opuntioideae tribes,
Notocacteae, Rhipsalideae and *Copiapoa*). Sequence alignments alone
recovered the remaining 12 innermost groups with `FBP` ranging from
`100` (*Eulychnia*, *Austrocactus*) down to `1` (*Ferocactus*), where
two-genus labels separated by a comma denote a single joint clade and
five Cacteae lineage labels follow Figure 2 of Guerrero *et al*. (2019).
Across all 1,171 unconstrained nodes, `840` fall below `FBP 70`, with
`91` of `344` two-terminal cherry nodes reaching `FBP >= 90` compared
with only `20` of `141` unconstrained clades above 20 terminals reaching
`FBP >= 70` (Tutorial 2, Module 9). Unlike
`integrate_publication_tree(..., collapse_cutoff = 0.70)`, which
collapses those `840` nodes into soft polytomies, Figure 6 displays all
bifurcations so weakly supported regions remain visible.

``` r

library(ggtree)
library(ape)
library(tidytree)

# Load support tree from Module 9
supp_tree_file <- system.file("extdata", "phylocactus_ml_tree.tree", package = "PhyloCactus")
sup_pal <- phylocactus_colours("support")
support_cols <- c(
  "FBP >= 90" = sup_pal[[">= 90"]],
  "FBP 70 to 89" = sup_pal[["70-89"]],
  "FBP < 70" = sup_pal[["< 70"]],
  "Fixed by constraint tree" = sup_pal[["Constrained"]]
)

if (file.exists(supp_tree_file) && nzchar(supp_tree_file)) {
  ml_tree <- ape::read.tree(supp_tree_file)
  ml_tree <- ape::ladderize(ml_tree)

  # Canonical constraints table for clade annotations
  constraints_csv_path <- system.file("extdata", "cactus_constraints.csv", package = "PhyloCactus")
  if (file.exists(constraints_csv_path) && nzchar(constraints_csv_path)) {
    constraints_tbl <- read_csv(constraints_csv_path, show_col_types = FALSE)

    if (is.null(ml_tree$node.label)) {
      ml_tree$node.label <- rep(NA_character_, ml_tree$Nnode)
    }

    ML_MAIN_LAYER_SPECS <- tibble::tribble(
      ~reg_name, ~fontsize, ~barsize, ~offset, ~offset_text, ~fontface, ~sort_desc, ~angle, ~align,
      "level_4_supp", 2.5, 0.34, 0.010, 0.0038, "plain", TRUE, 0, TRUE,
      "level_3", 3.5, 0.50, 0.170, 0.0055, "bold", TRUE, 270, TRUE,
      "level_2", 4.0, 0.75, 0.220, 0.0100, "bold", TRUE, 270, TRUE,
      "level_1", 4.5, 0.85, 0.270, 0.0100, "bold", TRUE, 270, TRUE
    )

    registry <- PhyloCactus::build_annotation_registry(
      tree = ml_tree,
      constraints_tbl = constraints_tbl,
      supp_level4_min_tips = 3L
    )
    registry$level_3$label <- sub("^Core Cactoideae", "core Cactoideae", registry$level_3$label)
    # Figures 6 and 8 label the level-4 groups of 10 or more terminals; Figures 7 and 9, those of 3 or more.
    registry_compact <- registry
    registry_compact$level_4_supp <- dplyr::filter(registry$level_4_supp, n_tips_target >= 10)
    registry_compact$level_4_supp$label <- sub(", ", ",\n", registry_compact$level_4_supp$label, fixed = TRUE)

    max_raw <- max(suppressWarnings(as.numeric(ml_tree$node.label)), na.rm = TRUE)
    is_proportion <- !is.na(max_raw) && max_raw <= 1.0

    # Identify nodes fixed by the constraint tree (cactus_constraints.tree)
    constraint_tree_file <- system.file("extdata", "phylocactus_constraint_tree.tree", package = "PhyloCactus")
    constrained_nodes_vec <- integer(0)
    if (file.exists(constraint_tree_file) && nzchar(constraint_tree_file)) {
      constrained_df <- tryCatch(
        PhyloCactus::classify_constrained_nodes(ml_tree, constraint_tree_file),
        error = function(e) NULL
      )
      if (!is.null(constrained_df)) {
        constrained_nodes_vec <- constrained_df$node[constrained_df$constrained]
      }
    }

    ml_tree_data <- tidytree::as_tibble(ml_tree) %>%
      mutate(
        raw_val = suppressWarnings(as.numeric(label)),
        pct_val = if (is_proportion) raw_val * 100 else raw_val,
        is_constrained = node %in% constrained_nodes_vec,
        support_label = ifelse(is_constrained | is.na(pct_val), NA_character_, sprintf("%.0f", pct_val)),
        support_class = case_when(
          is_constrained ~ "Fixed by constraint tree",
          is.na(pct_val) ~ NA_character_,
          pct_val >= 90  ~ "FBP >= 90",
          pct_val >= 70  ~ "FBP 70 to 89",
          TRUE           ~ "FBP < 70"
        ),
        support_class = factor(support_class, levels = names(support_cols))
      )
    ml_tree_plot <- tidytree::as.treedata(ml_tree_data)

    p6 <- ggtree(ml_tree_plot, linewidth = 0.3) +
      theme_tree() +
      geom_nodepoint(aes(fill = support_class, subset = !is.na(support_class)),
                     shape = 21, colour = phylocactus_colours("neutral")[["text"]], size = 2, stroke = 0.2) +
      scale_fill_manual(
        values = support_cols,
        name = "Node support and constraint",
        drop = FALSE,
        na.translate = FALSE
      ) +
      geom_treescale(x = 0, y = -25, fontsize = 3, linesize = 0.4) +
      theme(legend.position = "bottom")

    p6 <- PhyloCactus::apply_clade_label_layers(p6, registry_compact, ML_MAIN_LAYER_SPECS)
    cactaceae_tips <- ape::extract.clade(ml_tree, registry$level_1$node[registry$level_1$label == "Cactaceae"])$tip.label
    p6 <- PhyloCactus::add_outgroup_bar(p6, cactaceae_tips, fontsize = 2.5, barsize = 0.34, offset = 0.010, offset_text = 0.0038)
    xmax <- max(p6$data$x, na.rm = TRUE)
    p6 <- p6 + coord_cartesian(xlim = c(0, xmax + xmax * 0.35), clip = "off") + theme(plot.margin = margin(12, 12, 12, 12))

    p6
  }
}
```

![\*\*Figure 6.\*\* ML tree of 1,208 terminals (1,180 Cactaceae and 28
outgroups in Anacampserotaceae, Portulacaceae and Talinaceae) inferred
under the constraint tree of Tutorial 2 (Module 8), with branch lengths
in expected substitutions per site and terminal labels omitted. Node
circles distinguish empirical \`FBP\` across the 1,171 free nodes (\`FBP
\>= 90\` in white, \`FBP 70 to 89\` in grey, \`FBP \< 70\` in black)
from the 34 nodes imposed by the constraint tree (\`Fixed by constraint
tree\` in steel blue, which carry no empirical \`FBP\`). Right-hand bars
delimit Cactaceae, subfamilies Cactoideae and Opuntioideae, divisions
core Cactoideae I, core Cactoideae II and Cacteae, and the 19
monophyletic clades of 10 or more terminals (Cacteae and \*Eulychnia\*,
\*Austrocactus\* labels follow Guerrero \*et al\*.,
2019).](tutorial-3-cactus-phylogeny-visualization_files/figure-html/figure_6_ml_tree-1.png)

**Figure 6.** ML tree of 1,208 terminals (1,180 Cactaceae and 28
outgroups in Anacampserotaceae, Portulacaceae and Talinaceae) inferred
under the constraint tree of Tutorial 2 (Module 8), with branch lengths
in expected substitutions per site and terminal labels omitted. Node
circles distinguish empirical `FBP` across the 1,171 free nodes
(`FBP >= 90` in white, `FBP 70 to 89` in grey, `FBP < 70` in black) from
the 34 nodes imposed by the constraint tree (`Fixed by constraint tree`
in steel blue, which carry no empirical `FBP`). Right-hand bars delimit
Cactaceae, subfamilies Cactoideae and Opuntioideae, divisions core
Cactoideae I, core Cactoideae II and Cacteae, and the 19 monophyletic
clades of 10 or more terminals (Cacteae and *Eulychnia*, *Austrocactus*
labels follow Guerrero *et al*., 2019).

#### Figure 7

Figure 7 exports a `36 x 48 in` PDF so all 1,208 italicized binomials
and the numeric `FBP` values of every unconstrained node can be
inspected without the label overlap unavoidable on an `8.5 x 11 in`
page.

``` r

if (file.exists(supp_tree_file) && nzchar(supp_tree_file)) {
  ML_SUPP_LAYER_SPECS <- tibble::tribble(
    ~reg_name, ~fontsize, ~barsize, ~offset, ~offset_text, ~fontface, ~sort_desc, ~angle, ~align,
    "level_4_supp", 4, 0.60, 0.030, 0.0038, "plain", TRUE, 0, TRUE,
    "level_3", 8, 0.65, 0.150, 0.0038, "bold", TRUE, 270, TRUE,
    "level_2", 9, 0.70, 0.200, 0.0100, "bold", TRUE, 270, TRUE,
    "level_1", 10, 0.80, 0.250, 0.0100, "bold", TRUE, 270, TRUE
  )

  p7_supp <- ggtree(ml_tree_plot, linewidth = 0.2) +
    theme_tree() +
    geom_tiplab(aes(label = gsub("_", " ", label)), size = 0.70, fontface = "italic", align = FALSE, linetype = "solid", linesize = 0.15, colour = phylocactus_colours("neutral")[["text"]]) +
    geom_nodelab(aes(label = support_label), size = 0.70, hjust = 0.7, colour = "black", na.rm = TRUE) +
    theme(legend.position = "none")

  p7_supp <- PhyloCactus::apply_clade_label_layers(p7_supp, registry, ML_SUPP_LAYER_SPECS)
  xmax_supp <- max(p7_supp$data$x, na.rm = TRUE)
  p7_supp <- p7_supp + coord_cartesian(xlim = c(0, xmax_supp + xmax_supp * 0.30), clip = "off") + theme(plot.margin = ggplot2::margin(12, 12, 12, 12))

  ggplot2::ggsave("9_Visualization/figures/Figure_7_ML_Tree_Extended.pdf", plot = p7_supp, width = 36, height = 48, limitsize = FALSE)
}
```

**Figure 7.** Extended `36 x 48 in` (`91.4 x 121.9 cm`) PDF of the
Module 9 ML tree
(`9_Visualization/figures/Figure_7_ML_Tree_Extended.pdf`) displaying all
1,208 italicized terminal binomials and numeric `FBP` scores on the
1,171 unconstrained nodes (omitted on the 34 constrained nodes).
Right-hand clade bars delimit the three outer tiers of Figure 6 plus all
28 monophyletic level-4 groups of three or more terminals. One level-4
group in `cactus_constraints.csv` (*Armatocereus*, containing *A.
godingianus* and *A. procerus* while three congeners belong to
*Leptocereus*, *Armatocereus*) splits across three fragments and
receives no bar, although its separation rests on an unconstrained node
of `FBP 66` below the `FBP 70` cutoff evaluated in Tutorial 4.

In R,
[`augment_treedata_with_registry()`](https://beeamerino.github.io/PhyloCactus/reference/augment_treedata_with_registry.md)
and
[`treeio::write.beast()`](https://rdrr.io/pkg/treeio/man/write.beast.html)
export the annotated `treedata` object in NEXUS format for interactive
clade inspection in `FigTree` or `ggtree`.

``` r

annotated_treedata <- PhyloCactus::augment_treedata_with_registry(ml_tree_plot, registry)
treeio::write.beast(annotated_treedata, file = "9_Visualization/figures/annotated_ml_tree.tree")
```

> **Full-size ML tree exports.** The chunks above write
> `9_Visualization/figures/Figure_7_ML_Tree_Extended.pdf` and
> `9_Visualization/figures/annotated_ml_tree.tree` directly to disk
> rather than rendering the `36 x 48 in` canvas inline. Archived copies
> from the October 2026 reference run are distributed in
> [`extended_trees/`](https://github.com/beeamerino/PhyloCactus/tree/master/extended_trees)
> as
> [Figure_7_ML_Tree_Extended.pdf](https://raw.githubusercontent.com/beeamerino/PhyloCactus/master/extended_trees/Figure_7_ML_Tree_Extended.pdf)
> and
> [annotated_ml_tree.tree](https://raw.githubusercontent.com/beeamerino/PhyloCactus/master/extended_trees/annotated_ml_tree.tree).

#### Figure 8

Figure 8 displays the `TreeAnnotator` mean-height chronogram under
calibration Scheme 1 (`ACP_root` fixed at `53.22 Ma` from Zuntini *et
al*., 2024), overlaying the `Node support and constraint` classification
from Figure 6 onto internal nodes of `>= 10` terminals above a
geological epoch strip scaled in `Age (Ma)`. Readers should interpret
the grey `95%` node bars strictly as conditional branch-length bootstrap
intervals under Scheme 1 alone. Across the three secondary calibration
schemes of Tutorial 2 (Module 10), the mean Cactaceae crown age shifts
from `26.60 Ma` (`95%` bootstrap interval `22.87` to `28.93 Ma`) down to
`21.74 Ma` under Scheme 2 and `20.16 Ma` under Scheme 3, a `6.44 Myr`
between-scheme spread wider than the within-scheme bars drawn here.

``` r

library(treeio)

# Load summary chronogram from Module 10
chrono_file <- system.file("extdata", "phylocactus_chronogram_hpd.tree", package = "PhyloCactus")

if (file.exists(chrono_file) && nzchar(chrono_file)) {
  chrono_beast <- treeio::read.beast(chrono_file)

  constraints_csv_path <- system.file("extdata", "cactus_constraints.csv", package = "PhyloCactus")
  if (file.exists(constraints_csv_path) && nzchar(constraints_csv_path)) {
    constraints_tbl <- read_csv(constraints_csv_path, show_col_types = FALSE)
    tree_phy <- as.phylo(chrono_beast)

    if (is.null(tree_phy$node.label)) {
      tree_phy$node.label <- rep(NA_character_, tree_phy$Nnode)
    }

    CHRONO_MAIN_LAYER_SPECS <- tibble::tribble(
      ~reg_name, ~fontsize, ~barsize, ~offset, ~offset_text, ~fontface, ~sort_desc, ~angle, ~align,
      "level_4_supp", 2.5, 0.34, 0.010, 0.0038, "plain", TRUE, 0, TRUE,
      "level_3", 3.5, 0.50, 0.170, 0.0055, "bold", TRUE, 270, TRUE,
      "level_2", 4.0, 0.75, 0.220, 0.0100, "bold", TRUE, 270, TRUE,
      "level_1", 4.5, 0.85, 0.270, 0.0100, "bold", TRUE, 270, TRUE
    )

    registry_chrono <- PhyloCactus::build_annotation_registry(
      tree = tree_phy,
      constraints_tbl = constraints_tbl,
      supp_level4_min_tips = 3L
    )
    registry_chrono$level_3$label <- sub("^Core Cactoideae", "core Cactoideae", registry_chrono$level_3$label)
    registry_chrono_compact <- registry_chrono
    registry_chrono_compact$level_4_supp <- dplyr::filter(registry_chrono$level_4_supp, n_tips_target >= 10)
    registry_chrono_compact$level_4_supp$label <- sub(", ", ",\n", registry_chrono_compact$level_4_supp$label, fixed = TRUE)

    # Map ML support and constraint classes onto chronogram nodes by canonical bipartition key
    ch_df <- data.frame(node = integer(0), n_desc = integer(0), support_class = factor(character(0), levels = names(support_cols)))
    if (exists("ml_tree") && exists("constrained_df") && !is.null(constrained_df)) {
      ref_tip <- sort(tree_phy$tip.label)[1]
      canon_key <- function(s, all_tips) { if (ref_tip %in% s) s <- setdiff(all_tips, s); paste(sort(s), collapse = "|") }
      ml_sets <- ape::prop.part(ml_tree)
      ml_lab <- attr(ml_sets, "labels")
      cls_map <- constrained_df
      cls_map$key <- vapply(ml_sets, function(ix) canon_key(ml_lab[ix], ml_lab), "")[cls_map$node - ape::Ntip(ml_tree)]
      ch_nodes <- (ape::Ntip(tree_phy) + 1L):(ape::Ntip(tree_phy) + ape::Nnode(tree_phy))
      ch_desc <- lapply(ch_nodes, function(n) ape::extract.clade(tree_phy, n)$tip.label)
      ch_df <- data.frame(
        node = ch_nodes,
        n_desc = lengths(ch_desc),
        key = vapply(ch_desc, function(s) canon_key(s, tree_phy$tip.label), ""),
        stringsAsFactors = FALSE
      )
      m_idx <- match(ch_df$key, cls_map$key)
      ch_df$support_class <- ifelse(is.na(m_idx), NA_character_,
                             ifelse(cls_map$constrained[m_idx], "Fixed by constraint tree",
                             ifelse(cls_map$support[m_idx] >= 90, "FBP >= 90",
                             ifelse(cls_map$support[m_idx] >= 70, "FBP 70 to 89", "FBP < 70"))))
      ch_df$support_class <- factor(ch_df$support_class, levels = names(support_cols))
    }

    p8 <- ggtree(chrono_beast, linewidth = 0.25) %<+% ch_df +
      geom_range(range = "height_0.95_HPD", color = phylocactus_colours("neutral")[["line"]], alpha = 0.4, linewidth = 1.3) +
      geom_point(data = function(d) d[!d$isTip & !is.na(d$support_class) & d$n_desc >= 10, ],
                 aes(x = x, y = y, fill = support_class), shape = 21, colour = phylocactus_colours("neutral")[["text"]], size = 1.6, stroke = 0.25) +
      scale_fill_manual(values = support_cols, name = "Node support and constraint", drop = FALSE, na.translate = FALSE)

    p8 <- PhyloCactus::apply_clade_label_layers(p8, registry_chrono_compact, CHRONO_MAIN_LAYER_SPECS)
    cactaceae_tips <- ape::extract.clade(tree_phy, registry_chrono$level_1$node[registry_chrono$level_1$label == "Cactaceae"])$tip.label
    p8 <- PhyloCactus::add_outgroup_bar(p8, cactaceae_tips, fontsize = 2.5, barsize = 0.34, offset = 0.010, offset_text = 0.0038)

    xmax <- max(p8$data$x, na.rm = TRUE)
    epochs <- data.frame(
      name = c("Paleoc.", "Eocene", "Oligocene", "Miocene", "Plio.-Pleis."),
      a_hi = c(60.0, 56.0, 33.9, 23.03, 5.33),
      a_lo = c(56.0, 33.9, 23.03, 5.33, 0.0),
      stringsAsFactors = FALSE
    )
    epochs$xmin <- xmax - epochs$a_hi
    epochs$xmax <- xmax - epochs$a_lo
    epochs$xmid <- (epochs$xmin + epochs$xmax) / 2
    brk_age <- seq(0, 60, by = 5)

    p8 <- p8 +
      geom_rect(data = epochs, aes(xmin = xmin, xmax = xmax, ymin = -52, ymax = -14),
                fill = "white", colour = phylocactus_colours("neutral")[["text"]], linewidth = 0.28, inherit.aes = FALSE) +
      geom_text(data = epochs, aes(x = xmid, y = -33, label = name),
                size = 2.4, colour = phylocactus_colours("neutral")[["text"]], inherit.aes = FALSE) +
      scale_x_continuous(name = "Age (Ma)", breaks = xmax - brk_age, labels = brk_age, expand = expansion(mult = c(0, 0))) +
      coord_cartesian(xlim = c(xmax - 60, xmax + xmax * 0.35), ylim = c(-58, ape::Ntip(tree_phy) + 14), clip = "off") +
      theme_tree2() +
      theme(
        axis.title.x = element_text(face = "italic", margin = margin(t = 4)),
        legend.position = "bottom",
        plot.margin = margin(12, 12, 12, 12)
      )

    p8
  }
}
```

![\*\*Figure 8.\*\* Penalized-likelihood chronogram of 1,208 terminals
estimated in \`treePL\` under calibration Scheme 1 (\`ACP_root\` fixed
at \`53.22 Ma\` after Zuntini \*et al\*., 2024; Tutorial 2, Module 10),
with root height at \`57.47 Ma\` and terminal labels omitted. Node
heights equal means across 100 dated temporal bootstrap replicates
summarized in \`TreeAnnotator\`, and grey horizontal bars span \`95%\`
bootstrap age intervals (\`height_0.95_HPD\`, zero width on the fixed
ACP crown, excluding secondary calibration spread across Schemes 1 to
3). Node circles show \`Node support and constraint\` classes for clades
of 10 or more terminals, right-hand bars delimit the groups of Figure 6,
and the bottom strip shows Cenozoic epochs along \*Age (Ma)\* ticks
every \`5
Ma\`.](tutorial-3-cactus-phylogeny-visualization_files/figure-html/figure_8_chronogram-1.png)

**Figure 8.** Penalized-likelihood chronogram of 1,208 terminals
estimated in `treePL` under calibration Scheme 1 (`ACP_root` fixed at
`53.22 Ma` after Zuntini *et al*., 2024; Tutorial 2, Module 10), with
root height at `57.47 Ma` and terminal labels omitted. Node heights
equal means across 100 dated temporal bootstrap replicates summarized in
`TreeAnnotator`, and grey horizontal bars span `95%` bootstrap age
intervals (`height_0.95_HPD`, zero width on the fixed ACP crown,
excluding secondary calibration spread across Schemes 1 to 3). Node
circles show `Node support and constraint` classes for clades of 10 or
more terminals, right-hand bars delimit the groups of Figure 6, and the
bottom strip shows Cenozoic epochs along *Age (Ma)* ticks every `5 Ma`.

#### Figure 9

The `36 x 48 in` extended chronogram prints every terminal binomial
alongside its divergence time and `95%` bootstrap bar from its closest
sampled relative. Because `775` accepted Cactaceae species lack sequence
data in the supermatrix, a terminal’s subtending node equals its true
species stem age only when its extant sister species is also sampled in
the tree. Whenever the true sister is unsampled, the plotted divergence
corresponds to an older ancestor.

``` r

if (file.exists(chrono_file) && nzchar(chrono_file)) {
  CHRONO_SUPP_LAYER_SPECS <- tibble::tribble(
    ~reg_name, ~fontsize, ~barsize, ~offset, ~offset_text, ~fontface, ~sort_desc, ~angle, ~align,
    "level_4_supp", 4, 0.60, 0.030, 0.0038, "plain", TRUE, 0, TRUE,
    "level_3", 8, 0.65, 0.150, 0.0038, "bold", TRUE, 270, TRUE,
    "level_2", 9, 0.70, 0.200, 0.0100, "bold", TRUE, 270, TRUE,
    "level_1", 10, 0.80, 0.250, 0.0100, "bold", TRUE, 270, TRUE
  )

  p9_supp <- ggtree(chrono_beast, linewidth = 0.2) +
    theme_tree2() +
    geom_tiplab(aes(label = gsub("_", " ", label)), size = 0.85, fontface = "italic", align = FALSE, linetype = "solid", linesize = 0.15, colour = phylocactus_colours("neutral")[["text"]]) +
    geom_range(range = "height_0.95_HPD", color = phylocactus_colours("neutral")[["line"]], alpha = 0.4, linewidth = 0.8) +
    theme_tree()

  p9_supp <- PhyloCactus::apply_clade_label_layers(p9_supp, registry_chrono, CHRONO_SUPP_LAYER_SPECS)
  p9_supp <- PhyloCactus::add_chronogram_axis(p9_supp, tree_phy, by = 5, digits = 0L, segment_size = 10, title_margin_top = 28, bar_size = 30)
  xmax_chrono_supp <- max(p9_supp$data$x, na.rm = TRUE)
  p9_supp <- p9_supp + coord_cartesian(xlim = c(0, xmax_chrono_supp + xmax_chrono_supp * 0.30), clip = "off") + theme(plot.margin = ggplot2::margin(12, 12, 32, 12))

  ggplot2::ggsave("9_Visualization/figures/Figure_9_Chronogram_Extended.pdf", plot = p9_supp, width = 36, height = 48, limitsize = FALSE)
}
```

**Figure 9.** Full-size poster chronogram (`36 x 48 in`,
`91.4 x 121.9 cm`) corresponding to Figure 8 and saved directly to disk.
All 1,208 italicized terminal labels, `95%` bootstrap age bars across
the 100 dated temporal replicates, `5 Ma` timeline ticks and the 28
monophyletic level-4 clade bars of Figure 7 are shown.

In R,
[`treeio::write.beast()`](https://rdrr.io/pkg/treeio/man/write.beast.html)
writes `annotated_chrono` to a NEXUS chronogram file carrying both HPD
age ranges and taxonomic registry annotations for interactive viewing in
`FigTree`.

``` r

annotated_chrono <- PhyloCactus::augment_treedata_with_registry(chrono_beast, registry_chrono)
treeio::write.beast(annotated_chrono, file = "9_Visualization/figures/annotated_chronogram.tree")
```

> **Full-size chronogram exports.** Executing the chunks above writes
> `9_Visualization/figures/Figure_9_Chronogram_Extended.pdf` and
> `9_Visualization/figures/annotated_chronogram.tree` to the workspace
> directory. Pre-rendered files from the reference run are archived in
> [`extended_trees/`](https://github.com/beeamerino/PhyloCactus/tree/master/extended_trees)
> as
> [Figure_9_Chronogram_Extended.pdf](https://raw.githubusercontent.com/beeamerino/PhyloCactus/master/extended_trees/Figure_9_Chronogram_Extended.pdf)
> and
> [annotated_chronogram.tree](https://raw.githubusercontent.com/beeamerino/PhyloCactus/master/extended_trees/annotated_chronogram.tree).

#### Figure 10

Because the Caryophyllales.org checklist, the concatenated supermatrix
and the deduplicated ML tree contain different taxon subsets, Figure 10
partitions all `1,993` tracked species into four mutually exclusive
pipeline states. Those four subsets set the denominators of the
conservation plots below. Figures 11, 12 and 14 through 17 evaluate the
`1,180` ingroup species sampled and dated in the tree, whereas Figure 13
examines the `775` accepted Cactaceae species that lack sequence data.

``` r

status_labels <- c(sampled_and_dated = "Sampled and dated", unsampled_checklist_gap = "Accepted, no sequence data",
                   outgroup_reference = "Outgroup", sequenced_collapsed_duplicate = "Identical sequence, removed")
plot_status <- species_summary_iucn %>%
  count(status_pipeline) %>%
  mutate(status = dplyr::coalesce(status_labels[status_pipeline], status_pipeline))
p10 <- ggplot(plot_status, aes(x = reorder(status, n), y = n)) +
  geom_col(fill = phylocactus_colours("neutral")[["mark"]], width = 0.7) +
  coord_flip() +
  geom_text(aes(label = scales::comma(n)), hjust = -0.15, size = 3.8, color = phylocactus_colours("neutral")[["text"]]) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_phylocactus(base_size = 12) +
  labs(x = NULL, y = "Number of species")
p10
```

![\*\*Figure 10.\*\* Partition of the 1,993 tracked species into sampled
and dated ingroup terminals (1,180), unsequenced accepted ingroup
species (775), Portulacineae outgroups (28), and sequenced ingroup
duplicates collapsed by \`RAxML-NG\`
(10).](tutorial-3-cactus-phylogeny-visualization_files/figure-html/figure_10_species_composition-1.png)

**Figure 10.** Partition of the 1,993 tracked species into sampled and
dated ingroup terminals (1,180), unsequenced accepted ingroup species
(775), Portulacineae outgroups (28), and sequenced ingroup duplicates
collapsed by `RAxML-NG` (10).

#### Figure 11

Among the `1,180` ingroup species placed in the phylogeny, `839` carry a
current IUCN Red List assessment (`341` lack an assessment), and `221`
of those `839` assessed species (`26.3%`) fall in threatened categories
(`CR`, `EN` or `VU`). By comparison, among the `775` unsequenced
checklist species, `265` carry an active Red List category (excluding
one `Not Evaluated` record) and `102` (`38.5%`) are threatened.
Threatened cacti therefore account for a higher proportion of assessed
species missing from GenBank than of assessed species included in the
tree, while the conservation status of the `509` unassessed and
unsequenced species remains undocumented.

``` r

if (any(species_summary_iucn$iucn_found, na.rm = TRUE)) {
  TABLE_iucn_categories <- species_summary_iucn %>%
    filter(iucn_found == TRUE, in_ml_tree == TRUE, is_ingroup == TRUE) %>%
    count(iucn_category, iucn_category_name, sort = TRUE)

  p11 <- ggplot(TABLE_iucn_categories, aes(x = reorder(iucn_category, n), y = n, fill = iucn_category)) +
    PhyloCactus::scale_fill_iucn(name = "IUCN category") +
    geom_col(width = 0.7) +
    theme_phylocactus(base_size = 12) +
    theme(legend.position = "none") +
    labs(x = "IUCN category", y = "Number of species")
  p11
}
```

![\*\*Figure 11.\*\* IUCN Red List distribution across the 839 assessed
ingroup species in the ML tree (excluding 341 unassessed ingroup
terminals), shaded in official IUCN colours. Counts comprise \`LC\`
(532), \`EN\` (94), \`VU\` (76), \`CR\` (51), \`DD\` (51) and \`NT\`
(35).](tutorial-3-cactus-phylogeny-visualization_files/figure-html/figure_11_iucn_categories-1.png)

**Figure 11.** IUCN Red List distribution across the 839 assessed
ingroup species in the ML tree (excluding 341 unassessed ingroup
terminals), shaded in official IUCN colours. Counts comprise `LC` (532),
`EN` (94), `VU` (76), `CR` (51), `DD` (51) and `NT` (35).

#### Figure 12

If micro-endemic or endangered cacti are collected and sequenced across
fewer genetic projects than widespread species, threatened terminals
inside the tree could suffer lower locus completeness and weaker nodal
support. Across the `839` assessed ingroup terminals in Figure 12,
however, median coverage sits at three loci (`23.1%`) in `EN`, `VU` and
`DD` and four loci (`30.8%`) in `CR`, `NT` and `LC`, with broad
interquartile overlap from `7.7%` to `61.5%` (`1` to `8` loci). Once a
cactus species enters GenBank at all, its locus completeness shows no
systematic decline with extinction risk.

``` r

if (any(species_summary_iucn$iucn_found, na.rm = TRUE)) {
  fig12_data <- species_summary_iucn %>%
    filter(status_pipeline == "sampled_and_dated",
           iucn_found == TRUE,
           !is.na(iucn_category))
  p12 <- ggplot(
    fig12_data,
    aes(x = iucn_category, y = pct_markers, fill = iucn_category)
  ) +
    geom_violin(trim = TRUE, alpha = 0.5) +
    geom_boxplot(width = 0.2, outlier.size = 0.6, alpha = 0.8) +
    PhyloCactus::scale_fill_iucn(name = "IUCN category") +
    theme_phylocactus(base_size = 12) +
    theme(legend.position = "none") +
    labs(x = "IUCN category", y = "Locus completeness (%)")
  p12
}
```

![\*\*Figure 12.\*\* Locus completeness (percentage of the 13
supermatrix loci present) across the 839 IUCN-assessed ingroup terminals
of the chronogram grouped by Red List category (\`CR\` 51, \`DD\` 51,
\`EN\` 94, \`LC\` 532, \`NT\` 35, \`VU\` 76). Kernel density violins are
trimmed to the observed range (\`7.7%\` to \`61.5%\`, \`1\` to \`8\`
loci), internal boxes display medians and interquartile ranges
(\`IQR\`), and whiskers extend to \`1.5 x
IQR\`.](tutorial-3-cactus-phylogeny-visualization_files/figure-html/figure_12_completeness_vs_iucn-1.png)

**Figure 12.** Locus completeness (percentage of the 13 supermatrix loci
present) across the 839 IUCN-assessed ingroup terminals of the
chronogram grouped by Red List category (`CR` 51, `DD` 51, `EN` 94, `LC`
532, `NT` 35, `VU` 76). Kernel density violins are trimmed to the
observed range (`7.7%` to `61.5%`, `1` to `8` loci), internal boxes
display medians and interquartile ranges (`IQR`), and whiskers extend to
`1.5 x IQR`.

#### Figure 13

The `102` threatened Cactaceae species (`CR`, `EN` or `VU`) that lack
curated GenBank sequences cluster unevenly across `31` genera rather
than scattering randomly across the family
(`TABLE_conservation_prioritization_gaps.csv`). South American and
eastern Brazilian genera show the largest deficits, led by *Parodia*
(`18` unsequenced threatened species, including `8` `CR`), *Melocactus*
(`14`), *Coleocephalocereus* (`7`) and *Discocactus* (`7`). In addition,
all four unsequenced threatened species of *Frailea* and both of
*Pilosocereus* are classified as `EN`.

``` r

plot_gaps_genus <- TABLE_conservation_prioritization_gaps %>%
  count(genus, iucn_category) %>%
  mutate(iucn_category = factor(iucn_category, levels = c("CR", "EN", "VU")))

# Genera with two or more threatened species without sequence data
top_gap_genera <- TABLE_conservation_prioritization_gaps %>%
  count(genus, sort = TRUE) %>%
  filter(n >= 2) %>%
  pull(genus)

p13 <- ggplot(plot_gaps_genus %>% filter(genus %in% top_gap_genera),
              aes(x = factor(genus, levels = rev(top_gap_genera)), y = n, fill = iucn_category)) +
  geom_col(width = 0.7) +
  coord_flip() +
  PhyloCactus::scale_fill_iucn(name = "IUCN category") +
  theme_phylocactus(base_size = 12) +
  theme(axis.text.y = element_text(face = "italic")) +
  labs(x = "Genus", y = "Number of species")
p13
```

![\*\*Figure 13.\*\* Threatened Cactaceae species (\`CR\`, \`EN\`,
\`VU\`) lacking public DNA sequences across the 18 genera with two or
more unsequenced threatened species (\`89\` of \`102\` priority gap
species across \`31\` genera; \`CR\` 28, \`EN\` 49, \`VU\`
25).](tutorial-3-cactus-phylogeny-visualization_files/figure-html/figure_13_conservation_prioritization_gaps-1.png)

**Figure 13.** Threatened Cactaceae species (`CR`, `EN`, `VU`) lacking
public DNA sequences across the 18 genera with two or more unsequenced
threatened species (`89` of `102` priority gap species across `31`
genera; `CR` 28, `EN` 49, `VU` 25).

#### Figure 14

Species restricted to a single country depend entirely on national
legislation and protected-area networks for in situ survival. Across the
`633` country-endemic ingroup terminals present in the tree, Mexico
harbours `310` sampled endemics (nearly half the total), followed by
Brazil, Chile, Argentina and Peru with `51` to `95` each and `11`
additional countries with `20` or fewer. Those totals combine the
Mesoamerican and Andean centres of cactus endemism with uneven GenBank
sequencing across national floras.

``` r

if (nrow(iucn_endemic_by_country) > 0) {
  plot_data_endemism <- iucn_endemic_by_country %>%
    group_by(country) %>%
    summarise(n = sum(n)) %>%
    arrange(desc(n))

  p14 <- ggplot(plot_data_endemism, aes(x = factor(country, levels = rev(country)), y = n)) +
    geom_col(fill = phylocactus_colours("neutral")[["mark"]], width = 0.7) +
    coord_flip() +
    theme_phylocactus(base_size = 12) +
    labs(x = "Country", y = "Number of endemic species")
  p14
}
```

![\*\*Figure 14.\*\* Distribution of the 633 single-country endemic
ingroup species sampled in the ML tree across all 16 countries with at
least one sampled endemic cactus on the IUCN Red
List.](tutorial-3-cactus-phylogeny-visualization_files/figure-html/figure_14_endemism_by_country-1.png)

**Figure 14.** Distribution of the 633 single-country endemic ingroup
species sampled in the ML tree across all 16 countries with at least one
sampled endemic cactus on the IUCN Red List.

#### Figure 15

Extinction risk among sampled national endemics differs sharply across
major diversity centres rather than tracking total endemic richness. In
Chile, `42` of `59` sampled endemic cacti (`71.2%`) are threatened
(`CR`, `EN` or `VU`), far exceeding the threatened proportions among
sampled endemics in Mexico (`86` of `310`, `27.7%`) and Argentina (`7`
of `54`, `13.0%`).

``` r

if (nrow(iucn_endemic_by_country) > 0) {
  top_countries <- plot_data_endemism$country
  plot_iucn_country <- iucn_endemic_by_country %>%
    filter(country %in% top_countries) %>%
    select(country, iucn_category, n)

  if (nrow(plot_iucn_country) > 0) {
    p15 <- ggplot(plot_iucn_country, aes(x = factor(country, levels = rev(top_countries)), y = n, fill = iucn_category)) +
      geom_col(width = 0.7) +
      coord_flip() +
      PhyloCactus::scale_fill_iucn(name = "IUCN category") +
      theme_phylocactus(base_size = 12) +
      labs(x = "Country", y = "Number of endemic species")
    p15
  }
}
```

![\*\*Figure 15.\*\* Breakdown of the 633 sampled country-endemic
Cactaceae species of Figure 14 by IUCN Red List category across 16
countries (\`CR\` 51, \`EN\` 90, \`VU\` 64, \`NT\` 32, \`LC\` 350,
\`DD\`
46).](tutorial-3-cactus-phylogeny-visualization_files/figure-html/figure_15_iucn_by_country-1.png)

**Figure 15.** Breakdown of the 633 sampled country-endemic Cactaceae
species of Figure 14 by IUCN Red List category across 16 countries (`CR`
51, `EN` 90, `VU` 64, `NT` 32, `LC` 350, `DD` 46).

#### Figure 16

IUCN threat classifications identify the proximate anthropogenic
pressures driving the Red List categories of Figure 11. Direct plant
collection (`Intentional use: species is the target`, recorded for `231`
sampled species) ranks as the single most frequent pressure across
Cactaceae, followed by six land-conversion classes spanning smallholder
livestock ranching and farming, urban housing expansion, mining and
quarrying, agro-industrial cropping and nomadic grazing. Because counts
reflect only pressures explicitly coded in published assessments, low
bar counts can reflect incomplete threat documentation as well as lower
exposure.

``` r

if (any(iucn_classes$field == "threat")) {
  plot_threats <- iucn_classes %>%
    filter(field == "threat") %>%
    select(class, n) %>%
    arrange(desc(n)) %>%
    slice_max(n, n = 15)

  if (nrow(plot_threats) > 0) {
    p16 <- ggplot(plot_threats, aes(x = reorder(class, n), y = n)) +
      geom_col(fill = phylocactus_colours("neutral")[["mark"]], width = 0.7) +
      coord_flip() +
      theme_phylocactus(base_size = 12) +
      labs(x = "Threat class", y = "Number of species")
    p16
  }
}
```

![\*\*Figure 16.\*\* Frequency of the 15 most common IUCN threat classes
across the 584 ingroup tree species with at least one documented threat
(out of 47 total classes recorded across 1,180 sampled ingroup species).
Each species is counted once per finest-level IUCN Threats
Classification Scheme label in its assessment (pooling identical
third-level labels such as \`Named species\` across \`8.1.2\`, \`8.2.2\`
and
\`8.4.2\`).](tutorial-3-cactus-phylogeny-visualization_files/figure-html/figure_16_threats-1.png)

**Figure 16.** Frequency of the 15 most common IUCN threat classes
across the 584 ingroup tree species with at least one documented threat
(out of 47 total classes recorded across 1,180 sampled ingroup species).
Each species is counted once per finest-level IUCN Threats
Classification Scheme label in its assessment (pooling identical
third-level labels such as `Named species` across `8.1.2`, `8.2.2` and
`8.4.2`).

#### Figure 17

Across the `839` assessed ingroup terminals, IUCN habitat records
concentrate overwhelmingly in subtropical and tropical dry shrubland
(`401` species), subtropical and tropical dry forest (`216` species) and
rocky outcrops (`96` species). Because individual species often span
multiple first- or second-level IUCN habitat categories, bar totals sum
above `839`. To evaluate how the topological structure of this
1,208-terminal phylogeny compares against five published trees across
shared taxon sets, continue to [Tutorial 4: Phylogenetic validation and
comparative
analyses](https://beeamerino.github.io/PhyloCactus/articles/tutorial-4-cactus-phylogeny-validation.html).

``` r

if (any(iucn_classes$field == "habitat")) {
  plot_habitats <- iucn_classes %>%
    filter(field == "habitat") %>%
    select(class, n) %>%
    arrange(desc(n)) %>%
    slice_max(n, n = 15)

  if (nrow(plot_habitats) > 0) {
    p17 <- ggplot(plot_habitats, aes(x = reorder(class, n), y = n)) +
      geom_col(fill = phylocactus_colours("neutral")[["mark"]], width = 0.7) +
      coord_flip() +
      theme_phylocactus(base_size = 12) +
      labs(x = "Habitat class", y = "Number of species")
    p17
  }
}
```

![\*\*Figure 17.\*\* Frequency of the 15 most common IUCN habitat
classes recorded across all 839 assessed ingroup species in the ML tree
(out of 31 recorded first- and second-level IUCN Habitats Classification
Scheme classes, counting each species once per class listed in its
assessment).](tutorial-3-cactus-phylogeny-visualization_files/figure-html/figure_17_habitats-1.png)

**Figure 17.** Frequency of the 15 most common IUCN habitat classes
recorded across all 839 assessed ingroup species in the ML tree (out of
31 recorded first- and second-level IUCN Habitats Classification Scheme
classes, counting each species once per class listed in its assessment).

## References

- Gearty & Chamberlain, 2025. rredlist: ‘IUCN’ Red List Client. *R
  package version 1.1.1*.
  <https://doi.org/10.32614/CRAN.package.rredlist>
- Goettsch *et al*., 2015. High proportion of cactus species threatened
  with extinction. *Nature Plants*, 1(10), 15142.
  <https://doi.org/10.1038/nplants.2015.142>
- Guerrero *et al*., 2019. Phylogenetic relationships and evolutionary
  trends in the cactus family. *Journal of Heredity*, 110(1), 4–21.
  <https://doi.org/10.1093/jhered/esy064>
- Isaac *et al*., 2007. Mammals on the EDGE: conservation priorities
  based on threat and phylogeny. *PLoS ONE*, 2(3), e296.
  <https://doi.org/10.1371/journal.pone.0000296>
- IUCN, 2026. *The IUCN Red List of Threatened Species*. Version 2026-1.
  Accessed 2026-10-15. <https://www.iucnredlist.org>
- Korotkova *et al*., 2021. Cactaceae at Caryophyllales.org – a dynamic
  online species-level taxonomic backbone for the family. *Willdenowia*,
  51(2), 251–270. <https://doi.org/10.3372/wi.51.51208>
- Yu *et al*., 2017. ggtree: an R package for visualization and
  annotation of phylogenetic trees with their covariates and other
  associated data. *Methods in Ecology and Evolution*, 8(1), 28–36.
  <https://doi.org/10.1111/2041-210X.12628>
- Zuntini *et al*., 2024. Phylogenomics and the rise of the angiosperms.
  *Nature*, 629(8013), 843–850.
  <https://doi.org/10.1038/s41586-024-07324-0>
