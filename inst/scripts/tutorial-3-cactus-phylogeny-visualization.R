# -------------------------------------------------------------
# PhyloCactus 0.5.10: Tutorial 3 - Stage 3, Modules 11 and 12: Visualization and metadata integration
# -------------------------------------------------------------
# Modules 11 and 12: taxonomic reconciliation, IUCN metadata, and figures.
# Requires the outputs of Tutorials 1 and 2 (Modules 1 to 10). The working
# directory must be the tutorial folder.
# -------------------------------------------------------------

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
library(ggtree)
library(ape)
library(treeio)

tutorial_dir <- "~/Desktop/PhyloCactus_Tutorial"
setwd(tutorial_dir)

# ============================================================
# Module 11: taxonomic reconciliation and IUCN metadata enrichment
# ============================================================
cat("\n=======================================================\n")
cat("Module 11: taxonomic reconciliation and IUCN metadata\n")
cat("=======================================================\n")

# Create Output Directory
dir.create("9_Visualization/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("9_Visualization/tables", showWarnings = FALSE, recursive = TRUE)

# ============================================================
# INPUT FILES (Referenced from tutorial root paths)
# ============================================================
species_file <- "6_Concatenated/final_tables/TABLE_final_species_alignment_summary.csv"
output_file <- "9_Visualization/tables/TABLE_species_all_data.csv"
# Version of the Red List and date of access of the assessments in output_file (reference run:
# 2026-1, 2026-10-15). A new extraction below sets them from rredlist::rl_version() and today.
iucn_redlist_version <- "2026-1"
iucn_access_date <- "2026-10-15"
prioritization_file <- "9_Visualization/tables/TABLE_conservation_prioritization_gaps.csv"
marker_stats_file <- "6_Concatenated/final_tables/TABLE_marker_statistics.csv"
marker_ranges_file <- "6_Concatenated/final_tables/TABLE_marker_ranges.tsv"

# Canonical inputs that do not change across runs
# The checklist (Korotkova et al. 2021) is read from the local path in PHYLOCACTUS_CHECKLIST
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

message("Reading accepted checklist (Caryophyllales.org)...")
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

message("Reading phylogeny tree tips...")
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

message("Reconciling taxonomy, sequences, and phylogenetic tips...")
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
  iucn_redlist_version <- rredlist::rl_version()
  iucn_access_date <- format(Sys.Date())
}

# ============================================================
# CONSERVATION PRIORITIZATION: THREATENED UNSAMPLED GAPS
# ============================================================
message("Generating conservation prioritization table for unsampled gaps...")
TABLE_conservation_prioritization_gaps <- species_summary_iucn %>%
  filter(status_pipeline == "unsampled_checklist_gap", iucn_category %in% c("CR", "EN", "VU")) %>%
  mutate(genus = stringr::str_extract(species, "^[A-Za-z]+")) %>%
  select(species, species_clean, genus, iucn_category, iucn_category_name,
         iucn_criteria, iucn_population_trend, iucn_locations, iucn_endemic_locations,
         iucn_is_endemic, checklist_author, checklist_uuid) %>%
  arrange(factor(iucn_category, levels = c("CR", "EN", "VU")), genus, species)

write_csv(TABLE_conservation_prioritization_gaps, prioritization_file)
message("Conservation prioritization table written with ", nrow(TABLE_conservation_prioritization_gaps), " priority taxa.")

# Endemic ingroup species in the tree with their countries (a table of this run, not distributed)
TABLE_endemic_species <- species_summary_iucn %>%
  filter(iucn_is_endemic == TRUE, in_ml_tree == TRUE, is_ingroup == TRUE) %>%
  select(species, iucn_category, iucn_endemic_locations)
write_csv(TABLE_endemic_species, "9_Visualization/tables/TABLE_endemic_species.csv")

# ============================================================
# CATEGORY OF EACH SPECIES AND COUNTS (the tables the package distributes)
# ============================================================
# The assessments are Red List Data and stay on this machine (IUCN Red List Terms of Use v3.1,
# section 4). The registry keeps the category of each species (section 3); endemism, threats and
# habitats are counted. Figures 14 to 17 and the endemism row of Table 1 are drawn from the counts.
iucn_tables <- summarise_iucn_registry(output_file,
                                       redlist_version = iucn_redlist_version,
                                       access_date = iucn_access_date,
                                       output_dir = "9_Visualization/tables")
iucn_endemic_by_country <- iucn_tables$endemic_by_country
iucn_classes <- iucn_tables$classes

# ============================================================
# LOAD DATA FOR FIGURES
# ============================================================
plastid_loci_11 <- c("atpB_rbcL", "matK", "ndhF_rpl32", "psbA_trnH", "psbE_petL",
                     "rbcL", "rpL16", "rpl32_trnL", "trnL_trnF", "trnQ_rps16", "trnS_trnG")
nuclear_loci_2 <- c("ITS", "pepC_like")
canonical_loci_13 <- c(plastid_loci_11, nuclear_loci_2)

locus_parse_str <- function(x) {
  disp <- gsub("_", "-", as.character(x))
  ifelse(disp == "ITS", "\"ITS\"", paste0("italic(\"", disp, "\")"))
}
locus_expr <- function(x) parse(text = locus_parse_str(x))

marker_stats <- read_csv(marker_stats_file, show_col_types = FALSE)
marker_ranges <- read_tsv(marker_ranges_file, show_col_types = FALSE)
marker_cols <- intersect(canonical_loci_13, names(species_summary_iucn))

# ============================================================
# DATASET SUMMARY TABLE
# ============================================================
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
write_csv(TABLE_dataset_summary, "9_Visualization/tables/TABLE_dataset_summary.csv")

# Theme and colours of every figure: theme_phylocactus() and phylocactus_colours() of the package

# ============================================================
# Module 12: figures and summary tables
# ============================================================

# -------------------------------------------------------------
# Part 1: Molecular dataset (Figures 1 to 3)
# -------------------------------------------------------------
# FIGURE 1: Locus Coverage Across Species
message("Rendering Figure 1 (Locus Coverage)...")
p1 <- ggplot(marker_stats, aes(x = reorder(marker, n_taxa), y = n_taxa)) +
  geom_col(fill = phylocactus_colours("neutral")[["mark"]], width = 0.7) +
  coord_flip() +
  scale_x_discrete(labels = locus_expr) +
  theme_phylocactus(base_size = 12) +
  labs(x = "Locus", y = "Number of species")
ggsave("9_Visualization/figures/Figure_1_marker_coverage.pdf", p1, width = 7, height = 5)

# FIGURE 2: Distribution of Locus Completeness
message("Rendering Figure 2 (Locus Completeness)...")
if ("retained_markers" %in% names(species_summary_iucn)) {
  p2 <- ggplot(species_summary_iucn %>% filter(in_ml_tree == TRUE), aes(x = retained_markers)) +
    geom_histogram(binwidth = 1, fill = phylocactus_colours("neutral")[["mark"]], color = "white") +
    scale_x_continuous(breaks = seq(1, 13, 1)) +
    theme_phylocactus(base_size = 12) +
    labs(x = "Number of loci", y = "Number of species")
  ggsave("9_Visualization/figures/Figure_2_marker_completeness.pdf", p2, width = 7, height = 5)
}

# FIGURE 3: Locus Presence Heatmap
message("Rendering Figure 3 (Locus Presence Heatmap)...")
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
ggsave("9_Visualization/figures/Figure_3_marker_heatmap.pdf", p3, width = 8, height = 14)

# -------------------------------------------------------------
# Part 2: Supermatrix (Figures 4 and 5)
# -------------------------------------------------------------
# FIGURE 4: Supermatrix Structure
message("Rendering Figure 4 (Supermatrix Structure)...")
if (exists("marker_ranges") && nrow(marker_ranges) > 0) {
  marker_ranges <- marker_ranges %>%
    mutate(
      length = end - start + 1,
      marker_f = factor(marker, levels = rev(canonical_loci_13))
    )
  p4 <- ggplot(marker_ranges) +
    geom_segment(aes(x = start, xend = end, y = marker_f, yend = marker_f),
                 linewidth = 6, color = phylocactus_colours("neutral")[["mark"]]) +
    scale_y_discrete(labels = locus_expr) +
    theme_phylocactus(base_size = 12) +
    labs(x = "Alignment position (bp)", y = "Locus")
  ggsave("9_Visualization/figures/Figure_4_supermatrix_structure.pdf", p4, width = 10, height = 5)
}

# FIGURE 5: Locus Informativeness
message("Rendering Figure 5 (Locus Informativeness)...")
if ("parsimony_informative" %in% names(marker_stats)) {
  p5 <- ggplot(marker_stats, aes(x = alignment_length, y = parsimony_informative)) +
    geom_point(size = 3.5, color = phylocactus_colours("neutral")[["mark"]]) +
    ggrepel::geom_text_repel(aes(label = locus_parse_str(marker)), parse = TRUE, size = 3.2,
                             color = phylocactus_colours("neutral")[["text"]],
                             min.segment.length = 0, seed = 1) +
    theme_phylocactus(base_size = 12) +
    labs(x = "Aligned length (bp)", y = "Parsimony-informative sites")
  ggsave("9_Visualization/figures/Figure_5_marker_informativeness.pdf", p5, width = 7, height = 5)
}

# -------------------------------------------------------------
# Part 3: Tree and chronogram (Figures 6 to 9)
# -------------------------------------------------------------
sup_pal <- phylocactus_colours("support")
support_cols <- c(
  "FBP >= 90" = sup_pal[[">= 90"]],
  "FBP 70 to 89" = sup_pal[["70-89"]],
  "FBP < 70" = sup_pal[["< 70"]],
  "Fixed by constraint tree" = sup_pal[["Constrained"]]
)

# FIGURE 6: ML Tree with FBP Bootstrap Proportions
message("Rendering Figure 6 (ML tree with FBP bootstrap proportions)...")
if (file.exists(supp_tree_file)) {
  ml_tree <- ape::read.tree(supp_tree_file)
  ml_tree <- ape::ladderize(ml_tree)
  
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
    # A group is labelled only when it is monophyletic in the tree.
    registry_compact <- registry
    registry_compact$level_4_supp <- dplyr::filter(registry$level_4_supp, n_tips_target >= 10)
    # A label of two names goes on two lines, so that it clears the bar of level 3
    registry_compact$level_4_supp$label <- sub(", ", ",\n", registry_compact$level_4_supp$label, fixed = TRUE)

    max_raw <- max(suppressWarnings(as.numeric(ml_tree$node.label)), na.rm = TRUE)
    is_proportion <- !is.na(max_raw) && max_raw <= 1.0

    # Nodes fixed by the constraint tree (cactus_constraints.tree) carry no
    # empirical FBP value and are labeled as Fixed by constraint tree
    constraint_tree_file <- file.path(tutorial_dir, "7_Phylogenetics/cactus_constraints.tree")
    if (!file.exists(constraint_tree_file)) {
      constraint_tree_file <- system.file("extdata", "phylocactus_constraint_tree.tree", package = "PhyloCactus")
    }
    constrained_nodes_vec <- integer(0)
    constrained_df <- NULL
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
          is.na(pct_val) ~ NA_character_,  # the basal node of the unrooted tree has no FBP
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
    # The outgroup is not a clade of the tree: a bar over its terminals, aligned with the level-4 bars
    cactaceae_tips <- ape::extract.clade(ml_tree, registry$level_1$node[registry$level_1$label == "Cactaceae"])$tip.label
    p6 <- PhyloCactus::add_outgroup_bar(p6, cactaceae_tips, fontsize = 2.5, barsize = 0.34, offset = 0.010, offset_text = 0.0038)
    xmax <- max(p6$data$x, na.rm = TRUE)
    p6 <- p6 + coord_cartesian(xlim = c(0, xmax + xmax * 0.35), clip = "off") + theme(plot.margin = margin(12, 12, 12, 12))

    ggsave("9_Visualization/figures/Figure_6_ML_Tree.pdf", p6, width = 8.5, height = 11)

    # FIGURE 7: Full-size ML tree (36 x 48 in)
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
    p7_supp <- p7_supp + coord_cartesian(xlim = c(0, xmax_supp + xmax_supp * 0.30), clip = "off") + theme(plot.margin = margin(12, 12, 12, 12))
    ggsave("9_Visualization/figures/Figure_7_ML_Tree_Extended.pdf", p7_supp, width = 36, height = 48)

    annotated_treedata <- PhyloCactus::augment_treedata_with_registry(ml_tree_plot, registry)
    treeio::write.beast(annotated_treedata, file = "9_Visualization/figures/annotated_ml_tree.tree")
  }
}

# FIGURE 8: Time-Calibrated Chronogram with the 95% intervals of the dated bootstrap replicates
message("Rendering Figure 8 (Chronogram)...")
if (file.exists(chrono_file)) {
  chrono_beast <- treeio::read.beast(chrono_file)
  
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
      
    ggsave("9_Visualization/figures/Figure_8_Chronogram.pdf", p8, width = 8.5, height = 11)

    # FIGURE 9: Full-size chronogram (36 x 48 in)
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
      geom_range(range = 'height_0.95_HPD', color = phylocactus_colours("neutral")[["line"]], alpha = 0.4, linewidth = 0.8) +
      theme_tree()
    p9_supp <- PhyloCactus::apply_clade_label_layers(p9_supp, registry_chrono, CHRONO_SUPP_LAYER_SPECS)
    p9_supp <- PhyloCactus::add_chronogram_axis(p9_supp, tree_phy, by = 5, digits = 0L, segment_size = 10, title_margin_top = 28, bar_size = 30)
    xmax_chrono_supp <- max(p9_supp$data$x, na.rm = TRUE)
    p9_supp <- p9_supp + coord_cartesian(xlim = c(0, xmax_chrono_supp + xmax_chrono_supp * 0.30), clip = "off") + theme(plot.margin = margin(12, 12, 32, 12))
    ggsave("9_Visualization/figures/Figure_9_Chronogram_Extended.pdf", p9_supp, width = 36, height = 48)

    annotated_chrono <- PhyloCactus::augment_treedata_with_registry(chrono_beast, registry_chrono)
    treeio::write.beast(annotated_chrono, file = "9_Visualization/figures/annotated_chronogram.tree")
  }
}

# -------------------------------------------------------------
# Part 4: Species accounting (Figure 10)
# -------------------------------------------------------------
# FIGURE 10: Species Composition by Pipeline Status
message("Rendering Figure 10 (Species Composition across Pipeline)...")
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
ggsave("9_Visualization/figures/Figure_10_species_composition.pdf", p10, width = 7, height = 4.5)

# -------------------------------------------------------------
# Part 5: Conservation (Figures 11 to 17)
# -------------------------------------------------------------
if (any(species_summary_iucn$iucn_found, na.rm = TRUE)) {
  TABLE_iucn_categories <- species_summary_iucn %>%
    filter(iucn_found == TRUE, in_ml_tree == TRUE, is_ingroup == TRUE) %>%
    count(iucn_category, iucn_category_name, sort = TRUE)
  write_csv(TABLE_iucn_categories, "9_Visualization/tables/TABLE_iucn_categories.csv")
    
  # FIGURE 11: IUCN Categories
  message("Rendering Figure 11 (IUCN Categories)...")
  p11 <- ggplot(TABLE_iucn_categories, aes(x = reorder(iucn_category, n), y = n, fill = iucn_category)) +
    PhyloCactus::scale_fill_iucn(name = "IUCN category") +
    geom_col(width = 0.7) +
    theme_phylocactus(base_size = 12) +
    theme(legend.position = "none") +
    labs(x = "IUCN category", y = "Number of species")
  ggsave("9_Visualization/figures/Figure_11_iucn_categories.pdf", p11, width = 6, height = 4)
    
  # FIGURE 12: Completeness vs IUCN
  message("Rendering Figure 12 (Completeness vs IUCN)...")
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
  suppressWarnings(ggsave("9_Visualization/figures/Figure_12_completeness_vs_iucn.pdf", p12, width = 7, height = 5))

  # FIGURE 13: Threatened species without sequence data by genus
  message("Rendering Figure 13 (Conservation Prioritization Gaps)...")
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
  ggsave("9_Visualization/figures/Figure_13_conservation_prioritization_gaps.pdf", p13, width = 7, height = 5)
    
  # FIGURE 14: Endemism by Country
  message("Rendering Figure 14 (Endemism by Country)...")
  plot_data_endemism <- iucn_endemic_by_country %>%
    group_by(country) %>%
    summarise(n = sum(n)) %>%
    arrange(desc(n))

  p14 <- ggplot(plot_data_endemism, aes(x = factor(country, levels = rev(country)), y = n)) +
    geom_col(fill = phylocactus_colours("neutral")[["mark"]], width = 0.7) +
    coord_flip() +
    theme_phylocactus(base_size = 12) +
    labs(x = "Country", y = "Number of endemic species")
  ggsave("9_Visualization/figures/Figure_14_endemism_by_country.pdf", p14, width = 8, height = 6)
  
  # FIGURE 15: IUCN Categories by Country (Endemic)
  message("Rendering Figure 15 (IUCN Categories by Country)...")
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
    ggsave("9_Visualization/figures/Figure_15_iucn_categories_by_country.pdf", p15, width = 8, height = 6)
  }

  # FIGURE 16: The 15 most frequent threat classes
  message("Rendering Figure 16 (threat classes)...")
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
    ggsave("9_Visualization/figures/Figure_16_common_threats.pdf", p16, width = 9, height = 6)
  }
    
  # FIGURE 17: The 15 most frequent habitat classes
  message("Rendering Figure 17 (habitat classes)...")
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
    ggsave("9_Visualization/figures/Figure_17_common_habitats.pdf", p17, width = 9, height = 6)
  }
}

message("Visualization pipeline completed successfully (Figures 1 to 17 generated).")
