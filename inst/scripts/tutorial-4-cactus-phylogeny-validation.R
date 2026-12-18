# -------------------------------------------------------------
# PhyloCactus 0.5.10: Tutorial 4 - Stage 4, Module 13: Phylogenetic validation and comparative analyses
# -------------------------------------------------------------
# Module 13: comparison of the ML chronogram with published trees of Cactaceae.
# -------------------------------------------------------------
library(PhyloCactus)
library(ape)
library(stringr)
library(readr)
library(dplyr)

# -------------------------------------------------------------
# Setup: creating a clean workspace
# -------------------------------------------------------------
tutorial_dir <- "~/Desktop/PhyloCactus_Tutorial"
dir.create(tutorial_dir, showWarnings = FALSE)
setwd(tutorial_dir)

# Create validation directories
dir.create("10_Validation/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("10_Validation/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("10_Validation/trees", recursive = TRUE, showWarnings = FALSE)
dir.create("10_Validation/logs", recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------
# Published Trees and Optional ASTRAL-III Re-inference
# -------------------------------------------------------------
# The five published trees (Amaral et al. 2022, Zuntini et al. 2024, de Vos et al. 2025,
# Thompson et al. 2026 and Carruthers et al. 2026) are not distributed with the package. Obtain each
# from its source (table in Tutorial 4), save the five in one folder and set its path in ~/.Renviron:
# - PHYLOCACTUS_REFERENCE_TREES="/path/to/reference_trees", holding
#   reference_amaral_2022.tree      Amaral et al. 2022: dataset+tree_80MD/Tree_80MD.tre of
#                                   https://doi.org/10.6084/m9.figshare.17057816
#                                   (md5 185926b62a0a01b3187750e664e0fcf7, CC BY 4.0)
#   reference_zuntini_2024.tree     Zuntini et al. 2024: treeoflife.all_support_values.4.0.tree of the Kew
#                                   Tree of Life, release 4.0 (sftp.kew.org, pub/treeoflife), pruned to
#                                   its Cactaceae as Tutorial 4 shows (md5 of the reference run's file
#                                   319e6985225858b836ab2ff37054b3e5, CC BY 4.0)
#   reference_devos_2025_astral.tree  de Vos et al. 2025: QC.Species_tree_astral.tree of Online Resource 4,
#                                   doi:10.1007/s00606-025-01948-z (md5 5ceb901a0555521da1a14f0815787362, CC BY 4.0)
#   reference_thompson_2026.tree    Thompson et al. 2026: CactEcoDB_phylogeny_V2.tre of
#                                   https://doi.org/10.6084/m9.figshare.30940019 (and https://github.com/jamie-thompson/CactEcoDB)
#                                   (md5 3862cc0b2b58fc6d1651969db4707bb1, CC BY 4.0)
#   reference_carruthers_2026.tree  Carruthers et al. 2026: best.tre_dated of https://doi.org/10.17605/OSF.IO/9TBHA
#                                   (md5 8bc0675dc015668dd04cf6d4460ae67f), pruned to its Cactaceae and
#                                   its labels reduced to Genus_species as Tutorial 4 shows (md5 of the
#                                   reference run's file cdb7218a73ae92c868ae837d18c3256f, CC0 1.0)
# - PHYLOCACTUS_CHECKLIST, the checklist of Korotkova et al. (2021) (Tutorial 1).
# Re-estimating the de Vos et al. (2025) species tree from its gene trees requires ASTRAL-III and Java:
# - Set ASTRAL_PATH in ~/.Renviron (e.g., ASTRAL_PATH="/path/to/astral.5.7.8.jar")
# - Set DEVOS_GENETREES_PATH and DEVOS_METADATA_PATH for the raw de Vos inputs

cat("\n=======================================================\n")
cat("Module 13: comparison with published trees\n")
cat("=======================================================\n")

# Set these paths in ~/.Renviron so that the script contains no local paths
# e.g., ASTRAL_PATH="/path/to/astral.5.7.8.jar"

# -------------------------------------------------------------
# Module 13: Species tree of de Vos et al. (2025) with ASTRAL-III
# -------------------------------------------------------------
cat("\n--- Running ASTRAL-III Pipeline ---\n")

# de Vos et al. (2025) sequenced the Angiosperms353 loci. ASTRAL-III estimates the
# species tree from their gene trees under the multispecies coalescent, which
# accounts for gene tree discordance caused by incomplete lineage sorting.

astral_jar <- Sys.getenv("ASTRAL_PATH")

devos_gene_trees <- Sys.getenv("DEVOS_GENETREES_PATH")

devos_metadata <- Sys.getenv("DEVOS_METADATA_PATH")

java_bin <- Sys.which("java")
if (!nzchar(java_bin) && file.exists("/opt/homebrew/opt/openjdk/bin/java")) {
  java_bin <- "/opt/homebrew/opt/openjdk/bin/java"
}

# Set to TRUE to run ASTRAL-III; FALSE (default) copies the precomputed tree.
run_astral_locally <- FALSE

output_tree <- "10_Validation/QC.Species_tree_astral.tree"
renamed_gene_trees_file <- "10_Validation/QC.Species_tree_astral_rename.tree"

if (run_astral_locally && nzchar(astral_jar) && file.exists(astral_jar) && 
    nzchar(devos_gene_trees) && file.exists(devos_gene_trees) && 
    nzchar(devos_metadata) && file.exists(devos_metadata) && 
    nzchar(java_bin)) {
  
  cat("Reconstructing de Vos et al. (2025) species tree using ASTRAL-III...\n")
  meta <- read.csv(devos_metadata, stringsAsFactors = FALSE, check.names = FALSE)
  meta$species_name <- gsub(" ", "_", meta$`Scientific name`)
  meta$Sample_from_tree <- str_extract(meta$`Name in tree`, "P[0-9]+")
  
  map_sample <- setNames(meta$species_name, meta$Sample_from_tree)
  map_srr    <- setNames(meta$species_name, meta$`ENA run acc.`)
  
  gene_trees <- read.tree(devos_gene_trees)
  
  rename_tips <- function(tree) {
    tips <- tree$tip.label
    paftol_to_sample <- function(x) {
      num <- str_extract(x, "[0-9]+")
      paste0("P", str_sub(num, -5))
    }
    sample_ids <- ifelse(str_detect(tips, "PAFTOL"), paftol_to_sample(tips), NA)
    species_vec <- ifelse(str_detect(tips, "PAFTOL"), map_sample[sample_ids], map_srr[tips])
    species_vec[is.na(species_vec)] <- tips[is.na(species_vec)]
    tree$tip.label <- species_vec
    return(tree)
  }
  
  gene_trees <- lapply(gene_trees, rename_tips)
  class(gene_trees) <- "multiPhylo"
  write.tree(gene_trees, file = renamed_gene_trees_file)
  
  cmd <- paste(shQuote(java_bin), "-jar", shQuote(astral_jar), 
               "-i", shQuote(renamed_gene_trees_file), 
               "-o", shQuote(output_tree), "2>/dev/null")
  system(cmd)
  
  # Also deposit in trees/ subdirectory
  file.copy(output_tree, "10_Validation/trees/QC.Species_tree_astral.tree", overwrite = TRUE)
  cat("ASTRAL-III execution complete: tree saved to", output_tree, "\n")
} else {
  cat("External ASTRAL-III binary or raw gene trees not detected.\n")
  cat("Copying the de Vos et al. (2025) species tree from the folder of reference trees...\n")
  ref_tree_local <- file.path(Sys.getenv("PHYLOCACTUS_REFERENCE_TREES"), "reference_devos_2025_astral.tree")
  file.copy(ref_tree_local, output_tree, overwrite = TRUE)
  file.copy(ref_tree_local, "10_Validation/trees/QC.Species_tree_astral.tree", overwrite = TRUE)
  cat("De Vos et al. (2025) tree created in tutorial directory:", output_tree, "\n")
}

# -------------------------------------------------------------
# Module 13: Topological comparison
# -------------------------------------------------------------
cat("\n--- Running Phylogenetic Validation Pipeline ---\n")

# Evaluate the Module 10 chronogram against the five published trees in PHYLOCACTUS_REFERENCE_TREES.
# When the chronogram of calibration scheme 1 is absent from 8_Dating/, the bundled chronogram in
# inst/extdata is used instead.
focal_tree <- file.path("8_Dating", "Zuntini2024_young", "dated_summary_hpd.tree")
if (!file.exists(focal_tree)) {
  focal_tree <- system.file("extdata", "phylocactus_chronogram_hpd.tree", package = "PhyloCactus")
}
reference_dir <- Sys.getenv("PHYLOCACTUS_REFERENCE_TREES")
thompson_file <- file.path(reference_dir, "reference_thompson_2026.tree")
if (!file.exists(thompson_file)) {
  thompson_file <- file.path(reference_dir, "reference_thompson_2024.tree")
}
tree_paths <- list(
  FocalTree   = focal_tree,
  Amaral      = file.path(reference_dir, "reference_amaral_2022.tree"),
  Zuntini     = file.path(reference_dir, "reference_zuntini_2024.tree"),
  deVos       = file.path(reference_dir, "reference_devos_2025_astral.tree"),
  Thompson    = thompson_file,
  Carruthers  = file.path(reference_dir, "reference_carruthers_2026.tree")
)

# Filter missing trees
existing_trees <- tree_paths[sapply(tree_paths, function(x) nzchar(x) && file.exists(x))]

if(length(existing_trees) > 1) {
  
  checklist_file   <- phylocactus_checklist()
  constraints_file <- system.file("extdata", "cactus_constraints.csv", package = "PhyloCactus")
  
  validation_outputs <- validate_phylogenies(
    trees_mapping_list = existing_trees,
    checklist_csv = checklist_file,
    constraints_map = constraints_file,
    min_tips = 4L,                    # Minimum number of shared tips for a pair of trees to be compared
    pruning_strategy = "common_set",  # "common_set": MDS on the species shared by all trees; "pairwise" also possible
    rooting_genus = "Leuenbergeria",  # Genus that roots every tree after the family filter; change it here
    out_dir = "10_Validation"
  )
  
  if (!is.null(validation_outputs$plot)) {
    print(validation_outputs$plot)
  }
  
  cat("Validation Complete! Results exported to 10_Validation/\n")
} else {
  cat("Fewer than two trees found: set PHYLOCACTUS_REFERENCE_TREES to the folder of the reference trees.\n")
}

# ------------------------------------------------------------------------------
# RF with and without the constrained bipartitions (TABLE_rf_without_constraint.csv) and 15-clade
# monophyly summary across the six trees (TABLE_15clade_summary.csv).
# ------------------------------------------------------------------------------
if (dir.exists(file.path("10_Validation", "trees"))) {
  library(ape)
  val_out <- "10_Validation"    # out_dir of validate_phylogenies() in the run of this tutorial
  con <- read.tree(system.file("extdata", "phylocactus_constraint_tree.tree", package = "PhyloCactus"))
  con$tip.label <- standardize_taxon(trimws(con$tip.label))

  bipartitions <- function(tr) {
    tr <- unroot(tr); pp <- prop.part(tr); lab <- attr(pp, "labels"); ref <- sort(lab)[1]; n <- length(lab)
    k <- vapply(pp, function(i) {
      s <- lab[i]; if (ref %in% s) s <- setdiff(lab, s)
      if (length(s) < 2 || length(s) > n - 2) NA_character_ else paste(sort(s), collapse = "|")
    }, "")
    unique(stats::na.omit(k))
  }
  rf_norm <- function(a, b) 1 - 2 * sum(a %in% b) / (length(a) + length(b))

  dist_csv <- file.path(val_out, "tables", "TABLE_pairwise_tree_distances_main.csv")
  if (!file.exists(dist_csv)) {
    dist_csv <- system.file("extdata", "phylocactus_table_tree_distances.csv", package = "PhyloCactus")
  }
  dist_tab <- read.csv(dist_csv, stringsAsFactors = FALSE)
  reps <- read.csv(file.path(val_out, "tables", "SUPP_genus_representatives.csv"), stringsAsFactors = FALSE)
  reps <- reps[reps$tree == "FocalTree", ]
  pairs <- dist_tab[dist_tab$metric == "RF" & (dist_tab$tree_1 == "FocalTree" | dist_tab$tree_2 == "FocalTree"), ]
  pairs$reference <- ifelse(pairs$tree_1 == "FocalTree", pairs$tree_2, pairs$tree_1)

  rf_without_constraint <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
    a <- pairs$analysis_id[i]; ref <- pairs$reference[i]
    tset <- if (grepl("^A4", a)) {
      sub("^[0-9,]+ present species", "All present species", pairs$analysis_label[i])
    } else {
      pairs$analysis_label[i]
    }
    f <- read.tree(file.path(val_out, "trees", sprintf("TREE_FocalTree_%s.tre", a)))
    r <- read.tree(file.path(val_out, "trees", sprintf("TREE_%s_%s.tre", ref, a)))
    common <- intersect(f$tip.label, r$tip.label)
    fp <- keep.tip(f, common); rp <- keep.tip(r, common)
    if (grepl("^A3", a)) {   # genera: the constraint is pruned to the species that represents each genus
      sp <- reps$representative_species_original[match(common, reps$genus)]
      cp <- keep.tip(con, sp); cp$tip.label <- common[match(cp$tip.label, sp)]
    } else cp <- keep.tip(con, common)
    Fb <- bipartitions(fp); Rb <- bipartitions(rp); Cb <- bipartitions(cp)
    sh_int <- sum(Fb %in% Rb); imp_in_r <- sum(Cb %in% Rb)
    if (grepl("^A4", a)) {
      Fb_full <- bipartitions(f); Rb_full <- bipartitions(r)
      Cb_full <- bipartitions(keep.tip(con, f$tip.label))
      tot_F <- length(Fb_full) + Ntip(f); tot_R <- length(Rb_full) + Ntip(r)
      rf_val <- 1 - 2 * (sh_int + length(common)) / (tot_F + tot_R)
      rf_noc <- 1 - 2 * ((sh_int - imp_in_r) + length(common)) / ((tot_F - length(Cb_full)) + (tot_R - imp_in_r))
    } else {
      rf_val <- rf_norm(Fb, Rb)
      rf_noc <- rf_norm(setdiff(Fb, Cb), setdiff(Rb, Cb))
    }
    data.frame(
      analysis_id           = a,
      taxon_set             = tset,
      reference             = ref,
      ref_terminals         = Ntip(r),
      shared_terminals      = length(common),
      shared_bipartitions   = sh_int,
      imposed_by_constraint = imp_in_r,
      constrained_share_pct = round(100 * imp_in_r / sh_int, 1),
      RF                    = rf_val,
      RF_without_constraint = rf_noc,
      stringsAsFactors      = FALSE
    )
  }))

  set_order <- c("A1_shared_species_all", "A2_shared_species_mined", "A3_shared_genera", "A4_all_present_species")
  chrono_refs <- c("Amaral", "Zuntini", "deVos", "Thompson", "Carruthers")
  rf_without_constraint <- rf_without_constraint[
    order(match(rf_without_constraint$analysis_id, set_order),
          match(rf_without_constraint$reference, chrono_refs)),
  ]
  rownames(rf_without_constraint) <- NULL
  write.csv(
    rf_without_constraint,
    file.path(val_out, "tables", "TABLE_rf_without_constraint.csv"),
    row.names = FALSE
  )
  print(rf_without_constraint, digits = 3, row.names = FALSE)
}

# 15-clade Cactaceae monophyly and pure-block summary across the five published trees and this study
reference_dir <- Sys.getenv("PHYLOCACTUS_REFERENCE_TREES")
ml_tree_file <- file.path("7_Phylogenetics", "cactus_support.raxml.support")
if (!file.exists(ml_tree_file)) {
  ml_tree_file <- system.file("extdata", "phylocactus_ml_tree.tree", package = "PhyloCactus")
}
clade_tree_paths <- c(
  amaral_2022     = file.path(reference_dir, "reference_amaral_2022.tree"),
  zuntini_2024    = file.path(reference_dir, "reference_zuntini_2024.tree"),
  devos_2025      = file.path(reference_dir, "reference_devos_2025_astral.tree"),
  thompson_2026   = file.path(reference_dir, "reference_thompson_2026.tree"),
  carruthers_2026 = file.path(reference_dir, "reference_carruthers_2026.tree"),
  this_study      = ml_tree_file
)
clade_tree_paths <- clade_tree_paths[nzchar(clade_tree_paths) & file.exists(clade_tree_paths)]

if (length(clade_tree_paths) > 0L) {
  cc <- read.csv(system.file("extdata", "cactus_constraints.csv", package = "PhyloCactus"), stringsAsFactors = FALSE)
  g_map <- unique(cc[, c("Genus", "Clade", "Subfam", "Family")])
  fifteen_clades <- sort(unique(g_map$Clade[g_map$Family == "Cactaceae"]))
  genus_of <- function(x) sub("_.*$", "", x)
  clade_of <- function(tips) {
    g <- genus_of(tips)
    cl <- g_map$Clade[match(g, g_map$Genus)]
    ifelse(is.na(cl), paste0("unassigned (", g, ")"), cl)
  }
  is_valid_split <- function(tr, tips) {
    tips <- intersect(tips, tr$tip.label)
    if (length(tips) < 1L || length(tips) > Ntip(tr) - 1L) return(FALSE)
    if (length(tips) == 1L || length(tips) == Ntip(tr) - 1L) return(TRUE)
    pp <- prop.part(unroot(tr)); lab <- attr(pp, "labels")
    any(vapply(pp, function(i) setequal(lab[i], tips) || setequal(setdiff(lab, lab[i]), tips), logical(1)))
  }
  prep_clade_tree <- function(tr) {
    tal <- tr$tip.label[genus_of(tr$tip.label) %in% c("Talinum", "Talinella")]
    por <- tr$tip.label[genus_of(tr$tip.label) == "Portulaca"]
    cand <- list(Talinaceae = tal, Portulaca = por)
    if (length(tal) > 0L && length(por) > 0L) cand <- c(list(outgroup_pair = c(tal, por)), cand)
    cand <- cand[lengths(cand) > 0L]
    for (og in cand) {
      if (is_valid_split(tr, og)) return(root(tr, outgroup = og, resolve.root = TRUE, edgelabel = TRUE))
    }
    tr
  }
  pure_clade_blocks <- function(tr, cls) {
    n <- Ntip(tr); pp <- prop.part(tr); ch <- split(tr$edge[, 2], tr$edge[, 1]); out <- list()
    desc <- function(x) if (x <= n) x else pp[[x - n]]
    rec <- function(x) {
      d <- desc(x); cl <- unique(cls[tr$tip.label[d]])
      if (length(cl) == 1L) {
        out[[length(out) + 1L]] <<- data.frame(clade = cl, tips = length(d), stringsAsFactors = FALSE)
        return(invisible())
      }
      for (z in ch[[as.character(x)]]) rec(z)
    }
    rec(n + 1L)
    do.call(rbind, out)
  }

  clade_rows <- list()
  for (tr_name in names(clade_tree_paths)) {
    t0 <- read.tree(clade_tree_paths[[tr_name]])
    t0$tip.label <- standardize_taxon(trimws(t0$tip.label))
    tr <- prep_clade_tree(t0)
    cls_all <- stats::setNames(clade_of(tr$tip.label), tr$tip.label)
    assigned_tips <- names(cls_all)[cls_all %in% fifteen_clades]
    tc <- extract.clade(tr, getMRCA(tr, assigned_tips))
    t15 <- keep.tip(tc, assigned_tips)
    cls15 <- cls_all[t15$tip.label]
    bl <- pure_clade_blocks(t15, cls15)
    for (cl in fifteen_clades) {
      bk <- bl[bl$clade == cl, , drop = FALSE]
      tips_cl <- names(cls15)[cls15 == cl]
      clade_rows[[length(clade_rows) + 1L]] <- data.frame(
        tree         = tr_name,
        clade        = cl,
        terminals    = length(tips_cl),
        blocks       = nrow(bk),
        block_sizes  = if (nrow(bk) > 0L) paste(sort(bk$tips, decreasing = TRUE), collapse = "+") else "0",
        monophyletic = if (length(tips_cl) > 0L) is.monophyletic(t15, tips_cl) else NA,
        stringsAsFactors = FALSE
      )
    }
  }
  clade_summary_15 <- do.call(rbind, clade_rows)
  write.csv(
    clade_summary_15,
    file.path("10_Validation", "tables", "TABLE_15clade_summary.csv"),
    row.names = FALSE
  )
  cat("15-clade summary exported to 10_Validation/tables/TABLE_15clade_summary.csv (",
      nrow(clade_summary_15), "rows )\n")
}
