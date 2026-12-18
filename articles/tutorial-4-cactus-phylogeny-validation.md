# Tutorial 4: Phylogenetic validation and comparative analyses

## Abstract

Published trees of **Cactaceae** are rarely statistically independent
draws of evolutionary history. Recent family-wide studies draw from
either the same public GenBank pool or the same nuclear target-capture
deep-node scaffolds while differing in taxonomic curation, outgroup
rooting, constraint trees and concatenative versus coalescent inference.
Topological comparison across those studies therefore does not benchmark
a candidate estimate against a known true tree, but partitions
structural agreement and conflict across shared species, shared genera
and unpruned full-family terminal sets.

Stage 4 of `PhyloCactus` (`0.5.10`, Module 13) compares the
maximum-likelihood (ML) tree and `TreeAnnotator` chronogram inferred in
Tutorials 1 and 2 against five published trees: the GenBank-mined
supermatrix trees of Amaral *et al*. (2022), Thompson *et al*. (2026)
and Carruthers *et al*. (2026), and the nuclear target-capture trees of
Zuntini *et al*. (2024) and de Vos *et al*. (2025). In
[`validate_phylogenies()`](https://beeamerino.github.io/PhyloCactus/reference/validate_phylogenies.md)
and
[`plot_tree_space()`](https://beeamerino.github.io/PhyloCactus/reference/plot_tree_space.md),
the module computes pairwise normalized Robinson-Foulds (`RF`; Robinson
& Foulds, 1981) and Different Phylogenetic Information (`DPI`; Smith,
2020) distances with and without constrained bipartitions, then projects
all six topologies into classical multidimensional scaling (`MDS`) tree
space. It concludes with a genus-level monophyly audit that separates
unsupported soft polytomies from supported paraphyletic evolutionary
grades and polyphyletic assemblages.

## Complete pipeline execution workflow

### Module 13: comparison with published trees

#### Published trees

Module 13 compares the `PhyloCactus` chronogram against five published
trees arranged chronologically: Amaral *et al*. (2022), Zuntini *et al*.
(2024), the `ASTRAL-III` nuclear species tree of de Vos *et al*. (2025),
the `CactEcoDB` phylogeny of Thompson *et al*. (2026), and the Cactaceae
clade extracted from the euphyllophyte megaphylogeny of Carruthers *et
al*. (2026).

Because `PhyloCactus` does not redistribute external comparative trees,
download each Newick file from its archival deposit, save all five
inside a local directory under the canonical filenames below, and store
that folder path in `~/.Renviron` under `PHYLOCACTUS_REFERENCE_TREES`.
Taxonomic auditing inside
[`validate_phylogenies()`](https://beeamerino.github.io/PhyloCactus/reference/validate_phylogenies.md)
simultaneously reads the Caryophyllales.org checklist (Korotkova *et
al*., 2021) via
[`phylocactus_checklist()`](https://beeamerino.github.io/PhyloCactus/reference/phylocactus_checklist.md)
(`PHYLOCACTUS_CHECKLIST`; Tutorial 1).

| Local filename | Study | Archival deposit | Deposit filename | MD5 checksum verified | Source licence |
|----|----|----|----|----|----|
| `reference_amaral_2022.tree` | Amaral *et al*. (2022) | Figshare, <https://doi.org/10.6084/m9.figshare.17057816> | `dataset+tree_80MD/Tree_80MD.tre` | `185926b62a0a01b3187750e664e0fcf7` | CC BY 4.0 (Figshare record) |
| `reference_zuntini_2024.tree` | Zuntini *et al*. (2024) | Kew Tree of Life, release 4.0, SFTP (`sftp.kew.org`, `pub/treeoflife`) | `treeoflife.all_support_values.4.0.tree`, pruned to Cactaceae (below) | `319e6985225858b836ab2ff37054b3e5` | CC BY 4.0 (release 4.0 notes) |
| `reference_devos_2025_astral.tree` | de Vos *et al*. (2025) | Online Resource 4, <https://doi.org/10.1007/s00606-025-01948-z> | `QC.Species_tree_astral.tree` | `5ceb901a0555521da1a14f0815787362` | CC BY 4.0 (article licence) |
| `reference_thompson_2026.tree` | Thompson *et al*. (2026) | Figshare, <https://doi.org/10.6084/m9.figshare.30940019> (also GitHub, <https://github.com/jamie-thompson/CactEcoDB>) | `CactEcoDB_phylogeny_V2.tre` | `3862cc0b2b58fc6d1651969db4707bb1` | CC BY 4.0 (Figshare and *Scientific Data*) |
| `reference_carruthers_2026.tree` | Carruthers *et al*. (2026) | OSF, <https://doi.org/10.17605/OSF.IO/9TBHA> | `best.tre_dated`, pruned to Cactaceae (below) | `cdb7218a73ae92c868ae837d18c3256f` | CC0 1.0 Universal (OSF project) |

All five archival tree deposits carry explicit open reuse licences
(`CC BY 4.0` or `CC0 1.0 Universal`). Three deposits (`Amaral`, `de Vos`
and `Thompson`) are read directly as distributed, whereas the two
angiosperm- and euphyllophyte-wide trees (`Zuntini` and `Carruthers`)
are pruned once to Cactaceae with the reproducible R snippets below.

For Zuntini *et al*. (2024), the Kew Tree of Life release 4.0 file is
pruned to its 218 Cactaceae terminals, labels are trimmed from
`Order_Family_Genus_species_<run>` to `Genus_species`, and the
infraspecific duplicate
`Trichocereus_macrogonus_var._pachanoi_ERR13173055` is dropped. Removal
of Kew’s bracketed node-support strings yields the identical
217-terminal topology (`RF = 0`) read by the reference run, although its
file MD5 differs from the node-annotated copy in the table above.

``` r

# Extract the 217 Cactaceae terminals from Kew Tree of Life release 4.0 (Zuntini et al., 2024)
kew <- paste(readLines("treeoflife.all_support_values.4.0.tree", warn = FALSE), collapse = "")
kew <- ape::read.tree(text = gsub("'\\[[^]]*\\]'", "", kew))      # node annotations removed
cactaceae <- grep("_Cactaceae_", kew$tip.label, value = TRUE)
cactaceae <- setdiff(cactaceae, "Caryophyllales_Cactaceae_Trichocereus_macrogonus_var._pachanoi_ERR13173055")
zuntini <- ape::keep.tip(kew, cactaceae)
zuntini$tip.label <- sub("^[^_]+_Cactaceae_([^_]+_[^_]+)_.*$", "\\1", zuntini$tip.label)
ape::write.tree(zuntini, file.path(Sys.getenv("PHYLOCACTUS_REFERENCE_TREES"), "reference_zuntini_2024.tree"))
```

For Carruthers *et al*. (2026), the full euphyllophyte chronogram
`best.tre_dated` (`128,270` terminals labelled
`Genus_species__<NCBI taxid>`, MD5 `8bc0675dc015668dd04cf6d4460ae67f`)
is subsetted to the most recent common ancestor of all terminals
belonging to accepted Cactaceae genera (`1,142` Cactaceae terminals and
zero non-cactus intruders). The extraction snippet strips trailing
taxonomy IDs and converts hyphens inside epithets to underscores
(`Pereskia_diaz_romeroana`) without synonym resolution so
[`validate_phylogenies()`](https://beeamerino.github.io/PhyloCactus/reference/validate_phylogenies.md)
can audit accepted versus non-checklist names across the complete
subtree.

``` r

# Extract the 1,142-terminal Cactaceae clade from best.tre_dated (Carruthers et al., 2026)
carruthers <- ape::read.tree("best.tre_dated")
genus <- sub("_.*$", "", carruthers$tip.label)
checklist <- readxl::read_excel(phylocactus_checklist(), sheet = "Cactaceae")
accepted_genera <- checklist$pureName[checklist$RANK == "Genus"]
crown <- ape::getMRCA(carruthers, carruthers$tip.label[genus %in% accepted_genera])
cactaceae <- ape::extract.clade(carruthers, crown)
cactaceae$tip.label <- gsub("-", "_", sub("__[0-9]+$", "", cactaceae$tip.label))
stopifnot(!anyDuplicated(cactaceae$tip.label))
ape::write.tree(cactaceae, file.path(Sys.getenv("PHYLOCACTUS_REFERENCE_TREES"), "reference_carruthers_2026.tree"))
```

#### Species tree from the gene trees of de Vos *et al*. (2025)

Single-locus gene trees recovered across target-capture datasets
frequently conflict with one another owing to incomplete lineage sorting
(Kubatko & Degnan, 2007), hybridization and gene-tree estimation error.
Under the multispecies coalescent, `ASTRAL-III` (Zhang *et al*., 2018)
summarizes unrooted nuclear gene trees by finding the species tree
sharing the maximum number of induced four-taxon quartets, using a
standalone Java archive (`.jar`) installed outside R.

#### Paths in `.Renviron`

Local directory and `.jar` paths are declared in `~/.Renviron` so shared
R analysis scripts run across workstations without hard-coded user
paths.

``` r

# Add these lines to your ~/.Renviron file (e.g., using usethis::edit_r_environ())
# PHYLOCACTUS_REFERENCE_TREES="/path/to/reference_trees"
# PHYLOCACTUS_CHECKLIST="/path/to/CactaceaeFullList_2026_07_01_Beatriz_Merino.xlsx"
# ASTRAL_PATH="/path/to/astral.5.7.8.jar"
# DEVOS_GENETREES_PATH="/path/to/QC.bestTreeCollapsed.trees"
# DEVOS_METADATA_PATH="/path/to/606_2025_1948_MOESM1_ESM.csv"

# Read them in R:
reference_dir <- Sys.getenv("PHYLOCACTUS_REFERENCE_TREES")
astral_jar <- Sys.getenv("ASTRAL_PATH")
gene_trees_file <- Sys.getenv("DEVOS_GENETREES_PATH")
metadata_file <- Sys.getenv("DEVOS_METADATA_PATH")
```

#### Running `ASTRAL-III`

de Vos *et al*. (2025) sequenced nuclear `Angiosperms353` target-capture
loci across Cactaceae and distributed their `ASTRAL-III` species tree
(`QC.Species_tree_astral.tree`, Online Resource 4) with binomial
terminal labels. Users can either copy that archived published tree
directly (`run_astral_locally <- FALSE`, the default below) or map
`PAFTOL` and `ENA` run identifiers to species binomials across the
individual collapsed gene trees and re-estimate the coalescent species
tree locally with `ASTRAL-III`.

``` r

# Target output paths in the validation directory
val_dir <- file.path(tempdir(), "10_Validation")
dir.create(val_dir, recursive = TRUE, showWarnings = FALSE)
output_tree <- file.path(val_dir, "QC.Species_tree_astral.tree")
renamed_gene_trees_file <- file.path(val_dir, "QC.Species_tree_astral_rename.tree")

# Set to TRUE to run ASTRAL-III; FALSE (default) copies the archived published tree.
run_astral_locally <- FALSE

astral_jar       <- Sys.getenv("ASTRAL_PATH")
devos_gene_trees <- Sys.getenv("DEVOS_GENETREES_PATH")
devos_metadata   <- Sys.getenv("DEVOS_METADATA_PATH")

java_bin <- Sys.which("java")
if (!nzchar(java_bin) && file.exists("/opt/homebrew/opt/openjdk/bin/java")) {
  java_bin <- "/opt/homebrew/opt/openjdk/bin/java"
}

if (run_astral_locally && nzchar(astral_jar) && file.exists(astral_jar) &&
    nzchar(devos_gene_trees) && file.exists(devos_gene_trees) &&
    nzchar(devos_metadata) && file.exists(devos_metadata) &&
    nzchar(java_bin)) {

  meta <- read.csv(devos_metadata, stringsAsFactors = FALSE, check.names = FALSE)
  meta$species_name <- gsub(" ", "_", meta$`Scientific name`)
  meta$Sample_from_tree <- stringr::str_extract(meta$`Name in tree`, "P[0-9]+")

  map_sample <- setNames(meta$species_name, meta$Sample_from_tree)
  map_srr    <- setNames(meta$species_name, meta$`ENA run acc.`)

  gene_trees <- ape::read.tree(devos_gene_trees)

  rename_tips <- function(tree) {
    tips <- tree$tip.label
    paftol_to_sample <- function(x) {
      num <- stringr::str_extract(x, "[0-9]+")
      paste0("P", stringr::str_sub(num, -5))
    }
    sample_ids <- ifelse(stringr::str_detect(tips, "PAFTOL"), paftol_to_sample(tips), NA)
    species_vec <- ifelse(stringr::str_detect(tips, "PAFTOL"), map_sample[sample_ids], map_srr[tips])
    species_vec[is.na(species_vec)] <- tips[is.na(species_vec)]
    tree$tip.label <- species_vec
    return(tree)
  }

  gene_trees <- lapply(gene_trees, rename_tips)
  class(gene_trees) <- "multiPhylo"
  ape::write.tree(gene_trees, file = renamed_gene_trees_file)

  cmd <- paste(shQuote(java_bin), "-jar", shQuote(astral_jar),
               "-i", shQuote(renamed_gene_trees_file),
               "-o", shQuote(output_tree), "2>/dev/null")
  system(cmd)
} else {
  # Copy the de Vos et al. (2025) species tree saved in PHYLOCACTUS_REFERENCE_TREES
  ref_devos <- file.path(Sys.getenv("PHYLOCACTUS_REFERENCE_TREES"), "reference_devos_2025_astral.tree")
  file.copy(ref_devos, output_tree, overwrite = TRUE)
}
```

### Topological comparison

The tree evaluated for this study is the Module 10 `TreeAnnotator`
chronogram (`phylocactus_chronogram_hpd.tree`), which shares all 1,205
internal bipartitions of the Module 8 ML tree. Inside
[`validate_phylogenies()`](https://beeamerino.github.io/PhyloCactus/reference/validate_phylogenies.md),
outgroup terminals from non-cactus families are removed to isolate the
Cactaceae clade of each input tree without pre-pruning published trees
against the Caryophyllales.org checklist. Because this study’s
chronogram already contains only checklist-accepted binomials, every
species shared with it is automatically accepted, whereas keeping
non-checklist binomials inside the published trees preserves shared
genus representatives and enables full-tree taxonomic auditing
(`SUPP_checklist_audit_summary.csv`).

Pairwise topological distances are evaluated across four complementary
taxon sets (`A1` to `A4`). Set `A1` (`A1_shared_species_all`) prunes all
six trees to the `60` species (`54` genera) shared across every study,
whereas set `A2` (`A2_shared_species_mined`) prunes the four
GenBank-mined species-level trees (this study, Amaral *et al*., 2022,
Thompson *et al*., 2026 and Carruthers *et al*., 2026) to their `524`
shared species across `96` genera. Set `A3` (`A3_shared_genera`) retains
one representative species per genus across the `86` genera present in
all six trees. Set `A4` (`A4_all_present_species`) compares all present
Cactaceae terminals without pruning unshared species, covering `1,180`
terminals in this study and `172` to `1,142` across the five published
trees (`1,722` unique names in union, with `15` to `261` non-checklist
names per published tree).

On sets `A1` through `A3`,
[`validate_phylogenies()`](https://beeamerino.github.io/PhyloCactus/reference/validate_phylogenies.md)
computes standard normalized `RF` distance (the proportion of non-shared
internal bipartitions between two unrooted trees on identical terminal
sets) alongside normalized `DPI` (Smith, 2020). On set `A4`, where trees
retain unshared terminals, it evaluates the extended full-tree `RF`
distance
(`1 - 2 * (shared internal bipartitions + shared species) / (total internal and terminal branches of both trees)`)
together with full-tree normalized `DPI`. Classical `MDS` projects each
`6 x 6` (or `4 x 4` in `A2`) pairwise distance matrix into two
orthogonal axes so trees sharing greater topological structure (and, in
`A4`, greater species overlap) cluster together.

#### Outgroup rooting on *Leuenbergeria*

When exporting family-level Newick trees to `10_Validation/trees/`,
[`validate_phylogenies()`](https://beeamerino.github.io/PhyloCactus/reference/validate_phylogenies.md)
roots every isolated Cactaceae topology on *Leuenbergeria*, which is
sister to all remaining Cactaceae once Portulacineae outgroups are
removed from the Talinaceae-rooted Module 10 chronogram. Users adapting
the function to another plant family can supply an alternative basal
genus via `rooting_genus` (trees lacking that genus remain unrooted and
are logged in `SUPP_rooting_summary.csv`); all `RF` and `DPI` distances
themselves are computed on unrooted bipartitions and are invariant to
root placement.

#### Shared bipartitions imposed by the constraint tree

Because our ML tree was estimated under the 34-node constraint tree of
Module 8 (Tutorial 2), part of its bipartition overlap with each
published tree reflects shared deep-node assumptions rather than
independent sequence signal. Across the 18 pairwise comparisons in `A1`
through `A4`, `9` to `20` shared internal bipartitions derive from the
constraint tree. Those imposed nodes account for `28.0%` to `36.4%` of
shared bipartitions in the deep-node sets `A1` (`60` species) and `A3`
(`86` genera), `17.1%` and `25.9%` against the two smaller nuclear trees
in `A4`, and `4.8%` to `9.0%` across the species-dense comparisons
against Amaral *et al*. (2022), Thompson *et al*. (2026) and Carruthers
*et al*. (2026) in `A2` and `A4`.

When constrained bipartitions are removed from both trees of each pair,
every `RF` distance rises by `0.002` to `0.097` (`+0.0018` to `+0.0967`
unrounded, such as `0.193` to `0.238` against Zuntini *et al*., 2024 in
`A1` and `0.398` to `0.463` against Thompson *et al*., 2026 in `A3`)
without changing any tree rank order. As shown in Tutorial 2 (Module 8),
neither Zuntini *et al*. (2024) nor de Vos *et al*. (2025) contradicts
any constrained tribal relationship with statistical support. Amaral *et
al*. (2022) recovers Tephrocacteae with Opuntieae at `IQ-TREE` ultrafast
bootstrap `100` and nests *Frailea*, *Copiapoa* and *Calymmanthium*
inside core Cactoideae I plus II at `64`. Under their own constraint
tree on core Cactoideae I, core Cactoideae II and Cacteae, Amaral *et
al*. (2022) also place Rhipsalideae outside remaining core Cactoideae at
ultrafast bootstrap `87` (below the `95` cutoff of Minh *et al*., 2013
and Hoang *et al*., 2018).

| Set | Published tree | Terminals in published tree | Shared terminals | Shared bipartitions | Imposed by constraint tree | Constrained share (%) | RF | RF without constraint | DPI |
|----|----|---:|---:|---:|---:|---:|---:|---:|---:|
| A1 | Zuntini *et al*. (2024) | 60 | 60 | 46 | 14 | 30.4 | 0.193 | 0.238 | 0.143 |
| A1 | de Vos *et al*. (2025) | 60 | 60 | 44 | 14 | 31.8 | 0.228 | 0.286 | 0.135 |
| A1 | Thompson *et al*. (2026) | 60 | 60 | 38 | 13 | 34.2 | 0.333 | 0.412 | 0.229 |
| A1 | Amaral *et al*. (2022) | 60 | 60 | 33 | 12 | 36.4 | 0.421 | 0.512 | 0.251 |
| A1 | Carruthers *et al*. (2026) | 60 | 60 | 28 | 9 | 32.1 | 0.509 | 0.573 | 0.350 |
| A2 | Thompson *et al*. (2026) | 524 | 524 | 245 | 19 | 7.8 | 0.530 | 0.548 | 0.250 |
| A2 | Carruthers *et al*. (2026) | 524 | 524 | 202 | 13 | 6.4 | 0.612 | 0.624 | 0.310 |
| A2 | Amaral *et al*. (2022) | 524 | 524 | 188 | 17 | 9.0 | 0.639 | 0.659 | 0.308 |
| A3 | Thompson *et al*. (2026) | 86 | 86 | 50 | 14 | 28.0 | 0.398 | 0.463 | 0.228 |
| A3 | de Vos *et al*. (2025) | 86 | 86 | 49 | 14 | 28.6 | 0.410 | 0.478 | 0.208 |
| A3 | Zuntini *et al*. (2024) | 86 | 86 | 42 | 12 | 28.6 | 0.494 | 0.559 | 0.241 |
| A3 | Amaral *et al*. (2022) | 86 | 86 | 39 | 14 | 35.9 | 0.530 | 0.627 | 0.313 |
| A3 | Carruthers *et al*. (2026) | 86 | 86 | 33 | 10 | 30.3 | 0.602 | 0.667 | 0.359 |
| A4 | Thompson *et al*. (2026) | 1,052 | 806 | 328 | 20 | 6.1 | 0.491 | 0.495 | 0.573 |
| A4 | Carruthers *et al*. (2026) | 1,142 | 835 | 273 | 13 | 4.8 | 0.522 | 0.524 | 0.579 |
| A4 | Amaral *et al*. (2022) | 903 | 711 | 238 | 17 | 7.1 | 0.544 | 0.547 | 0.614 |
| A4 | Zuntini *et al*. (2024) | 217 | 160 | 70 | 12 | 17.1 | 0.835 | 0.842 | 0.931 |
| A4 | de Vos *et al*. (2025) | 172 | 103 | 58 | 15 | 25.9 | 0.881 | 0.890 | 0.956 |

In R, the snippet below recalculates all 18 rows of the constrained
versus unconstrained `RF` table from `10_Validation/trees/`,
`TABLE_pairwise_tree_distances_main.csv` and
`phylocactus_constraint_tree.tree` (`TABLE_rf_without_constraint.csv`),
and summarises the monophyly and pure-block counts of the 15 Cactaceae
clades of `cactus_constraints.csv` across the six topologies
(`TABLE_15clade_summary.csv`).

``` r

library(PhyloCactus)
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
  if (grepl("^A3", a)) {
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
    file.path(val_out, "tables", "TABLE_15clade_summary.csv"),
    row.names = FALSE
  )
}
```

#### Independence and evidentiary scope of the five published trees

Pairwise distances among the five published trees depend on shared input
sequences, shared deep-node scaffolds and missing nodal support. Zuntini
*et al*. (2024) grafted family subtrees onto a constrained backbone tree
sampling at most five species per family (`217` Cactaceae terminals
retained here, `197` accepted and `20` non-checklist), so its basal
cactus divergences do not test our constraint tree independently
(Tutorial 2). Conversely, de Vos *et al*. (2025; `172` terminals, `157`
accepted and `15` non-checklist) estimated an unconstrained `ASTRAL-III`
coalescent species tree from nuclear `Angiosperms353` loci, but our
constraint tree incorporates several of their tribal relationships
directly.

Among the three GenBank-mined supermatrix studies, the `CactEcoDB`
chronogram of Thompson *et al*. (2026) spans `1,052` Cactaceae terminals
(`877` accepted in the `2026-07-01` checklist and `175` non-checklist
across `125` genera, `0` outgroups). It was inferred in `RAxML` v8 from
an 18-locus GenBank supermatrix (`15` plastid and `3` nuclear loci,
`16,466` bp) with `15` deep clades constrained to de Vos *et al*. (2025)
and dated in `treePL` to a Cactaceae crown age of `29.00 Ma` under
secondary bounds from Ramírez-Barahona *et al*. (2020; Scheme 2 of
Module 10). Because its Newick file distributes no node support values
and shares GenBank records, deep-clade constraints and calibration
sources with `PhyloCactus`, distances to Thompson *et al*. (2026)
quantify species-level curation agreement rather than independent nodal
support.

Amaral *et al*. (2022) mined GenBank clusters with `phylotaR`, aligned
them with `MAFFT`, and inferred an `IQ-TREE` `2.1` supermatrix tree
under up to `80%` missing data (`Tree_80MD.tre`, `903` Cactaceae
terminals plus `5` outgroups, `726` accepted and `177` non-checklist).
Their search applied a constraint tree on core Cactoideae and Cacteae
and reported ultrafast bootstrap scores not directly comparable to
standard `FBP`. Finally, Carruthers *et al*. (2026; `1,142` Cactaceae
terminals, `881` accepted and `261` non-checklist) grafted
`PyPHLAWD`-assembled GenBank subtrees estimated in `RAxML` `8.2.12`
under NCBI-taxonomy genus-monophyly constraints onto the backbone
chronogram of Zuntini *et al*. (2024), meaning generic monophyly in that
tree is imposed rather than estimated.

#### Running the validation and plotting tree space

When `PHYLOCACTUS_REFERENCE_TREES` and `PHYLOCACTUS_CHECKLIST` are
configured locally, the block below runs
[`validate_phylogenies()`](https://beeamerino.github.io/PhyloCactus/reference/validate_phylogenies.md)
against the Module 10 chronogram
(`8_Dating/Zuntini2024_young/dated_summary_hpd.tree`, falling back to
`phylocactus_chronogram_hpd.tree` in `inst/extdata`). Beneath it, Figure
1 and Table 1 render directly from the precomputed reference-run
coordinates (`phylocactus_table_tree_space.csv`) and pairwise distances
(`phylocactus_table_tree_distances.csv`) bundled with `PhyloCactus`
(`0.5.10`) via
[`plot_tree_space()`](https://beeamerino.github.io/PhyloCactus/reference/plot_tree_space.md).

``` r

library(PhyloCactus)

# Evaluate the Module 10 chronogram against the five published trees in PHYLOCACTUS_REFERENCE_TREES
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
  FocalTree  = focal_tree,
  Amaral     = file.path(reference_dir, "reference_amaral_2022.tree"),
  Zuntini    = file.path(reference_dir, "reference_zuntini_2024.tree"),
  deVos      = file.path(reference_dir, "reference_devos_2025_astral.tree"),
  Thompson   = thompson_file,
  Carruthers = file.path(reference_dir, "reference_carruthers_2026.tree")
)

# Retain trees present on disk
existing_trees <- tree_paths[sapply(tree_paths, function(x) nzchar(x) && file.exists(x))]

if (length(existing_trees) > 1) {
  checklist_file   <- phylocactus_checklist()
  constraints_file <- system.file("extdata", "cactus_constraints.csv", package = "PhyloCactus")

  validation_outputs <- validate_phylogenies(
    trees_mapping_list = existing_trees,
    checklist_csv = checklist_file,
    constraints_map = constraints_file,
    min_tips = 4L,
    pruning_strategy = "common_set",
    rooting_genus = "Leuenbergeria",
    out_dir = file.path(tempdir(), "10_Validation")
  )
  validation_outputs$plot
} else {
  message("Set PHYLOCACTUS_REFERENCE_TREES to the folder of the published trees to run validate_phylogenies().")
}
```

``` r

library(PhyloCactus)

# Tree-space coordinates of the reference run (SUPP_tree_space_coordinates.csv of Module 13)
tree_space <- read.csv(system.file("extdata", "phylocactus_table_tree_space.csv", package = "PhyloCactus"))
plot_tree_space(tree_space, metric = "RF")
```

![\*\*Figure 1.\*\* Classical MDS tree space of pairwise normalized
Robinson-Foulds (\`RF\`) distances between the chronogram of this study
(\`1,180\` Cactaceae terminals) and five published trees across four
comparison sets. (\*\*A\*\*) \`A1\`, \`60\` shared species across \`54\`
genera (\`MDS axis 1\` \`46.3%\`, \`MDS axis 2\` \`31.0%\`), and
(\*\*B\*\*) \`A2\`, \`524\` shared species across \`96\` genera in the
four GenBank-mined trees (\`41.0%\` and \`34.9%\`). (\*\*C\*\*) \`A3\`,
\`86\` shared genera across all six trees (\`32.4%\` and \`27.6%\`), and
(\*\*D\*\*) \`A4\`, full-tree \`RF\` across all present Cactaceae
terminals (\`1,722\` unique names, \`60.7%\` and \`11.6%\`). Panels use
\`coord_fixed()\`, origin crosshairs, \`phylocactus_colours("trees")\`
and a chronological legend: \`This study (1,180)\`, \`Amaral et al.,
2022 (903)\`, \`Zuntini et al., 2024 (217)\`, \`de Vos et al., 2025
(172)\`, \`Thompson et al., 2026 (1,052)\` and \`Carruthers et al., 2026
(1,142)\`.](tutorial-4-cactus-phylogeny-validation_files/figure-html/unnamed-chunk-8-1.png)

**Figure 1.** Classical MDS tree space of pairwise normalized
Robinson-Foulds (`RF`) distances between the chronogram of this study
(`1,180` Cactaceae terminals) and five published trees across four
comparison sets. (**A**) `A1`, `60` shared species across `54` genera
(`MDS axis 1` `46.3%`, `MDS axis 2` `31.0%`), and (**B**) `A2`, `524`
shared species across `96` genera in the four GenBank-mined trees
(`41.0%` and `34.9%`). (**C**) `A3`, `86` shared genera across all six
trees (`32.4%` and `27.6%`), and (**D**) `A4`, full-tree `RF` across all
present Cactaceae terminals (`1,722` unique names, `60.7%` and `11.6%`).
Panels use
[`coord_fixed()`](https://ggplot2.tidyverse.org/reference/coord_fixed.html),
origin crosshairs, `phylocactus_colours("trees")` and a chronological
legend: `This study (1,180)`, `Amaral et al., 2022 (903)`,
`Zuntini et al., 2024 (217)`, `de Vos et al., 2025 (172)`,
`Thompson et al., 2026 (1,052)` and `Carruthers et al., 2026 (1,142)`.

| analysis_id | analysis_label | metric | tree_1 | tree_2 | n_common_tips | distance |
|:---|:---|:---|:---|:---|---:|---:|
| A1_shared_species_all | 60 shared species (6 trees) | RF | Zuntini | FocalTree | 60 | 0.1929825 |
| A1_shared_species_all | 60 shared species (6 trees) | RF | Thompson | FocalTree | 60 | 0.3333333 |
| A1_shared_species_all | 60 shared species (6 trees) | RF | Amaral | FocalTree | 60 | 0.4210526 |
| A1_shared_species_all | 60 shared species (6 trees) | RF | deVos | FocalTree | 60 | 0.2280702 |
| A1_shared_species_all | 60 shared species (6 trees) | RF | Carruthers | FocalTree | 60 | 0.5087719 |
| A1_shared_species_all | 60 shared species (6 trees) | RF | Thompson | Zuntini | 60 | 0.2631579 |

Table 1. Pairwise tree distances: normalized RF and DPI across
comparison sets (first six rows). {.table style="width:100%;"}

Full pairwise distance matrices across all tree pairs and both metrics
(`RF` and `DPI`) are exported to
`TABLE_pairwise_tree_distances_main.csv` alongside
`FIG_tree_space_main.pdf`. Because global tree-to-tree distances
summarize aggregate bipartition discordance without pinpointing which
lineages conflict, the final section audits monophyly genus by genus
across the ML tree.

### Monophyly of the genera

Across the `102` accepted Cactaceae genera sampled by two or more
species in the ML tree (`phylocactus_ml_tree.tree`, rooted on
Talinaceae), `39` do not form a single clade on the raw binary topology.
For `27` of those `39` genera, however, apparent non-monophyly rests
exclusively on weakly supported bifurcations with `FBP < 70`. When nodes
below `FBP 70` are collapsed into soft polytomies, all `27` genera
become compatible with monophyly, pointing to sparse locus coverage
rather than supported conflict against generic circumscription. The
largest examples in this unresolved class are *Mammillaria* (`118`
sampled species, `52` single-locus), *Pilosocereus* (`37` species across
`8` fragments, maximum contradicting `FBP = 7`), *Selenicereus*,
*Cochemiea* and *Parodia*.

The remaining `12` non-monophyletic genera are contradicted by at least
one unconstrained node with `FBP >= 70`, and distinguishing
**paraphyletic evolutionary grades** from **polyphyletic fragmentation**
clarifies their systematic status. Five supported cases form classic
Cactaceae paraphyletic grades in which a morphologically specialized
segregate genus nests inside a broader ancestral genus with strong
plastid support, leaving the enclosing genus as an evolutionary grade
rather than a clade. Those five grades comprise *Carnegiea* nested
within *Pachycereus* (`FBP 97`), *Rimacactus* within *Eriosyce*
(`FBP 96`), *Rauhocereus* within *Espostoa* (`FBP 87`), *Obregonia*
within *Lophophora* (`FBP 72`), and *Borzicactus* within *Matucana*
(`FBP 71`).

Other supported conflicts reflect reciprocal interdigitation or
polyphyletic separation across two or more clades, including
*Cephalocereus* and *Lophocereus* (`FBP 89` and `72`), *Rapicactus* and
*Acharagma* (`FBP 87` and `85`), *Homalocephala* relative to
*Astrophytum* and *Echinocactus* (`FBP 85`), and *Echinopsis* with
*Chamaecereus* (`FBP 70`). Because each conflict involves only a handful
of GenBank accessions, topology alone cannot separate genuine generic
paraphyly or plastid capture from misidentified herbarium or
horticultural submissions or composite species terminals assembled in
Stage 1. When the `214` single-locus terminals are removed, `32` genera
remain non-monophyletic, four recover monophyly (*Homalocephala*,
*Cochemiea*, *Parodia* and *Rebutia*), and three drop below two sampled
species.

In the audit table below, `Fragments` counts maximal single-genus
clades, `Highest FBP of a contradicting clade` records the strongest
unconstrained node uniting part of the genus with another accepted
genus, and `Reading` separates supported topological conflict
(`FBP >= 70`) from unresolved soft polytomies (`FBP < 70`). To turn the
same curated Stage 1 GenBank clusters into a 15-locus reference library
capable of auditing mislabelled accessions and classifying unknown
cactus specimens, continue to [Tutorial 5: Molecular identification of
cacti (DNA
barcoding)](https://beeamerino.github.io/PhyloCactus/articles/tutorial-5-cactus-phylogeny-barcoding.html).

| Genus | Species in the tree | Fragments | Single-locus species | Highest FBP of a contradicting clade | Other genera in that clade | Without single-locus terminals | Reading |
|----|----|----|----|----|----|----|----|
| *Eriosyce* | 41 | 5 | 1 | 96 | *Rimacactus* | not monophyletic | supported conflict (paraphyletic grade, FBP \>= 70) |
| *Matucana* | 17 | 5 | 0 | 71 | *Borzicactus* | not monophyletic | supported conflict (paraphyletic grade, FBP \>= 70) |
| *Cephalocereus* | 13 | 2 | 0 | 89 | *Lophocereus* | not monophyletic | supported conflict (FBP \>= 70) |
| *Espostoa* | 11 | 7 | 0 | 87 | *Rauhocereus* | not monophyletic | supported conflict (paraphyletic grade, FBP \>= 70) |
| *Echinopsis* | 10 | 2 | 0 | 70 | *Chamaecereus* | not monophyletic | supported conflict (FBP \>= 70) |
| *Pachycereus* | 5 | 2 | 0 | 97 | *Carnegiea* | not monophyletic | supported conflict (paraphyletic grade, FBP \>= 70) |
| *Rapicactus* | 5 | 3 | 3 | 87 | *Acharagma* | not monophyletic | supported conflict (FBP \>= 70) |
| *Homalocephala* | 3 | 2 | 1 | 85 | *Astrophytum*, *Echinocactus* | monophyletic | supported conflict (FBP \>= 70) |
| *Lophocereus* | 3 | 2 | 0 | 89 | *Cephalocereus* | not monophyletic | supported conflict (FBP \>= 70) |
| *Lophophora* | 3 | 3 | 2 | 72 | *Obregonia* | fewer than 2 species | supported conflict (paraphyletic grade, FBP \>= 70) |
| *Acharagma* | 2 | 2 | 0 | 87 | *Rapicactus* | not monophyletic | supported conflict (FBP \>= 70) |
| *Chamaecereus* | 2 | 2 | 0 | 70 | *Echinopsis* | not monophyletic | supported conflict (FBP \>= 70) |
| *Mammillaria* | 118 | 29 | 52 | 52 | *Cochemiea* | not monophyletic | unresolved (soft polytomy) |
| *Pilosocereus* | 37 | 8 | 1 | 7 | *Discocactus*, *Xiquexique* | not monophyletic | unresolved (soft polytomy) |
| *Selenicereus* | 28 | 2 | 2 | 66 | *Armatocereus* | not monophyletic | unresolved (soft polytomy) |
| *Cochemiea* | 22 | 11 | 3 | 52 | *Mammillaria* | monophyletic | unresolved (soft polytomy) |
| *Parodia* | 19 | 5 | 8 | 48 | *Yavia* | monophyletic | unresolved (soft polytomy) |
| *Ferocactus* | 17 | 11 | 9 | 54 | *Stenocactus* | not monophyletic | unresolved (soft polytomy) |
| *Stenocereus* | 16 | 3 | 6 | 51 | *Myrtillocactus*, *Polaskia*, *Escontria* | not monophyletic | unresolved (soft polytomy) |
| *Cereus* | 12 | 6 | 3 | 46 | *Micranthocereus* | not monophyletic | unresolved (soft polytomy) |
| *Borzicactus* | 10 | 2 | 0 | 37 | *Matucana* | not monophyletic | unresolved (soft polytomy) |
| *Acanthocereus* | 9 | 2 | 0 | 3 | *Selenicereus*, *Disocactus*, *Epiphyllum*, *Weberocereus*, *Pseudorhipsalis*, *Kimnachia* | not monophyletic | unresolved (soft polytomy) |
| *Cleistocactus* | 9 | 2 | 0 | 48 | *Weberbauerocereus* | not monophyletic | unresolved (soft polytomy) |
| *Pelecyphora* | 9 | 2 | 1 | 17 | *Coryphantha*, *Mammillaria* | not monophyletic | unresolved (soft polytomy) |
| *Leucostele* | 7 | 2 | 4 | 29 | *Harrisia* | not monophyletic | unresolved (soft polytomy) |
| *Thelocactus* | 7 | 6 | 1 | 47 | *Ferocactus* | not monophyletic | unresolved (soft polytomy) |
| *Weberbauerocereus* | 7 | 3 | 1 | 48 | *Cleistocactus* | not monophyletic | unresolved (soft polytomy) |
| *Armatocereus* | 5 | 3 | 1 | 66 | *Selenicereus* | not monophyletic | unresolved (soft polytomy) |
| *Melocactus* | 5 | 2 | 2 | 64 | *Arrojadoa* | not monophyletic | unresolved (soft polytomy) |
| *Oreocereus* | 5 | 3 | 0 | 60 | *Matucana*, *Haageocereus*, *Oroya*, *Pygmaeocereus*, *Cremnocereus*, *Mila* | not monophyletic | unresolved (soft polytomy) |
| *Browningia* | 4 | 3 | 1 | 21 | *Rebutia* | not monophyletic | unresolved (soft polytomy) |
| *Xiquexique* | 4 | 3 | 0 | 9 | *Discocactus* | not monophyletic | unresolved (soft polytomy) |
| *Cipocereus* | 3 | 2 | 2 | 26 | *Cereus* | fewer than 2 species | unresolved (soft polytomy) |
| *Rebutia* | 3 | 2 | 1 | 36 | *Gymnocalycium*, *Aylostera* | monophyletic | unresolved (soft polytomy) |
| *Discocactus* | 2 | 2 | 0 | 29 | *Melocactus* | not monophyletic | unresolved (soft polytomy) |
| *Facheiroa* | 2 | 2 | 1 | 6 | *Pilosocereus*, *Discocactus*, *Xiquexique* | fewer than 2 species | unresolved (soft polytomy) |
| *Neowerdermannia* | 2 | 2 | 0 | 54 | *Eriosyce*, *Rimacactus* | not monophyletic | unresolved (soft polytomy) |
| *Polaskia* | 2 | 2 | 0 | 40 | *Myrtillocactus* | not monophyletic | unresolved (soft polytomy) |
| *Salmonopuntia* | 2 | 2 | 0 | 24 | *Opuntia*, *Tacinga*, *Consolea*, *Brasiliopuntia* | not monophyletic | unresolved (soft polytomy) |

## References

- Amaral *et al*., 2022. Spatial patterns of evolutionary diversity in
  Cactaceae show low ecological representation within protected areas.
  *Biological Conservation*, 273, 109677.
  <https://doi.org/10.1016/j.biocon.2022.109677>
- Carruthers *et al*., 2026. A large phylogenetic tree for
  euphyllophytes. *Applications in Plant Sciences*, e70092.
  <https://doi.org/10.1002/aps3.70092>
- de Vos *et al*., 2025. Phylogenomics and classification of Cactaceae
  based on hundreds of nuclear genes. *Plant Systematics and Evolution*,
  311(5), 28. <https://doi.org/10.1007/s00606-025-01948-z>
- Hoang *et al*., 2018. UFBoot2: improving the ultrafast bootstrap
  approximation. *Molecular Biology and Evolution*, 35(2), 518–522.
  <https://doi.org/10.1093/molbev/msx281>
- Korotkova *et al*., 2021. Cactaceae at Caryophyllales.org – a dynamic
  online species-level taxonomic backbone for the family. *Willdenowia*,
  51(2), 251–270. <https://doi.org/10.3372/wi.51.51208>
- Kubatko & Degnan, 2007. Inconsistency of phylogenetic estimates from
  concatenated data under coalescence. *Systematic Biology*, 56(1),
  17–24. <https://doi.org/10.1080/10635150601146041>
- Minh *et al*., 2013. Ultrafast approximation for phylogenetic
  bootstrap. *Molecular Biology and Evolution*, 30(5), 1188–1195.
  <https://doi.org/10.1093/molbev/mst024>
- Ramírez-Barahona *et al*., 2020. The delayed and geographically
  heterogeneous diversification of flowering plant families. *Nature
  Ecology & Evolution*, 4(9), 1232–1238.
  <https://doi.org/10.1038/s41559-020-1241-3>
- Robinson & Foulds, 1981. Comparison of phylogenetic trees.
  *Mathematical Biosciences*, 53(1–2), 131–147.
  <https://doi.org/10.1016/0025-5564(81)90043-2>
- Smith, 2020. Information theoretic generalized Robinson–Foulds metrics
  for comparing phylogenetic trees. *Bioinformatics*, 36(20), 5007–5013.
  <https://doi.org/10.1093/bioinformatics/btaa614>
- Thompson *et al*., 2026. CactEcoDB: trait, spatial, environmental,
  phylogenetic and diversification data for the cactus family.
  *Scientific Data*, 13(1), 623.
  <https://doi.org/10.1038/s41597-026-06936-7>
- Zhang *et al*., 2018. ASTRAL-III: polynomial time species tree
  reconstruction from partially resolved gene trees. *BMC
  Bioinformatics*, 19(Suppl 6), 153.
  <https://doi.org/10.1186/s12859-018-2129-y>
- Zuntini *et al*., 2024. Phylogenomics and the rise of the angiosperms.
  *Nature*, 629(8013), 843–850.
  <https://doi.org/10.1038/s41586-024-07324-0>
