# Comparative Tree-Space Projection and Topological Validation Pipeline

Compares the focal tree produced by `PhyloCactus` with published
phylogenies (Amaral *et al*. 2022, Thompson *et al*. 2024, Zuntini *et
al*. 2024, de Vos *et al*. 2025, Carruthers *et al*. 2026). Outgroup
terminals outside `family` are dropped without pre-pruning published
trees against the species checklist: because the focal tree is already
curated against the checklist (Korotkova *et al*., 2021), any species
shared with the focal tree is accepted in the checklist, while retaining
non-checklist names inside `family` preserves shared genera and allows
evaluating taxonomic and sampling differences across the full trees.

## Usage

``` r
validate_phylogenies(
  trees_mapping_list,
  checklist_csv,
  constraints_map,
  out_dir,
  min_tips = 4L,
  pruning_strategy = c("common_set", "pairwise"),
  rooting_genus = "Leuenbergeria",
  tree_labels = NULL,
  family = "Cactaceae",
  mined_trees = c("FocalTree", "Thompson", "Amaral", "Carruthers")
)
```

## Arguments

- trees_mapping_list:

  Named list of file paths pointing to Newick/Nexus reference trees and
  focal tree.

- checklist_csv:

  Character. Path to accepted botanical checklist CSV or Excel file
  (Korotkova *et al*., 2021), used to identify accepted genera and
  species of `family` and to audit non-checklist names without pruning
  them.

- constraints_map:

  Character. Path to the taxonomy mapping CSV file
  (`cactus_constraints.csv`).

- out_dir:

  Character. Destination directory path to save validation output
  tables, tree-space plots, and logs.

- min_tips:

  Integer. Minimum number of shared tips for comparisons. Defaults to
  `4L`.

- pruning_strategy:

  Character. Retained for backward compatibility (`"common_set"` or
  `"pairwise"`). Sets `A1` to `A3` have identical terminal sets across
  their trees by construction, and `A4` compares all present species of
  the full `family` trees without pruning unshared terminals.

- rooting_genus:

  Character. Genus whose terminals root every exported `family` tree.
  Defaults to `"Leuenbergeria"`. Distances and tree-space projections
  are computed on unrooted trees and do not depend on this rooting.

- tree_labels:

  Named character vector or `NULL`. Legend labels for the trees in the
  tree-space figure.

- family:

  Character. Target family isolated before comparison. Defaults to
  `"Cactaceae"`.

- mined_trees:

  Character vector naming the GenBank-mined species-level trees compared
  in set `A2`. Defaults to
  `c("FocalTree", "Thompson", "Amaral", "Carruthers")`.

## Value

A named list containing file paths for generated tables (`tables`),
figures (`figures`), trees (`trees`), and the combined ggplot object
(`plot`).

## Details

Pairwise distances are computed on unrooted trees across four comparison
sets and projected into tree space by classical multidimensional scaling
(MDS): `A1_shared_species_all` (species shared across all trees),
`A2_shared_species_mined` (species shared across the GenBank-mined
species-level trees `mined_trees`), `A3_shared_genera` (one
representative species per genus shared across all trees), and
`A4_all_present_species` (all present species across the full `family`
trees, evaluated with the extended full-tree total-split Robinson-Foulds
distance and normalized Different Phylogenetic Information).

## References

Korotkova, N., Aquino, D., Arias, S., Eggli, U., Franck, A.,
Gómez-Hinostrosa, C., Guerrero, P. C., Hernández, H. M., Kohlbecker, A.,
Köhler, M., Luther, K., Majure, L. C., Müller, A., Metzing, D.,
Nyffeler, R., Sánchez, D., Schlumpberger, B. O., & Berendsohn, W. G.
(2021). Cactaceae at Caryophyllales.org, a dynamic online species-level
taxonomic backbone for the family. *Willdenowia*, 51(2), 251-270.
[doi:10.3372/wi.51.51208](https://doi.org/10.3372/wi.51.51208)

Robinson, D. F., & Foulds, L. R. (1981). Comparison of phylogenetic
trees. *Mathematical Biosciences*, 53(1-2), 131-147.
[doi:10.1016/0025-5564(81)90043-2](https://doi.org/10.1016/0025-5564%2881%2990043-2)

Smith, M. R. (2020). Information theoretic generalized Robinson-Foulds
metrics for comparing phylogenetic trees. *Bioinformatics*, 36(20),
5007-5013.
[doi:10.1093/bioinformatics/btaa614](https://doi.org/10.1093/bioinformatics/btaa614)

## Examples

``` r
if (FALSE) { # \dontrun{
validate_phylogenies(
  trees_mapping_list = list(
    FocalTree = "bestTree.tree",
    Amaral = "Tree_80MD.tre"
  ),
  checklist_csv = "checklist.csv",
  constraints_map = "taxonomy.csv",
  out_dir = "10_Validation"
)
} # }
```
