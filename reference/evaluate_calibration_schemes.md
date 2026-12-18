# Evaluate Secondary Calibration Schemes on the ACP Crown

Dates or summarizes the maximum-likelihood phylogeny and temporal
bootstrap replicates across the three published secondary calibration
schemes stored in `calibrations_bounds.csv`, returning node ages and
replicate intervals for five focal divergences.

## Usage

``` r
evaluate_calibration_schemes(
  output_dir = "7_Phylogenetics",
  run_prefix = "cactus",
  supermatrix_file = file.path("6_Concatenated", "concatenated_alignments",
    "ALIGNMENT_supermatrix.phy"),
  dating_dir = "8_Dating",
  scheme_dirs = c("Zuntini2024_young", "RamirezBarahona2020", "Arakaki2011"),
  calibrations_file = system.file("extdata", "calibrations_bounds.csv", package =
    "PhyloCactus"),
  constraints_file = system.file("extdata", "cactus_constraints.csv", package =
    "PhyloCactus"),
  outgroup_pattern = "^(Talinum|Talinella)_",
  treepl_bin = Sys.getenv("PATH_TREEPL", "treePL"),
  num_bs = 100L,
  seed = 79992967L,
  nthreads = 8L,
  smoothing_values = c(1e-14, 1e-12, 1e-10, 1e-08, 1e-06, 1e-05, 1e-04, 0.01, 1, 10, 100),
  write_table = TRUE,
  table_file = file.path(dating_dir, "TABLE_ages_calibration_schemes.csv"),
  verify_bundled_scheme1 = TRUE,
  overwrite = FALSE
)
```

## Arguments

- output_dir:

  Character. Directory containing the Module 7 to 9 phylogenetic outputs
  passed to
  [`resolve_run_paths()`](https://beeamerino.github.io/PhyloCactus/reference/resolve_run_paths.md)
  whenever `treePL` dating must be executed. Defaults to
  `"7_Phylogenetics"`.

- run_prefix:

  Character. Filename prefix of the phylogenetic run passed to
  [`resolve_run_paths()`](https://beeamerino.github.io/PhyloCactus/reference/resolve_run_paths.md).
  Defaults to `"cactus"`.

- supermatrix_file:

  Character. Path to the concatenated PHYLIP supermatrix passed to
  [`resolve_run_paths()`](https://beeamerino.github.io/PhyloCactus/reference/resolve_run_paths.md).
  Defaults to
  `file.path("6_Concatenated", "concatenated_alignments", "ALIGNMENT_supermatrix.phy")`.

- dating_dir:

  Character. Parent directory holding one subfolder per calibration
  scheme. Defaults to `"8_Dating"`.

- scheme_dirs:

  Character vector. Subfolder names inside `dating_dir`, ordered to
  match `_calibration_scheme_1` through `_calibration_scheme_<k>` in
  `calibrations_file`. Defaults to
  `c("Zuntini2024_young", "RamirezBarahona2020", "Arakaki2011")`.

- calibrations_file:

  Character. Path to the calibration bounds CSV table. Defaults to
  `system.file("extdata", "calibrations_bounds.csv", package = "PhyloCactus")`.

- constraints_file:

  Character. Path to the taxonomic constraint mapping CSV table used to
  resolve clade terminal sets via
  [`calibration_tips()`](https://beeamerino.github.io/PhyloCactus/reference/calibration_tips.md).
  Defaults to
  `system.file("extdata", "cactus_constraints.csv", package = "PhyloCactus")`.

- outgroup_pattern:

  Character. Regular expression passed to
  [`resolve_rooting_outgroup()`](https://beeamerino.github.io/PhyloCactus/reference/resolve_rooting_outgroup.md)
  when dating runs. Defaults to `"^(Talinum|Talinella)_"`.

- treepl_bin:

  Character. Name or path of the `treePL` executable. Defaults to
  `Sys.getenv("PATH_TREEPL", "treePL")`.

- num_bs:

  Integer or `NULL`. Number of temporal bootstrap replicates dated per
  scheme by
  [`automate_treePL()`](https://beeamerino.github.io/PhyloCactus/reference/automate_treePL.md).
  Defaults to `100L`.

- seed:

  Integer. Random seed passed to
  [`automate_treePL()`](https://beeamerino.github.io/PhyloCactus/reference/automate_treePL.md).
  Defaults to `79992967L` (the seed of the reference run).

- nthreads:

  Integer. Thread count written to `nthreads =` in each generated
  `treePL` configuration file. Defaults to `8L`.

- smoothing_values:

  Numeric vector or `NULL`. Smoothing grid evaluated by
  [`report_smoothing_sensitivity()`](https://beeamerino.github.io/PhyloCactus/reference/report_smoothing_sensitivity.md)
  after dating a scheme; `NULL` skips the sensitivity sweep. Defaults to
  `c(1e-14, 1e-12, 1e-10, 1e-8, 1e-6, 1e-5, 1e-4, 1e-2, 1, 10, 100)`.

- write_table:

  Logical. If `TRUE` (the default), writes the summary data frame to
  `table_file`.

- table_file:

  Character. Destination CSV path written when `write_table = TRUE`.
  Defaults to
  `file.path(dating_dir, "TABLE_ages_calibration_schemes.csv")`.

- verify_bundled_scheme1:

  Logical. If `TRUE` (the default) and Scheme 1 holds
  `dated_summary_hpd.tree` while `treeio` is installed, verifies that
  its extracted node heights match the bundled
  `phylocactus_chronogram_hpd.tree` within `1e-12`.

- overwrite:

  Logical. If `FALSE` (the default), reuses existing
  `BestTree_treePL.tree` and `bsTree_treePL.tree` files in each scheme
  directory without re-running `treePL`. If `TRUE`, removes prior
  chronograms and `auto_results` in each scheme directory and
  re-executes dating.

## Value

A `data.frame` with `5 * length(scheme_dirs)` rows and 11 columns:
`scheme`, `scheme_dir`, `fixed_age`, `node`, `age_ml`, `lo95`, `hi95`,
`n_replicates`, `age_ta_mean`, `ta_lo95` and `ta_hi95`.

## Details

Date and Summarize Chronograms Across Secondary Calibration Schemes

Cactaceae lack an internal macrofossil record that can be assigned
unambiguously to a crown clade inside the family, so `PhyloCactus`
anchors the temporal scale of its chronogram with a single fixed
secondary age (`min` equal to `max` in `treePL`) on `ACP_root`, the
crown node uniting Anacampserotaceae, Cactaceae and Portulacaceae, while
leaving every node inside Cactaceae uncalibrated. Each scheme is
identified in `calibrations_file` by the suffix
`_calibration_scheme_<k>` in its `reference` column:

1.  Scheme 1 (`Zuntini2024_young`, `53.22 Ma`): stem age of Cactaceae on
    the `treePL`-dated Angiosperms353 young chronogram (maximum `154 Ma`
    at the angiosperm crown) of Zuntini *et al*. (2024, Supplementary
    Table 3). On topologies where Cactaceae is sister to
    Anacampserotaceae plus Portulacaceae, the stem of Cactaceae
    coincides with the `ACP_root` crown. This is the primary
    configuration of the distributed reference chronogram.

2.  Scheme 2 (`RamirezBarahona2020`, `41.82 Ma`): stem age of
    Portulacaceae on the `BEAST` maximum clade credibility chronogram
    `RC_complete` of Ramirez-Barahona *et al*. (2020, `Data4_Ages.xlsx`,
    column `Stem_BEAST`), where Cactaceae groups with Anacampserotaceae
    and the stem of Portulacaceae marks `ACP_root`.

3.  Scheme 3 (`Arakaki2011`, `37.0 Ma`): point estimate for the ACP
    crown from Arakaki *et al*. (2011, Table S4), applied as a fixed
    point age without its `31.90` to `42.10 Ma` interval.

When `overwrite = FALSE` and every scheme folder
`file.path(dating_dir, scheme_dirs[k])` already holds
`BestTree_treePL.tree` and `bsTree_treePL.tree`, the function reads
those chronograms directly without calling `treePL`. When
`overwrite = TRUE` or a scheme folder lacks `BestTree_treePL.tree`, it
resolves the analysed supermatrix header and input trees with
[`resolve_run_paths()`](https://beeamerino.github.io/PhyloCactus/reference/resolve_run_paths.md),
writes `calibrations_used.csv` and `calibrations_treePL_fulltips.cfg`,
executes
[`automate_treePL()`](https://beeamerino.github.io/PhyloCactus/reference/automate_treePL.md),
and runs
[`report_smoothing_sensitivity()`](https://beeamerino.github.io/PhyloCactus/reference/report_smoothing_sensitivity.md)
over `smoothing_values`.

Across all schemes, node ages are tabulated for five nested divergences
defined from `constraints_file`: `root` (the crown of the ACPT clade
when rooted on Talinaceae), `Cactaceae_crown`,
`Cactoideae_without_Blossfeldia_crown` (Cacteae plus core Cactoideae),
`Cacteae_crown` and `Opuntioideae_crown`. Whenever `TreeAnnotator`
(`BEAST` 2.7) output `dated_summary_hpd.tree` is present inside a scheme
folder and `treeio` is installed, mean node heights and
`height_0.95_HPD` bounds are extracted alongside the maximum-likelihood
chronogram ages and the `2.5%` and `97.5%` quantiles of the dated
replicates.

Because penalized likelihood is not strictly scale-invariant under its
rate-roughness penalty, ages across schemes depart slightly from exact
proportionality and remain conditional on each fixed anchor. As an
external paleobotanical check, tricolpate fossil pollen recovered from
`15.6 Ma` evaporites of the Tehuacan Formation by Ramirez-Arriaga *et
al*. (2026) and compared by those authors with *Cephalocereus* and
*Mammillaria* implies an exploratory minimum of `15.6 Ma` on
`Cactoideae_without_Blossfeldia_crown` (the most recent common ancestor
uniting Pachycereeae and Cacteae on this topology); any calibration
scheme returning that crown younger than `15.6 Ma` would conflict with
that placement assumption.

## References

Arakaki, M., Christin, P.-A., Nyffeler, R., Lendel, A., Eggli, U.,
Ogburn, R. M., Spriggs, E., Moore, M. J., & Edwards, E. J. (2011).
Contemporaneous and recent radiations of the world's major succulent
plant lineages. *Proceedings of the National Academy of Sciences of the
United States of America*, 108(20), 8379-8384.
[doi:10.1073/pnas.1100628108](https://doi.org/10.1073/pnas.1100628108)

Ramirez-Arriaga, E., Martinez-Hernandez, E., Valiente-Banuet, A., *et
al*. (2026). Cactaceae fossil pollen grains recovered from 15.6-Ma
evaporites in south-central Mexico. *Review of Palaeobotany and
Palynology*, 344, 105463.
[doi:10.1016/j.revpalbo.2025.105463](https://doi.org/10.1016/j.revpalbo.2025.105463)

Ramirez-Barahona, S., Sauquet, H., & Magallon, S. (2020). The delayed
and geographically heterogeneous diversification of flowering plant
families. *Nature Ecology & Evolution*, 4(9), 1232-1238.
[doi:10.1038/s41559-020-1241-3](https://doi.org/10.1038/s41559-020-1241-3)

Zuntini, A. R., Carruthers, T., Maurin, O., *et al*. (2024).
Phylogenomics and the rise of the angiosperms. *Nature*, 629(8013),
843-850.
[doi:10.1038/s41586-024-07324-0](https://doi.org/10.1038/s41586-024-07324-0)

## See also

[`automate_treePL()`](https://beeamerino.github.io/PhyloCactus/reference/automate_treePL.md),
[`report_smoothing_sensitivity()`](https://beeamerino.github.io/PhyloCactus/reference/report_smoothing_sensitivity.md),
[`calibration_tips()`](https://beeamerino.github.io/PhyloCactus/reference/calibration_tips.md).

## Examples

``` r
tmp_dating <- file.path(tempdir(), "phylocactus_cal_schemes_example")
unlink(tmp_dating, recursive = TRUE)
nwk <- paste0(
  "((Talinum_afrum:1,Talinum_arnottii:1):0.4,",
  "(Leuenbergeria_bleo:1.2,((Airampoa_corrugata:0.5,Airampoa_erectoclada:0.5):0.5,",
  "((Acharagma_aguirreanum:0.4,Acharagma_roseanum:0.4):0.3,",
  "(Acanthocalycium_leucanthum:0.4,Acanthocalycium_spiniflorum:0.4):0.3):0.3):0.2):0.2);"
)
base_tr <- ape::read.tree(text = nwk)
schemes <- c("Zuntini2024_young", "RamirezBarahona2020", "Arakaki2011")
scales <- c(53.22 / 1.2, 41.82 / 1.2, 37.0 / 1.2)
for (i in seq_along(schemes)) {
  d <- file.path(tmp_dating, schemes[i])
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  tr_ml <- base_tr
  tr_ml$edge.length <- tr_ml$edge.length * scales[i]
  ape::write.tree(tr_ml, file.path(d, "BestTree_treePL.tree"))
  reps <- list(tr_ml, tr_ml)
  class(reps) <- "multiPhylo"
  ape::write.tree(reps, file.path(d, "bsTree_treePL.tree"))
}
tab <- evaluate_calibration_schemes(
  dating_dir = tmp_dating,
  write_table = FALSE,
  verify_bundled_scheme1 = FALSE
)
#> 
#> === Scheme 1: Zuntini_2024_SupplTab3_Cactaceae_stem_young_tree_53.22_FIXED_calibration_scheme_1 ===
#> /tmp/Rtmpk60anz/phylocactus_cal_schemes_example/Zuntini2024_young already holds BestTree_treePL.tree: not dated again
#> 
#> === Scheme 2: Ramirez-Barahona_2020_RC_complete_Portulacaceae_Stem_BEAST_point_41.82_FIXED_calibration_scheme_2 ===
#> /tmp/Rtmpk60anz/phylocactus_cal_schemes_example/RamirezBarahona2020 already holds BestTree_treePL.tree: not dated again
#> 
#> === Scheme 3: Arakaki_2011_TableS4_Anacampserotaceae_stem_37.0_ACP_crown_FIXED_calibration_scheme_3 ===
#> /tmp/Rtmpk60anz/phylocactus_cal_schemes_example/Arakaki2011 already holds BestTree_treePL.tree: not dated again
head(tab)
#>   scheme          scheme_dir fixed_age                                 node
#> 1      1   Zuntini2024_young  53.22355                                 root
#> 2      1   Zuntini2024_young  53.22355                      Cactaceae_crown
#> 3      1   Zuntini2024_young  53.22355 Cactoideae_without_Blossfeldia_crown
#> 4      1   Zuntini2024_young  53.22355                        Cacteae_crown
#> 5      1   Zuntini2024_young  53.22355                   Opuntioideae_crown
#> 6      2 RamirezBarahona2020  41.82341                                 root
#>   age_ml   lo95   hi95 n_replicates age_ta_mean ta_lo95 ta_hi95
#> 1 62.090 62.090 62.090            2          NA      NA      NA
#> 2 53.220 53.220 53.220            2          NA      NA      NA
#> 3 31.045 31.045 31.045            2          NA      NA      NA
#> 4 17.740 17.740 17.740            2          NA      NA      NA
#> 5 22.175 22.175 22.175            2          NA      NA      NA
#> 6 48.790 48.790 48.790            2          NA      NA      NA
unlink(tmp_dating, recursive = TRUE)
```
