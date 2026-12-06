# Assemble Outgroup Sequence Clusters via phylotaR

Retrieves orthologous sequence clusters for specified outgroup lineages
(e.g., *Portulaca*, *Anacampseros*, *Talinopsis*, *Grahamia*, *Talinum*,
*Talinella*) matching the locus target constraints defined for the focal
ingroup. Outer reference sampling provides phylogenetically informative
root positions necessary for maximum-likelihood tree search and
divergence time estimation.

## Usage

``` r
assemble_outgroup_phylotar(
  wd_path,
  target_genes_file = NULL,
  genes_map_file = NULL,
  manual_exclusions_file = NULL,
  apply_manual_exclusions = TRUE,
  outgroups = c("107598", "107617", "107583", "3582", "107600", "108056"),
  force_download = FALSE,
  out_dir = "1_phylotaR_out_Outgroup",
  mnsql = 100L,
  mxsql = 5000L,
  notify = FALSE,
  notify_to = NULL,
  notify_credentials = NULL
)
```

## Arguments

- wd_path:

  Character. Path to the `phylotaR` workspace directory.

- target_genes_file:

  Character. Path to the target locus list text file. If `NULL`,
  defaults to package `inst/extdata/target_genes.txt`.

- genes_map_file:

  Character. Path to the gene synonymy mapping CSV file. If `NULL`,
  defaults to package `inst/extdata/genes_map.csv`.

- manual_exclusions_file:

  Character. Path to outgroup exclusions CSV file. If `NULL`, defaults
  to package `inst/extdata/manual_exclusions_outgroup.csv`.

- apply_manual_exclusions:

  Logical. Apply the curated accession exclusion list? Defaults to
  `TRUE`; see
  [`assemble_ingroup_phylotar()`](https://beeamerino.github.io/PhyloCactus/reference/assemble_ingroup_phylotar.md)
  for the provenance of these lists and for what setting it to `FALSE`
  is useful for.

- outgroups:

  Character vector of NCBI Taxonomy IDs for outgroup lineages. Defaults
  to `c("107598", "107617", "107583", "3582", "107600", "108056")`.

- force_download:

  Logical. Force fresh database retrieval instead of using local cache?
  Defaults to `FALSE`.

- out_dir:

  Character. Output directory path to save outgroup cluster tables and
  FASTA sequence files.

- mnsql, mxsql:

  Integer. Shortest and longest sequence, in bases, that a new mining
  keeps
  ([`phylotaR::setup()`](https://docs.ropensci.org/phylotaR/reference/setup.html));
  100 and 5000 by default. Used only when GenBank is mined.

- notify:

  Logical. Send an email through
  [`send_run_notification()`](https://beeamerino.github.io/PhyloCactus/reference/send_run_notification.md)
  when a mining ends or fails; reading an existing workspace sends
  nothing. Defaults to `FALSE`.

- notify_to, notify_credentials:

  Passed to
  [`send_run_notification()`](https://beeamerino.github.io/PhyloCactus/reference/send_run_notification.md)
  as `to` and `credentials`.

## Value

A list containing the processed outgroup cluster objects and retained
cluster IDs.

## Details

Records of more than 2000 bases (for example `matK` records that carry
the flanking `trnK` intron) are cut to the extent that the records of
2000 bases or fewer of the same marker cover, before one record per
species is kept, so that the records of a partition span the same
region. A long record that does not overlap that extent is left out, and
a marker with no record of 2000 bases or fewer gets no FASTA file. Every
long record, with what was done to it, is written to
`TABLE_LONG_RECORDS_CUT_OUTGROUP.csv` in `out_dir`, and the log gives
the counts.

Records are named `Genus_species|accession`, and one record per species
and marker is kept by the rule given in
[`assemble_ingroup_phylotar()`](https://beeamerino.github.io/PhyloCactus/reference/assemble_ingroup_phylotar.md).

## References

Bennett, D. J., Hettling, H., Silvestro, D., Zizka, A., Bacon, C. D.,
Faurby, S., ... & Antonelli, A. (2018). phylotaR: An automated pipeline
for retrieving orthologous DNA sequences from GenBank in R. *Life*,
8(2), 20. [doi:10.3390/life8020020](https://doi.org/10.3390/life8020020)

## Examples

``` r
if (FALSE) { # \dontrun{
assemble_outgroup_phylotar(
  wd_path = "0_phylotaR_raw_Outgroup",
  outgroups = c("3582", "107583")
)
} # }
```
