# Concatenate Locus Alignments and Build Partition Coordinate Maps

Concatenates individual orthologous locus alignments end to end into a
multilocus supermatrix. Each locus is a partition, so substitution
models can differ among loci. Exports one coordinate map per partition
format: a RAxML-style map (`PARTITION_raxml_style.txt`) read by
`RAxML-NG`, `ModelTest-NG` and `IQ-TREE`, and a NEXUS SETS block
(`PARTITION_nexus_charset.nex`). Configuration scripts for
`PartitionFinder2` and `MrBayes` are exported separately under their
program names.

## Usage

``` r
run_concatenation_pipeline(
  input_dir,
  output_dir,
  outgroup_pattern = NULL,
  min_coverage = 0.2,
  exclude_markers = NULL,
  registry_file = NULL
)
```

## Arguments

- input_dir:

  Character. Path to directory containing curated, aligned locus FASTA
  files.

- output_dir:

  Character. Path to destination root directory for concatenated
  alignments and partition maps.

- outgroup_pattern:

  Character, named character vector, or `NULL`. Regular expression
  identifying outgroup terminals, or a named character vector of
  expressions (e.g.
  `c(Anacampserotaceae = "...", Portulacaceae = "...", Talinaceae = "...")`),
  which also adds per-group coverage columns. When supplied,
  [`report_marker_group_coverage()`](https://beeamerino.github.io/PhyloCactus/reference/report_marker_group_coverage.md)
  runs before concatenation and its table is written to
  `logs_and_qc/SUPP_TABLE_marker_group_coverage.csv`. Defaults to
  `NULL`.

- min_coverage:

  Numeric. Fraction of non-gap, non-missing characters at which a
  terminal counts as covered by a marker, passed to
  [`report_marker_group_coverage()`](https://beeamerino.github.io/PhyloCactus/reference/report_marker_group_coverage.md).
  Defaults to `0.2`.

- exclude_markers:

  Character vector or `NULL`. Markers to leave out of the supermatrix,
  named as they appear in the alignment file names without the `Masked_`
  prefix and without the extension. The files are not modified or
  removed, so an excluded locus remains available for other analyses;
  only this supermatrix is built without it. The excluded markers are
  named in the run log and listed in
  `logs_and_qc/TABLE_markers_excluded.csv`. A name that matches no
  alignment raises a warning, not an error, so a typo is visible.
  Defaults to `NULL`.

- registry_file:

  Character or `NULL`. The sequence registry of Module 4
  (`TABLE_sequence_registry_with_acceptance.csv`), read for the
  acceptance status and accession of each terminal in the species-marker
  summary. `NULL` (default) looks for it where the tutorials write it,
  `4_Cleaned/tables/` or `4_Cleaned/` two levels above `input_dir`;
  without it the summary has no status or accession columns. The
  accession of a species and marker is that of the record the registry
  marks `exported` (0.5.6); a registry written before 0.5.6 has no such
  column, and its accession is then the alphabetically first of the
  species and marker, with a warning.

  Terminal labels are the species names with every character other than
  a letter or a digit turned into an underscore, so a hyphenated epithet
  is written with an underscore (`Opuntia_ficus_indica`), the convention
  of
  [`standardize_taxon()`](https://beeamerino.github.io/PhyloCactus/reference/standardize_taxon.md),
  of the constraint table and of the distributed trees.

## Value

A data frame containing supermatrix dimensions, taxon coverage, and
locus partition bounds.

## Examples

``` r
if (FALSE) { # \dontrun{
run_concatenation_pipeline(
  input_dir = "5_MAFFT_Cleaned/aligned_markers",
  output_dir = "6_Concatenated"
)

# A dating matrix without the nuclear locus whose outgroup sequences are of uncertain homology.
run_concatenation_pipeline(
  input_dir = "5_MAFFT_Cleaned/aligned_markers",
  output_dir = "6_Concatenated_dating",
  exclude_markers = "phyC"
)
} # }
```
