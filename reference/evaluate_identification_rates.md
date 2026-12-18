# Evaluate Specimen-Holdout Identification Rates of the Barcoding Library

Evaluates
[`identify_barcoding_query()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_query.md)
against two unthresholded forced-assignment baselines (`BLAST+`
`megablast` top hit and `MAFFT --add` nearest neighbour) on held-out
Sanger records of the finalized Module 14 reference library, removing
every library record that belongs to the query's own specimen.

## Usage

``` r
evaluate_identification_rates(
  library_dir = file.path("11_barcoding", "4_library"),
  threshold_dir = file.path("11_barcoding", "9_threshold"),
  output_dir = file.path("11_barcoding", "12_identification_rates"),
  specimens_file = file.path(output_dir, "TABLE_specimens.csv"),
  genus_only_loci = "rbcL",
  per_genus = 20L,
  workers = as.integer(Sys.getenv("PHYLOCACTUS_WORKERS", "8")),
  seed = 1L,
  blastn_bin = "blastn",
  makeblastdb_bin = "makeblastdb",
  mafft_bin = "mafft",
  overwrite = FALSE
)
```

## Arguments

- library_dir:

  Character. Path to the Step 4 finalized library directory containing
  `LIB_<locus>.fasta` and `UNMASKED_<locus>.fasta`. Defaults to
  `file.path("11_barcoding", "4_library")`.

- threshold_dir:

  Character or `NULL`. Path to the Step 9 threshold directory passed to
  [`identify_barcoding_query()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_query.md).
  Defaults to `file.path("11_barcoding", "9_threshold")`.

- output_dir:

  Character. Destination directory for the seven benchmark files.
  Defaults to `file.path("11_barcoding", "12_identification_rates")`.

- specimens_file:

  Character. Path to the cached GenBank specimen metadata CSV table
  (`sid`, `voucher`, `isolate`, `biosample`). Defaults to
  `file.path(output_dir, "TABLE_specimens.csv")`.

- genus_only_loci:

  Character vector. Loci restricted permanently to genus rank in
  [`identify_barcoding_query()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_query.md).
  Defaults to `"rbcL"`.

- per_genus:

  Integer. Maximum number of query records sampled per genus within each
  locus. Defaults to `20L`.

- workers:

  Integer. Number of parallel worker processes used for `BLAST+`
  threading and PSOCK nearest-neighbour `MAFFT --add` classification.
  Defaults to `as.integer(Sys.getenv("PHYLOCACTUS_WORKERS", "8"))`.

- seed:

  Integer. Random seed controlling query subsampling and `IdTaxa`
  training; session RNG state is restored on exit. Defaults to `1L`.

- blastn_bin:

  Character. Name or path of the `BLAST+` `blastn` executable. Defaults
  to `"blastn"`.

- makeblastdb_bin:

  Character. Name or path of the `BLAST+` `makeblastdb` executable.
  Defaults to `"makeblastdb"`.

- mafft_bin:

  Character. Name or path of the `MAFFT` executable. Defaults to
  `"mafft"`.

- overwrite:

  Logical. If `FALSE` (the default) and `TABLE_rates.csv` plus
  `TABLE_rates_rows.csv` already exist in `output_dir`, reads and
  returns the existing tables with an informational message. If `TRUE`,
  re-executes the full benchmark and overwrites the rate tables in
  `output_dir`.

## Value

Invisibly, a named list with six elements:

- `rates`:

  Data frame (`9` rows, `18` columns) of outcome counts, per-query rates
  and per-answer precision across `"IdTaxa"`, `"BLAST_top_hit"` and
  `"NN_no_threshold"` for strata `"present"`, `"absent"` and `"both"`
  (`TABLE_rates.csv`).

- `rows`:

  Data frame with one row per evaluated query (`29` columns) recording
  group sizes, specimen key, stratum, predictions and outcomes for all
  three methods (`TABLE_rates_rows.csv`).

- `by_locus`:

  Data frame of outcome counts and precision stratified by `method`,
  `locus` and `stratum` (`TABLE_rates_by_locus.csv`).

- `paired`:

  Data frame cross-tabulating `IdTaxa` outcomes against each baseline
  query by query (`TABLE_rates_paired.csv`).

- `timing`:

  Data frame of elapsed seconds per locus and method
  (`TABLE_rates_timing.csv`), or `NULL` if absent in reuse mode.

- `summary_lines`:

  Character vector of formatted benchmark summary lines written to
  `RESULT_rates.txt`.

## Details

Benchmark Specimen-Holdout Identification Rates Against Unthresholded
Baselines

Standard leave-one-accession-out cross-validation can retain duplicate
depositions from the same herbarium voucher or DNA isolate inside the
training alignment. To eliminate same-specimen leakage while testing the
exact user-facing identification path, this benchmark retrieves
`specimen_voucher`, `isolate` and `BioSample` qualifiers from GenBank
via `rentrez` (cached in `specimens_file`). Each library record is
assigned a specimen identifier built from its accepted species binomial
and normalized `specimen_voucher` key (collector surname plus collection
number when both are present, otherwise lowercase alphanumeric
characters), falling back to species plus `isolate`, and finally to
accession number when neither qualifier exists.

Queries are sampled deterministically from the unmasked Step 1 sequences
(`UNMASKED_<locus>.fasta`) with `set.seed(seed)` across loci and genera
sorted in `radix` order, drawing up to `per_genus` records per genus and
locus (`4,811` queries across `15` loci in `173` groups on the reference
library). Because
[`identify_barcoding_query()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_query.md)
trains `IdTaxa` per locus library, queries within each locus are
partitioned into disjoint groups containing at most one record per
species (`k`-th record of a species assigned to group `k`). Each group
is then evaluated against a reduced library from which every record
sharing a specimen with any query in the group has been removed. After
specimen removal, a query enters stratum `"present"` when at least one
conspecific sequence remains in the reduced training library, and
stratum `"absent"` otherwise.

Three classifiers are compared on the identical query-by-group
partitions:

1.  `IdTaxa`:
    [`identify_barcoding_query()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_query.md)
    with the Step 9 per-locus species confidence thresholds
    (`threshold_dir`) and genus-only restriction on `genus_only_loci`
    (`*rbcL*` by default).

2.  `BLAST_top_hit`: `BLAST+` `blastn` (`-task megablast`,
    `-max_hsps 1`, `-max_target_seqs 5000`, no identity or coverage
    cutoff) against the unmasked training sequences of the group,
    resolving top-bitscore ties into one species (state 1), one genus
    (state 2) or inter-generic tie / no hit (state 3), corresponding to
    the best-match criterion of Meier *et al*. (2006).

3.  `NN_no_threshold`: `MAFFT --add --keeplength --auto` alignment of
    each unmasked query into the masked training alignment of the group
    (`LIB_<locus>.fasta` without held-out specimens), scored by
    uncorrected *p*-distance (`model = "raw"`, minimum `100` comparable
    bases) without applying the Step 9 remoteness cutoff.

Each prediction is scored at binomial level into five mutually exclusive
outcomes: `"species_correct"`, `"genus_correct"`, `"abstention"`,
`"wrong_species"` and `"wrong_genus"`. When `overwrite = FALSE` and both
`TABLE_rates.csv` and `TABLE_rates_rows.csv` already exist in
`output_dir`, existing benchmark tables are read from disk without
re-running `IdTaxa`, `BLAST+` or `MAFFT`. Otherwise, all seven output
files (`TABLE_specimens.csv`, `TABLE_rates_rows.csv`, `TABLE_rates.csv`,
`TABLE_rates_by_locus.csv`, `TABLE_rates_paired.csv`,
`TABLE_rates_timing.csv` and `RESULT_rates.txt`) are written to
`output_dir`.

## References

Camacho, C., Coulouris, G., Avagyan, V., Ma, N., Papadopoulos, J.,
Bealer, K., & Madden, T. L. (2009). BLAST+: architecture and
applications. *BMC Bioinformatics*, 10, 421.
[doi:10.1186/1471-2105-10-421](https://doi.org/10.1186/1471-2105-10-421)

Katoh, K., & Frith, M. C. (2012). Adding unaligned sequences into an
existing alignment using MAFFT and LAST. *Bioinformatics*, 28(23),
3144-3146.
[doi:10.1093/bioinformatics/bts578](https://doi.org/10.1093/bioinformatics/bts578)

Meier, R., Shiyang, K., Vaidya, G., & Ng, P. K. L. (2006). DNA barcoding
and taxonomy in Diptera: a tale of high intraspecific variability and
low identification success. *Systematic Biology*, 55(5), 715-728.
[doi:10.1080/10635150600969864](https://doi.org/10.1080/10635150600969864)

Murali, A., Bhargava, A., & Wright, E. S. (2018). IDTAXA: a novel
approach for accurate taxonomic classification of microbiome sequences.
*Microbiome*, 6, 140.
[doi:10.1186/s40168-018-0521-5](https://doi.org/10.1186/s40168-018-0521-5)

## See also

[`identify_barcoding_query()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_query.md),
[`sweep_barcoding_threshold()`](https://beeamerino.github.io/PhyloCactus/reference/sweep_barcoding_threshold.md),
[`summarise_barcoding_metrics()`](https://beeamerino.github.io/PhyloCactus/reference/summarise_barcoding_metrics.md).

## Examples

``` r
tmp_rates <- file.path(tempdir(), "phylocactus_id_rates_example")
unlink(tmp_rates, recursive = TRUE)
dir.create(tmp_rates, recursive = TRUE, showWarnings = FALSE)
rows_df <- data.frame(
  locus = c("matK", "matK"),
  query = c("ACC1.1", "ACC2.1"),
  group = c(1L, 1L),
  removed_records = c(1L, 1L),
  training_records = c(10L, 10L),
  true_species = c("Opuntia_ficus_indica", "Opuntia_humifusa"),
  true_genus = c("Opuntia", "Opuntia"),
  specimen = c("Opuntia_ficus_indica v smith#12", "acc ACC2"),
  stratum = c("present", "absent"),
  idtaxa_state = c(1L, 2L),
  idtaxa_species = c("Opuntia_ficus_indica", NA_character_),
  idtaxa_genus = c("Opuntia", "Opuntia"),
  idtaxa_reason = c(NA_character_, "below_species_threshold"),
  idtaxa_species_confidence = c(82.0, 54.0),
  idtaxa_species_threshold = c(66.9, 66.9),
  blast_state = c(1L, 1L),
  blast_species = c("Opuntia_ficus_indica", "Opuntia_ficus_indica"),
  blast_genus = c("Opuntia", "Opuntia"),
  blast_reason = c(NA_character_, NA_character_),
  blast_bitscore = c(900, 880),
  blast_tied_hits = c(1L, 1L),
  nn_state = c(1L, 1L),
  nn_species = c("Opuntia_ficus_indica", "Opuntia_ficus_indica"),
  nn_genus = c("Opuntia", "Opuntia"),
  nn_reason = c(NA_character_, NA_character_),
  nn_distance = c(0.0, 0.004),
  idtaxa = c("species_correct", "genus_correct"),
  blast = c("species_correct", "wrong_species"),
  nn = c("species_correct", "wrong_species"),
  stringsAsFactors = FALSE
)
utils::write.csv(rows_df, file.path(tmp_rates, "TABLE_rates_rows.csv"), row.names = FALSE)
rates_df <- data.frame(
  method = c("IdTaxa", "IdTaxa", "IdTaxa"),
  stratum = c("present", "absent", "both"),
  queries = c(1L, 1L, 2L),
  species_correct = c(1L, 0L, 1L),
  genus_correct = c(0L, 1L, 1L),
  abstention = c(0L, 0L, 0L),
  wrong_species = c(0L, 0L, 0L),
  wrong_genus = c(0L, 0L, 0L),
  rate_species_correct = c(1, 0, 0.5),
  rate_wrong_species = c(0, 0, 0),
  rate_abstention = c(0, 0, 0),
  species_answers = c(1L, 0L, 1L),
  precision_species = c(1, 0, 1),
  genus_answers = c(0L, 1L, 1L),
  precision_genus = c(0, 1, 1),
  answers = c(1L, 1L, 2L),
  genus_right_any_rank = c(1L, 1L, 2L),
  precision_genus_any_rank = c(1, 1, 1),
  stringsAsFactors = FALSE
)
utils::write.csv(rates_df, file.path(tmp_rates, "TABLE_rates.csv"), row.names = FALSE)
bench <- evaluate_identification_rates(output_dir = tmp_rates, overwrite = FALSE)
#> Reusing existing identification-rate tables in /tmp/RtmpseVbJd/phylocactus_id_rates_example.
bench$rates[, c("method", "stratum", "queries", "precision_species")]
#>   method stratum queries precision_species
#> 1 IdTaxa present       1                 1
#> 2 IdTaxa  absent       1                 0
#> 3 IdTaxa    both       2                 1
unlink(tmp_rates, recursive = TRUE)
```
