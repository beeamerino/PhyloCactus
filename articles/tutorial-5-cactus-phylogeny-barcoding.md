# Tutorial 5: Molecular identification of cacti (DNA barcoding)

## Abstract

Identifying a cactus from a DNA sequence requires a reference library
whose records are correctly named and whose loci tell the genera and
species of the family apart. Public records of Cactaceae cover species
and loci irregularly, and closely related species can share the same
sequence at a locus, so an identification is only as good as the library
and the locus allow.

Module 14 of `PhyloCactus`, the fifth stage of the workflow, builds a
reference library of Cactaceae from Sanger marker records of GenBank
(and, optionally, the user’s own sequences), measures how well that
library tells genera and species apart, and identifies a sample against
it. It answers one question: given a sample of a cactus, to which genus
and species does it belong, according to the loci the library holds, and
how much can that answer be trusted?

The answer is given locus by locus, in one of three states: a species
(state 1), a genus without a species (state 2), or no answer (state 3,
with its reason). Loci are never combined into one verdict. Agreement or
conflict between loci is reported as such. Module 14 identifies against
a library of multilocus sequence data; it does not place a sample in a
phylogeny.

## Complete pipeline execution workflow

The script, `tutorial-5-cactus-phylogeny-barcoding.R`, runs the eleven
steps in order from the tutorial folder of Tutorials 1 to 4 and writes
only under `11_barcoding/`. Each step reads the directory written by the
step before it and writes its own, so any step can be run again in a new
session when the directories it reads exist. Steps 1 to 4 build the
library, steps 5 to 10 validate it, and step 11 identifies a sample.

``` r

file.edit(system.file("scripts", "tutorial-5-cactus-phylogeny-barcoding.R", package = "PhyloCactus"))
```

Module 14 runs in four parts: a reference library built from the
multilocus sequence data (steps 1 to 4), its validation (steps 5 to 8),
the thresholds and metrics read from that validation (steps 9 and 10),
and the identification of a sample (step 11).

![\*\*Figure 1.\*\* Module 14, molecular identification, from the
reference library to the answer for a sample. Steps are numbered as in
this tutorial.](figures/Figure_TB8_barcoding_workflow.png)

**Figure 1.** Module 14, molecular identification, from the reference
library to the answer for a sample. Steps are numbered as in this
tutorial.

### Setup: creating a clean workspace

Module 14 reads:

- **The phylotaR workspace** (`0_phylotaR_raw_Ingroup/`, Tutorial 1).
  The phylogeny and Module 14 read the same mining. Module 14 adds no
  download of sequences, only the GenBank metadata of the accessions the
  phylogeny’s cache does not hold.
- **The curated files of the package:** the target loci
  (`target_genes.txt`), the dictionary of locus names (`genes_map.csv`),
  the manual exclusions (`manual_exclusions_ingroup.csv`, which include
  21 `ITS` records annotated in GenBank as pseudogenes) and the
  checklist of Cactaceae of Caryophyllales.org (Korotkova *et al*.
  2021), against which every name is checked.
- **Own sequences, optional.** `own_dir = "0_own"` in step 1 adds the
  records of `0_own/`: a sample sheet (`SAMPLES.csv`: sample, species of
  the checklist, voucher, publication status) and one FASTA file per
  locus. What cannot enter is listed with its reason. The default,
  `own_dir = NULL`, builds the library from GenBank alone.

The library is not distributed with the package: the user builds it with
steps 1 to 4.

The script loads the package, moves to the tutorial folder and declares,
once, the three switches of its long steps: mail at the end of steps 1
and 7, the folder of the `IdTaxa` tables computed on a cluster, and the
number of parallel processes of step 7.

``` r

library(PhyloCactus)

tutorial_dir <- "~/Desktop/PhyloCactus_Tutorial"
setwd(tutorial_dir)

# -------------------------------------------------------------
# Switches of the long steps, declared once so the whole script is changed from one place.
# -------------------------------------------------------------
# Email when steps 1 and 7 end, whether they finished or failed. FALSE sends nothing and needs no
# configuration. TRUE needs MY_EMAIL in your .Renviron and a blastula credentials file created once
# with blastula::create_smtp_creds_file(). The package reads MY_EMAIL as the default recipient and
# passes the path of the credentials file to blastula without reading it.
# A notification that cannot be sent is reported and ignored, so it never fails a run.
notify_email <- FALSE

# IdTaxa retrains once per fold, which on the library of 15 loci took 126 core-hours summed over the
# tasks of the cluster: it is run
# once, on a computing cluster, on the final library (generate_barcoding_job_scripts() and
# merge_barcoding_chunks(); the outgroup control with run_barcoding_controls(method = "idtaxa",
# controls = "CN2")),
# and its merged tables are the result, since LearnTaxa() differs between machines in floating
# point. This script never trains IdTaxa. NULL leaves IdTaxa out; the path of the folder holding
# the merged tables (TABLE_barcoding_predictions_<scheme>_idtaxa.csv, TABLE_barcoding_timing_idtaxa.csv
# and TABLE_barcoding_cn2_queries_idtaxa.csv) copies them into steps 7 and 8, and steps 9 and 10
# then include IdTaxa.
idtaxa_tables <- NULL

# Parallel processes of this machine for the longest step of the laptop, the nearest neighbour
# through MAFFT --add (step 7). Two cores are left free. Each process writes its log in
# 11_barcoding/7_classifier/chunks/, the progress is in 11_barcoding/7_classifier/PROGRESS_nn_add.txt
# (from a terminal: cat or watch that file), and one email is sent at the end.
n_workers <- max(1L, parallel::detectCores() - 2L)

# Panel tags of the composite figures, from phylocactus_panel_tags(): A, B by
# default. A journal that asks for A), B) is served by changing this one line to ")".
options(phylocactus.tag_suffix = "")
```

### Step 1: assembly

[`assemble_barcoding_dataset()`](https://beeamerino.github.io/PhyloCactus/reference/assemble_barcoding_dataset.md).
The clusters of the mining are named by locus, records over 2000 bases
are cut to the extent the shorter records of their locus cover (most of
them trnK-matK records cut to `matK`), and every accession is kept with
its name reconciled against the checklist (`on_missing = "drop"` by
default). Under `11_barcoding/1_assembly/`, the step writes
`TABLE_barcoding_checklist_provenance.json` with the checklist metadata
and checksum and `TABLE_barcoding_dropped_or_flagged.csv` classifying
every excluded or deduplicated accession as `"provisional_name"`,
`"not_in_checklist"` or `"duplicate_name"`.

``` r

assemble_barcoding_dataset(
  wd_path = "0_phylotaR_raw_Ingroup",
  output_dir = "11_barcoding",
  target_genes_file = system.file("extdata", "target_genes.txt", package = "PhyloCactus"),
  genes_map_file = system.file("extdata", "genes_map.csv", package = "PhyloCactus"),
  manual_exclusions_file = system.file("extdata", "manual_exclusions_ingroup.csv", package = "PhyloCactus"),
  apply_manual_exclusions = TRUE,
  checklist_path = phylocactus_checklist(),
  min_species = 50,
  preferred_parent = "3593",
  force_download = FALSE,
  notify = notify_email,
  # Own data: NULL leaves them out; "0_own" adds the records of 0_own/ (SAMPLES.csv and one
  # FASTA per locus, headers >sample). What cannot enter is listed in
  # 11_barcoding/1_assembly/TABLE_barcoding_own_left_out.csv.
  own_dir = NULL
)
```

### Step 2: curation

[`curate_barcoding_markers()`](https://beeamerino.github.io/PhyloCactus/reference/curate_barcoding_markers.md).
Each locus is aligned with `MAFFT`, put on one strand and masked with
`DECIPHER`.

``` r

curate_barcoding_markers(
  input_dir = "11_barcoding/1_assembly",
  output_dir = "11_barcoding/2_curated",
  mask_alignment_regions = TRUE,
  min_non_gap_fraction = 0.30,
  max_missing_fraction = 0.30,
  min_masked_alignment_length = 100L,
  preserve_iupac = TRUE,
  fix_strand = TRUE,
  mafft_exec = "mafft",
  mafft_opts = "--auto"
)
```

### Step 3: screening

[`screen_barcoding_markers()`](https://beeamerino.github.io/PhyloCactus/reference/screen_barcoding_markers.md).
A locus enters the library when 20 or more species hold two or more
sequences of it. Saturation and possible paralogy (`pepC_like`) are
flagged, never used to exclude.

``` r

screen_barcoding_markers(
  assembly_dir = "11_barcoding/1_assembly",
  curated_dir = "11_barcoding/2_curated",
  output_dir = "11_barcoding/3_screening",
  min_species_with_replica = 20L,
  saturation_flag_cutoff = 0.3,
  paralog_loci = "pepC_like"   # flagged in every table, never excluded
)
```

### Step 4: final library

[`finalize_barcoding_library()`](https://beeamerino.github.io/PhyloCactus/reference/finalize_barcoding_library.md).
Non-homologous sequences are excluded and declared, identical sequences
of one species are collapsed, and the replication rule is evaluated
again on distinct sequences.

``` r

finalize_barcoding_library(
  assembly_dir = "11_barcoding/1_assembly",
  curated_dir = "11_barcoding/2_curated",
  screening_dir = "11_barcoding/3_screening",
  output_dir = "11_barcoding/4_library",
  metadata_file = "11_barcoding/cache/CACHE_GENBANK_METADATA_BARCODING.csv",
  min_species_with_replica = 20L,
  paralog_loci = "pepC_like"
)
```

The library of this version holds 15 loci: `atpB-rbcL`, `ITS`, `matK`,
`ndhF-rpl32`, `pepC_like`, `phyC`, `psbA-trnH`, `psbE-petL`,
`psbJ-petA`, `rbcL`, `rpL16`, `rpl32-trnL`, `trnL-trnF`, `trnQ-rps16`
and `trnS-trnG`. Built from GenBank records, as a user builds it, it
holds 7607 sequences of 1205 species in 139 genera; own sequences can be
added through `own_dir` (step 1). In every locus most species hold a
single sequence, which limits what a species answer can rest on.

![\*\*Figure 2.\*\* Alignment of \`matK\` in the library, 1446 sequences
and 2466 columns. A, the share of sequences with a base in each column;
B, each sequence (rows, ordered by genus) coloured by base, gaps in
white. Most records cover a central block of about 800 columns, and
fewer than two thirds the
flanks.](figures/Figure_TB1_alignment_matK.png)

**Figure 2.** Alignment of `matK` in the library, 1446 sequences and
2466 columns. A, the share of sequences with a base in each column; B,
each sequence (rows, ordered by genus) coloured by base, gaps in white.
Most records cover a central block of about 800 columns, and fewer than
two thirds the flanks.

![\*\*Figure 3.\*\* Alignment of \`ITS\` in the library, 685 sequences
and 949 columns, drawn as Figure 2. Most records cover a block of about
550 columns; the columns outside it hold few
records.](figures/Figure_TB1_alignment_ITS.png)

**Figure 3.** Alignment of `ITS` in the library, 685 sequences and 949
columns, drawn as Figure 2. Most records cover a block of about 550
columns; the columns outside it hold few records.

![\*\*Figure 4.\*\* Presence (dark) or absence (light) of each of the 15
loci (columns) for each of the 1205 species of the library (rows,
ordered by genus). No species has every locus, and the loci are sampled
in blocks of genera.](figures/Figure_TB2_species_by_locus.png)

**Figure 4.** Presence (dark) or absence (light) of each of the 15 loci
(columns) for each of the 1205 species of the library (rows, ordered by
genus). No species has every locus, and the loci are sampled in blocks
of genera.

![\*\*Figure 5.\*\* Accessions of each locus at four steps from the
assembly to the library: assembled, curated, homologous and kept in the
library. The y axis differs between panels; for most loci the largest
drop is at the last step.](figures/Figure_TB3_funnel.png)

**Figure 5.** Accessions of each locus at four steps from the assembly
to the library: assembled, curated, homologous and kept in the library.
The y axis differs between panels; for most loci the largest drop is at
the last step.

![\*\*Figure 6.\*\* A, length in bases of the sequences of each locus
before and after the cut of long records (log scale); B, species of each
locus in the library by the number of sequences they have (1, 2, 3 to 5,
6 or more). For most loci most species have a single
sequence.](figures/Figure_TB4_lengths_and_replicates.png)

**Figure 6.** A, length in bases of the sequences of each locus before
and after the cut of long records (log scale); B, species of each locus
in the library by the number of sequences they have (1, 2, 3 to 5, 6 or
more). For most loci most species have a single sequence.

![\*\*Figure 7.\*\* Coverage of the library against the 1965 accepted
species of the checklist. A, the fraction of those species with a
sequence of each locus, and of any locus (1205); B, for each genus, the
fraction of its accepted species in the library against the number of
accepted species of the genus (log
scale).](figures/Figure_TB7_taxonomic_coverage.png)

**Figure 7.** Coverage of the library against the 1965 accepted species
of the checklist. A, the fraction of those species with a sequence of
each locus, and of any locus (1205); B, for each genus, the fraction of
its accepted species in the library against the number of accepted
species of the genus (log scale).

### Step 5: validation folds

[`build_barcoding_folds()`](https://beeamerino.github.io/PhyloCactus/reference/build_barcoding_folds.md).
Scheme E leaves one sequence out and asks for its species, which stays
in the library. Scheme G leaves a whole species out and asks for its
genus. The folds are deterministic and checked for leakage.

``` r

build_barcoding_folds(
  library_dir = "11_barcoding/4_library",
  output_dir = "11_barcoding/5_folds"
)
```

### Step 6: barcode gap

[`analyze_barcode_gap()`](https://beeamerino.github.io/PhyloCactus/reference/analyze_barcode_gap.md).
Intraspecific distances and the distance to the nearest neighbour of
another species, per locus, uncorrected and K80. No locus shows a
barcode gap (Meyer & Paulay, 2005), so no threshold is taken from one;
the remoteness threshold of the nearest neighbour (step 9) is a quantile
of the distances in the folds of each locus, and the identification uses
`IdTaxa` confidences, not distances.

``` r

analyze_barcode_gap(
  library_dir = "11_barcoding/4_library",
  output_dir = "11_barcoding/6_gap",
  models = c("raw", "K80"),
  min_comparable = 100L,   # pairs resting on fewer positions have no value
  paralog_loci = "pepC_like",
  figures = TRUE
)
```

### Step 7: classification of the folds

[`classify_barcoding_folds()`](https://beeamerino.github.io/PhyloCactus/reference/classify_barcoding_folds.md).
Two classifiers: the nearest neighbour, with each query added to the
training alignment of its fold by `MAFFT --add` (3 h 14 min for the 15
loci on an Apple M2 Pro with 8 parallel processes), and `IdTaxa` (Murali
*et al*., 2018), which retrains once per fold and took 126 core-hours on
the cluster. `IdTaxa` is run once, on a computing cluster, on the final
library
([`generate_barcoding_job_scripts()`](https://beeamerino.github.io/PhyloCactus/reference/generate_barcoding_job_scripts.md),
[`merge_barcoding_chunks()`](https://beeamerino.github.io/PhyloCactus/reference/merge_barcoding_chunks.md));
the script reads its merged tables through the switch `idtaxa_tables`
and never trains it.

``` r

# The classifier of the internal validation of Module 14: exact leave-one-out over the distance matrix
# of the locus, and seconds of running time.
classify_barcoding_folds(
  library_dir = "11_barcoding/4_library",
  folds_dir = "11_barcoding/5_folds",
  output_dir = "11_barcoding/7_classifier",
  method = "nn",
  model = "raw",
  min_comparable = 100L
)

# The same classifier, with every query measured the way a query of a user is measured: stripped of
# gaps, oriented against the training set of its fold and added to it with MAFFT --add --keeplength,
# one call per query. Writes the tables with the suffix _add and the running time per locus. The
# folds are split among n_workers processes and merged into the same tables as one process would
# write. Step 9 reads these tables. Measured on 2026-10-13 on the library of 15 loci, Apple M2 Pro,
# 8 workers, 11 180 queries of both schemes: 3 h 14 min, 24.1 hours summed over the processes,
# matK 60 % of them.
classify_barcoding_folds(
  library_dir = "11_barcoding/4_library",
  folds_dir = "11_barcoding/5_folds",
  output_dir = "11_barcoding/7_classifier",
  method = "nn",
  alignment = "add",
  workers = n_workers,
  notify = notify_email
)

# The classifier of the real use: IdTaxa needs no alignment, so it is the one that can answer a
# query a user brings. Its tables come from the cluster run (see idtaxa_tables in the SETUP block).
if (!is.null(idtaxa_tables)) {
  file.copy(list.files(idtaxa_tables, pattern = "^TABLE_barcoding_(predictions_(species|genus)|timing)_idtaxa\\.csv$",
                       full.names = TRUE),
            "11_barcoding/7_classifier", overwrite = FALSE)
}
```

### `IdTaxa` on a computing cluster

`IdTaxa` retrains once per fold, so classifying every fold of the
library with it took 126 core-hours on the library of 15 loci, and
`LearnTaxa()` differs in floating point between machines: it is run
once, on a computing cluster, and its merged tables are the result.
[`generate_barcoding_job_scripts()`](https://beeamerino.github.io/PhyloCactus/reference/generate_barcoding_job_scripts.md)
writes the job array (one chunk of folds per task, one core each), the
merge job, which runs
[`merge_barcoding_chunks()`](https://beeamerino.github.io/PhyloCactus/reference/merge_barcoding_chunks.md)
once every task has finished, and `submit.sh`, which submits both
(`bash submit.sh` on the cluster). The paths are those of the cluster.
The outgroup control with `IdTaxa` is run there too, with
`run_barcoding_controls(method = "idtaxa", controls = "CN2")`.

``` r

generate_barcoding_job_scripts(
  library_dir = "11_barcoding/4_library",
  folds_dir = "11_barcoding/5_folds",
  classifier_dir = "11_barcoding/idtaxa_cluster",
  method = "idtaxa",
  n_chunks = 88L,              # one array task each
  seed = 1L,
  threshold = 60,
  cluster_mem = "24G",         # about 16 GiB at the peak of a task of all loci
  cluster_time = "06:00:00"
)
```

On the library of 15 loci of this version, the run of all loci took 126
core-hours. When the merged tables are back, set `idtaxa_tables` in the
Setup to their folder (here `11_barcoding/idtaxa_cluster`) and run steps
7 to 10 again: the blocks that read them copy the tables into steps 7
and 8, and steps 9 and 10 then include `IdTaxa`.

### Step 8: negative controls

[`run_barcoding_controls()`](https://beeamerino.github.io/PhyloCactus/reference/run_barcoding_controls.md)
runs the controls before any accuracy is read. The label permutation
(`controls = "CN1"`) checks that the classifier reaches the label of a
query only through the labels of its training set; it is not a test of
leakage, since a query whose own record were in its training set would
meet it under a permuted label too. Leakage of accessions is excluded by
[`build_barcoding_folds()`](https://beeamerino.github.io/PhyloCactus/reference/build_barcoding_folds.md),
which stops when a training set shares an accession with its evaluation
set or, in scheme G, holds the species left out. The outgroup control
(`"CN2"`) asks the library about sequences of the sister lineages
(Anacampserotaceae, Portulacaceae, Talinaceae). The resubstitution
control (`"CN3"`) measures the bias of classifying a sequence still in
the library. `IdTaxa` rejects every comparable outgroup query. The rule
of remoteness of the nearest neighbour rejects them in six loci but not
in `ITS`, where cactus and outgroup distances overlap.

``` r

# The outgroup control needs an outgroup, assembled from the raw phylotaR workspace of the outgroup with the filters
# of step 1. checklist_path = NA applies no checklist: NULL would load the checklist of Cactaceae
# and discard every outgroup name. No manual exclusions, and no minimum of species per cluster.
# The comparison table is written against the outgroup's own cluster-to-locus assignment.
assemble_barcoding_dataset(
  wd_path = "0_phylotaR_raw_Outgroup",
  output_dir = "11_barcoding/8_controls/outgroup",
  target_genes_file = system.file("extdata", "target_genes.txt", package = "PhyloCactus"),
  genes_map_file = system.file("extdata", "genes_map.csv", package = "PhyloCactus"),
  apply_manual_exclusions = FALSE,
  checklist_path = NA,
  min_species = 0,
  preferred_parent = "3593",
  force_download = FALSE,
  phylogeny_map_file = "1_phylotaR_out_Outgroup/TABLE_CLUSTER_MARKER_ASSIGNMENT_OUTGROUP.csv"
)

# The outgroup control aligns each outgroup query to the library with MAFFT --add --keeplength, one call per query,
# so MAFFT has to be available. The three controls take about 11 minutes.
run_barcoding_controls(
  library_dir = "11_barcoding/4_library",
  folds_dir = "11_barcoding/5_folds",
  output_dir = "11_barcoding/8_controls",
  outgroup_dir = "11_barcoding/8_controls/outgroup/1_assembly",
  method = "nn",
  permutations = 10L,
  seed = 1L
)
# The outgroup control with IdTaxa comes from the cluster run, with the tables of step 7
if (!is.null(idtaxa_tables)) {
  file.copy(file.path(idtaxa_tables, "TABLE_barcoding_cn2_queries_idtaxa.csv"), "11_barcoding/8_controls",
            overwrite = FALSE)
}
```

### Step 9: thresholds

[`sweep_barcoding_threshold()`](https://beeamerino.github.io/PhyloCactus/reference/sweep_barcoding_threshold.md).
For the nearest neighbour, a threshold of remoteness per locus (quantile
0.99 of Scheme G). For `IdTaxa`, the operating threshold is 60,
DECIPHER’s default, and a species threshold per locus is written for the
identification. A species is named only above it. `rbcL` answers at
genus rank only (argument `genus_only_loci` of the identification
functions): in the identification of public records (Tutorial 6: single
records, sets of records and plastomes) its species answers were right
in 11 of 34.

``` r

sweep_barcoding_threshold(
  classifier_dir = "11_barcoding/7_classifier",
  controls_dir = "11_barcoding/8_controls",
  output_dir = "11_barcoding/9_threshold",
  alignment = "add",
  q = 0.99,
  quantile_type = 1L
)
# IdTaxa: the curve runs over its confidence. The operating threshold is 60, DECIPHER's default,
# and step 10 reads that row; the quantile 0.01 of the genus confidence of
# Scheme G is reported next to it, not used. The sweep also writes
# TABLE_barcoding_species_threshold_idtaxa.csv: for each locus, the quantile 0.95 of the species
# confidence of Scheme G (species absent from the library), never under 60. The identification of
# a user query names a species only above it; the validation stays at 60
if (!is.null(idtaxa_tables)) {
  sweep_barcoding_threshold(
    classifier_dir = "11_barcoding/7_classifier",
    controls_dir = "11_barcoding/8_controls",
    output_dir = "11_barcoding/9_threshold",
    method = "idtaxa",
    quantile_type = 1L
  )
}
```

### Step 10: metrics

[`summarise_barcoding_metrics()`](https://beeamerino.github.io/PhyloCactus/reference/summarise_barcoding_metrics.md).
Per locus and scheme: species correct, genus correct, wrong species,
wrong genus and unassigned.

``` r

summarise_barcoding_metrics(
  classifier_dir = "11_barcoding/7_classifier",
  threshold_dir = "11_barcoding/9_threshold",
  library_dir = "11_barcoding/4_library",
  output_dir = "11_barcoding/11_metrics",
  methods = if (is.null(idtaxa_tables)) "nn_add" else c("nn_add", "idtaxa")
)
```

The script then draws the figures of the library and its validation into
`11_barcoding/figures/`: the alignment of each locus, species by locus,
the funnel from assembly to library, lengths and replicates, accuracy
against the sampling of each genus and against missing data, taxonomic
coverage against the checklist, and the genera native to Chile against
*Opuntia* and *Mammillaria*. The figures of the folds describe the
library classifying its own sequences: they are more favourable than the
identification of new samples (step 11 and Tutorial 6).

![\*\*Figure 8.\*\* Accuracy of the folds against the sampling of each
genus, one point per genus, its size the number of queries. A, the rate
of species correct in scheme E against the species of the genus in the
library (log scale); B, the expected rate of a correct genus against the
fraction of the accepted species of the genus in the
library.](figures/Figure_TB5_accuracy_against_sampling.png)

**Figure 8.** Accuracy of the folds against the sampling of each genus,
one point per genus, its size the number of queries. A, the rate of
species correct in scheme E against the species of the genus in the
library (log scale); B, the expected rate of a correct genus against the
fraction of the accepted species of the genus in the library.

![\*\*Figure 9.\*\* Outcomes of the folds (species correct, genus
correct, abstention, wrong species, wrong genus) as shares of the
queries, by the share of the alignment columns that the query covers, in
scheme E (species present) and scheme G (species
absent).](figures/Figure_TB6_accuracy_against_missing_data.png)

**Figure 9.** Outcomes of the folds (species correct, genus correct,
abstention, wrong species, wrong genus) as shares of the queries, by the
share of the alignment columns that the query covers, in scheme E
(species present) and scheme G (species absent).

![\*\*Figure 10.\*\* Outcomes of the folds, as in Figure 9, for the
genera native to Chile, \*Opuntia\*, \*Mammillaria\* and the other
genera, in scheme E and scheme
G.](figures/Figure_TB9_chilean_genera.png)

**Figure 10.** Outcomes of the folds, as in Figure 9, for the genera
native to Chile, *Opuntia*, *Mammillaria* and the other genera, in
scheme E and scheme G.

### Step 11: identification of a sample

[`identify_barcoding_query()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_query.md)
cuts each locus of the library from the query, classifies it with
`IdTaxa` against the library and gives it one of three states.

``` r

identify_barcoding_query(
  system.file("extdata", "barcoding_example_plastome_MN517611.1.gb", package = "PhyloCactus"),
  library_dir = "11_barcoding/4_library",
  metrics_dir = "11_barcoding/11_metrics",
  threshold_dir = "11_barcoding/9_threshold",
  output_dir = "11_barcoding/10_identify",
  run_name = "MN517611.1"
)
print(utils::read.csv("11_barcoding/10_identify/TABLE_barcoding_identify_MN517611.1.csv")[
  , c("locus", "state", "predicted_species", "predicted_genus", "genus_confidence", "species_confidence",
      "species_threshold", "reason")])

# Your own samples take the same call or one of the three below. They need your files, and the reads
# need fastp and GetOrganelle on the PATH (minimap2 and samtools for an assembly), so they are shown
# here and not run.
# Several samples at once, from a sample sheet (sample_id, input_type, file_1 and, for reads, file_2):
# identify_barcoding_samples("my_samples.csv")
# An assembly (FASTA, plain or gzipped), from which the library loci are mapped and cut:
# identify_barcoding_assembly("my_assembly.fasta", run_name = "my_assembly")
# Paired Illumina reads (genome skim or whole-genome sequencing): plastome and nrDNA are assembled,
# then identified locus by locus:
# identify_barcoding_reads("my_run_1.fastq.gz", "my_run_2.fastq.gz", run_name = "my_run")
```

[`identify_barcoding_query()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_query.md)
takes one or more sequences (FASTA, a GenBank flat file, a
`DNAStringSet` or a character vector) and, for each locus of the
library:

1.  finds the locus in the query by its 20-mers, on both strands, and
    crops it from a long query such as a plastome.
2.  cuts the region to the core of the locus, so that segments held by
    one or two references cannot name them.
3.  classifies it with `IdTaxa` trained on the whole library of the
    locus, and, when a genus is reached, again on the core of that
    genus.
4.  returns state 1 only above the species threshold of the locus, state
    2 when the genus confidence reaches 60, and state 3 otherwise, with
    its reason (`no_overlap`, `short_overlap` or `low_confidence`).

A self-contained HTML report is written beside the table, with the
answer per locus, the agreement between loci, the alternatives under the
thresholds, the sampling of the genus in the library and the provenance
of the run (input, software, library checksums). The example is the
plastome of *Mammillaria zephyranthoides* (GenBank MN517611.1),
distributed with the package: it is named to species from `matK`, and
the other loci give no answer.

The same answer is available for other kinds of input:

- **Several samples** from a sample sheet:
  [`identify_barcoding_samples()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_samples.md).
- **An assembly** (FASTA):
  [`identify_barcoding_assembly()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_assembly.md),
  which maps the library loci with `minimap2` and `samtools`.
- **Paired Illumina reads** (genome skim or whole-genome sequencing):
  [`identify_barcoding_reads()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_reads.md),
  which assembles the plastome and the nuclear ribosomal DNA with
  `fastp` and `GetOrganelle`, then identifies them locus by locus. Reads
  are a query, not a source of the library.

[Tutorial
6](https://beeamerino.github.io/PhyloCactus/articles/tutorial-6-cactus-barcoding-identification.html)
identifies public samples of each of these kinds of input, shows their
reports, and gives the rates measured with this version.

### Tables of the run

The script prints the tables of each step: the screening, the library
and its funnel, the folds, the barcode gap, the controls, the thresholds
and the metrics.

``` r

print(utils::read.csv("11_barcoding/3_screening/TABLE_barcoding_marker_screening.csv"))
print(utils::read.csv("11_barcoding/4_library/TABLE_barcoding_library_summary.csv"))
# Accessions and decisions per locus, from assembly to library
print(utils::read.csv("11_barcoding/4_library/TABLE_barcoding_funnel.csv"))
# Species and genera inside and outside the denominator, per locus and scheme
print(utils::read.csv("11_barcoding/5_folds/TABLE_barcoding_folds_summary.csv"))
# Barcode gap per locus and model, with the candidate threshold and its decision
print(utils::read.csv("11_barcoding/6_gap/TABLE_barcoding_gap_summary.csv"))
# Negative controls: the label permutation per locus and scheme (column above_threshold: mean permuted accuracy
# above the base rate plus three standard deviations), and the outgroup queries per locus
print(utils::read.csv("11_barcoding/8_controls/TABLE_barcoding_cn1_verdict.csv"))
print(utils::read.csv("11_barcoding/8_controls/TABLE_barcoding_cn2_outgroup.csv"))

# Threshold of remoteness per locus and scheme, with the outgroup rejection where it is measured
print(utils::read.csv("11_barcoding/9_threshold/TABLE_barcoding_threshold_operating.csv"))
# Metrics per locus and scheme
print(utils::read.csv("11_barcoding/11_metrics/TABLE_barcoding_metrics_summary_nn_add.csv"))
```

## Conclusion

Module 14 ends with a reference library of 15 loci, the validation of
that library, and the thresholds and metrics of each locus, which
Tutorial 6 uses to identify samples. Its limits and the decisions it
rests on follow.

### Limitations

- **Wrong species.** Rare, not absent; [Tutorial
  6](https://beeamerino.github.io/PhyloCactus/articles/tutorial-6-cactus-barcoding-identification.html#how-well-this-version-identifies)
  gives the rates of this version for each kind of input. Most are
  congeners named with high confidence when the true species is absent
  from the library or shares its haplotype.
- **Abstention.** The common answer of this version. Plastid loci of
  closely related cacti differ little, most species are represented by
  one sequence per locus, and `IdTaxa` withholds an answer when its
  confidence does not reach the threshold.
- **One locus, one answer.** A species answer usually rests on a single
  locus, mostly `matK`. The agreement between loci, given in the report,
  is the main check a user has.
- **`ITS` and the nearest neighbour.** The rule of remoteness of the
  nearest neighbour does not reject the sister lineages in `ITS`. The
  identification runs `IdTaxa`, which rejects them, so the nearest
  neighbour is used only in the internal validation.
- **Coverage.** The library holds 1205 of the accepted species of the
  checklist. A sample of a species or genus outside a locus library can
  only be named as something else in that locus (Tutorial 6 gives
  examples).

### Design decisions

Module 14 rests on five design decisions:

1.  **Loci and combinations.** Each locus is classified on its own; loci
    are not concatenated and no combination of loci is evaluated as a
    unit.
2.  **Unit of assignment.** A graded answer per locus: species, genus or
    none, with the reason for none. A species is named only above the
    species threshold of its locus.
3.  **Reporting ambiguity.** The candidates under the thresholds are
    listed as alternatives in the report, never promoted to an answer.
    Disagreement between loci is reported as a conflict.
4.  **Genome skims and other reads.** The library is built from Sanger
    marker records of GenBank, and genome skims are not a source of it.
    Illumina reads that a user brings are a query:
    [`identify_barcoding_reads()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_reads.md)
    assembles their plastome and nuclear ribosomal DNA and identifies
    them against the library, locus by locus.
5.  **Paralogy and organelle capture.** Possible paralogs (`pepC_like`)
    and saturation are flagged and kept. Conflict between plastid and
    nuclear loci is reported as disagreement between loci, not resolved.
    Per-locus monophyly and the cytonuclear diagnosis are planned work,
    with no version set.

[Continue to Tutorial 6: Identifying a
sample](https://beeamerino.github.io/PhyloCactus/articles/tutorial-6-cactus-barcoding-identification.html)

## References

- Korotkova *et al*., 2021. Cactaceae at Caryophyllales.org – a dynamic
  online species-level taxonomic backbone for the family. *Willdenowia*,
  51(2), 251–270. <https://doi.org/10.3372/wi.51.51208>
- Meyer & Paulay, 2005. DNA barcoding: error rates based on
  comprehensive sampling. *PLoS Biology*, 3(12), e422.
  <https://doi.org/10.1371/journal.pbio.0030422>
- Murali *et al*., 2018. IDTAXA: a novel approach for accurate taxonomic
  classification of microbiome sequences. *Microbiome*, 6, 140.
  <https://doi.org/10.1186/s40168-018-0521-5>
