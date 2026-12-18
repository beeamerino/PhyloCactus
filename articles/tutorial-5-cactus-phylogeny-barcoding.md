# Tutorial 5: Molecular identification of cacti (DNA barcoding)

## Abstract

Sequence-based specimen identification in **Cactaceae** depends on a
taxonomically verified reference library and on molecular loci capable
of separating recently diverged genera and species. Public GenBank
depositions sample cactus lineages unevenly across loci, and closely
related species frequently share identical plastid haplotypes, meaning
that forced nearest-match assignments produce high false-positive
species rates whenever a query’s true species is unsampled or invariant
at the sequenced locus.

Stage 5 of `PhyloCactus` (`0.5.10`, Module 14) builds a curated 15-locus
reference library of Cactaceae from the Stage 1 `phylotaR` Sanger locus
clusters (optionally supplemented with user voucher sequences). It then
evaluates species- and genus-level discrimination across deterministic
cross-validation folds and three negative controls, calibrates per-locus
confidence thresholds, and classifies unknown queries against that
library. Rather than forcing a single concatenated verdict or placing
queries into a phylogenetic tree, Module 14 scores each recovered locus
independently with `IdTaxa` (Murali *et al*., 2018). Every present locus
receives one of three decision states: species assignment (state 1),
genus assignment without species commitment (state 2), or taxonomic
abstention (`no answer`, state 3), kept distinct from loci physically
absent from the query (`Locus not in query`). Cross-locus agreement and
inter-locus taxonomic conflict are reported side by side in
self-contained diagnostic tables and HTML reports.

## Complete pipeline execution workflow

In the shared tutorial workspace,
`tutorial-5-cactus-phylogeny-barcoding.R` executes all eleven steps of
Module 14 sequentially inside `11_barcoding/`. Because each step reads
the numbered output folder written by the preceding step, any individual
stage can be re-executed in a fresh R session once its upstream
directory exists on disk. The first four steps assemble, align, screen
and finalize the 15-locus reference library, and Steps 5 through 8 build
cross-validation folds, test barcode gaps, classify folds and run
negative controls. Steps 9 and 10 then calibrate operating thresholds
and precision-recall tables before Step 11 classifies an unknown
specimen query.

``` r

file.edit(system.file("scripts", "tutorial-5-cactus-phylogeny-barcoding.R", package = "PhyloCactus"))
```

![\*\*Figure 1.\*\* Architecture of Module 14 (\`PhyloCactus\`
\`0.5.10\`), tracing the eleven sequential steps from reference-library
curation and cross-validation to calibrated per-locus specimen
identification.](figures/Figure_TB8_barcoding_workflow.png)

**Figure 1.** Architecture of Module 14 (`PhyloCactus` `0.5.10`),
tracing the eleven sequential steps from reference-library curation and
cross-validation to calibrated per-locus specimen identification.

### Setup: creating a clean workspace

Module 14 builds its reference library from three local inputs without
redistributing pre-built alignments inside the R package. First, it
reuses the Stage 1 `phylotaR` ingroup workspace
(`0_phylotaR_raw_Ingroup/`, Tutorial 1; Bennett *et al*., 2018; Wang *et
al*., 2026) so zero additional GenBank sequence downloads are required
beyond caching missing accession metadata lines. Second, it applies the
bundled curation files in `inst/extdata` (`target_genes.txt`,
`genes_map.csv` and `manual_exclusions_ingroup.csv`, including 21
annotated ITS pseudogenes) alongside strict accepted-name reconciliation
against the local Caryophyllales.org checklist
([`phylocactus_checklist()`](https://beeamerino.github.io/PhyloCactus/reference/phylocactus_checklist.md);
Korotkova *et al*., 2021). Third, users can optionally pass `own_dir` in
Step 1 to append private voucher sequences formatted as a `SAMPLES.csv`
manifest plus one FASTA file per locus (`own_dir = NULL` builds the
library from GenBank alone).

At the top of the session, the setup block attaches `PhyloCactus`, moves
into `~/Desktop/PhyloCactus_Tutorial`, and configures three execution
switches in one place. Those switches control optional `blastula` email
alerts at the close of Steps 1 and 7 (`notify_email`), the directory
holding precomputed HPC cluster `IdTaxa` fold predictions
(`idtaxa_tables`), and the local CPU worker count (`n_workers`)
allocated to parallel `MAFFT --add` nearest-neighbour cross-validation.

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
# tasks of the cluster: it is run once, on a computing cluster, on the final library
# (generate_barcoding_job_scripts() and merge_barcoding_chunks(); the outgroup control with
# run_barcoding_controls(method = "idtaxa", controls = "CN2")), and its merged tables are the result,
# since LearnTaxa() differs between machines in floating point. This script never trains IdTaxa.
# NULL leaves IdTaxa out; the path of the folder holding the merged tables copies them into steps 7
# and 8, and steps 9 and 10 then include IdTaxa.
idtaxa_tables <- NULL

# Parallel processes of this machine for nearest-neighbour cross-validation via MAFFT --add (step 7).
# Two cores are left free; progress is logged to 11_barcoding/7_classifier/PROGRESS_nn_add.txt.
n_workers <- max(1L, parallel::detectCores() - 2L)

# Panel tags of composite figures from phylocactus_panel_tags(): A, B by default.
options(phylocactus.tag_suffix = "")
```

### Step 1: assembly

Step 1 invokes
[`assemble_barcoding_dataset()`](https://beeamerino.github.io/PhyloCactus/reference/assemble_barcoding_dataset.md)
to map Stage 1 `phylotaR` clusters to canonical locus names and trim
records above 2,000 bp down to the shared amplicon span covered by
shorter accessions (primarily long *trnK-matK* submissions trimmed to
*matK*). It retains every distinct accession whose organism label
matches an accepted binomial in the Caryophyllales.org checklist
(`on_missing = "drop"`). Inside `11_barcoding/1_assembly/`, the function
writes `TABLE_barcoding_checklist_provenance.json` recording the
checklist MD5 checksum alongside
`TABLE_barcoding_dropped_or_flagged.csv`, which classifies every
excluded or deduplicated record as `"provisional_name"`,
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
  # Optional user voucher records: NULL builds from GenBank alone.
  own_dir = NULL
)
```

### Step 2: curation

In Step 2,
[`curate_barcoding_markers()`](https://beeamerino.github.io/PhyloCactus/reference/curate_barcoding_markers.md)
normalizes sequence strand orientation per locus, aligns each candidate
reference pool with `MAFFT` (Katoh & Standley, 2013), and masks
hypervariable or poorly aligned columns with
[`DECIPHER::MaskAlignment()`](https://rdrr.io/pkg/DECIPHER/man/MaskAlignment.html)
(Wright, 2024) under the same occupancy and IUPAC ambiguity settings
used for the Stage 1 ingroup alignments.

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

In Step 3,
[`screen_barcoding_markers()`](https://beeamerino.github.io/PhyloCactus/reference/screen_barcoding_markers.md)
admits a locus into the candidate reference library whenever at least 20
accepted species carry two or more sequences
(`min_species_with_replica = 20L`), while flagging substitution
saturation (`K80` gamma regression slope `< 0.3`; Kimura, 1980) and
multicopy paralogy (*pepC-like*) in every output table without automatic
exclusion.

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

In Step 4,
[`finalize_barcoding_library()`](https://beeamerino.github.io/PhyloCactus/reference/finalize_barcoding_library.md)
removes and logs non-homologous outlier accessions, collapses identical
intraspecific sequences into unique species haplotypes per locus, and
re-verifies the 20-species replication rule on deduplicated haplotypes
before writing the finalized `LIB_<locus>.fasta` alignments.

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

The finalized GenBank-derived reference library of `PhyloCactus`
(`0.5.10`) covers 15 loci ordered canonically into 12 plastid regions
(*atpB-rbcL*, *matK*, *ndhF-rpl32*, *psbA-trnH*, *psbE-petL*,
*psbJ-petA*, *rbcL*, *rpL16*, *rpl32-trnL*, *trnL-trnF*, *trnQ-rps16*
and *trnS-trnG*) followed by three nuclear regions (`ITS`, *pepC-like*
and *phyC*). Those 15 alignments hold `7,607` distinct sequences
spanning `1,205` accepted species across `139` genera (`61.3%` of the
`1,965` checklist species). Single-sequence species outnumber
multi-accession species within every locus, constraining the empirical
sample available for intraspecific variance estimation.

![\*\*Figure 2.\*\* Reference alignment of \*matK\* in the library
(\`1,446\` sequences across \`2,466\` aligned columns), showing
(\*\*A\*\*) per-column nucleotide occupancy and (\*\*B\*\*) sequence
rows ordered alphabetically by genus and shaded by nucleotide base (gaps
in white). Most submissions span a central \`~800\`-column core while
fewer than two thirds extend into the flanking
regions.](figures/Figure_TB1_alignment_matK.png)

**Figure 2.** Reference alignment of *matK* in the library (`1,446`
sequences across `2,466` aligned columns), showing (**A**) per-column
nucleotide occupancy and (**B**) sequence rows ordered alphabetically by
genus and shaded by nucleotide base (gaps in white). Most submissions
span a central `~800`-column core while fewer than two thirds extend
into the flanking regions.

![\*\*Figure 3.\*\* Reference alignment of nuclear ITS in the library
(\`685\` sequences across \`949\` aligned columns), formatted as in
Figure 2. Most accessions span a \`~550\`-column central core flanked by
sparsely occupied terminal
columns.](figures/Figure_TB1_alignment_ITS.png)

**Figure 3.** Reference alignment of nuclear ITS in the library (`685`
sequences across `949` aligned columns), formatted as in Figure 2. Most
accessions span a `~550`-column central core flanked by sparsely
occupied terminal columns.

![\*\*Figure 4.\*\* Presence (dark grey) and absence (light grey) across
the 15 reference library loci (columns ordered into 12 plastid loci
followed by nuclear ITS, \*pepC-like\* and \*phyC\*) and the 1,205
sampled Cactaceae species (rows ordered by genus). Zero species carry
all 15 loci, and locus availability clusters sharply by
genus.](figures/Figure_TB2_species_by_locus.png)

**Figure 4.** Presence (dark grey) and absence (light grey) across the
15 reference library loci (columns ordered into 12 plastid loci followed
by nuclear ITS, *pepC-like* and *phyC*) and the 1,205 sampled Cactaceae
species (rows ordered by genus). Zero species carry all 15 loci, and
locus availability clusters sharply by genus.

![\*\*Figure 5.\*\* Sequence retention funnel per locus across the four
library-construction stages (\`assembled\`, \`curated\`, \`homologous\`
and \`library\`, with free y-axis scales across facets). Collapsing
identical intraspecific haplotypes at the final step accounts for the
largest numeric reduction in most loci.](figures/Figure_TB3_funnel.png)

**Figure 5.** Sequence retention funnel per locus across the four
library-construction stages (`assembled`, `curated`, `homologous` and
`library`, with free y-axis scales across facets). Collapsing identical
intraspecific haplotypes at the final step accounts for the largest
numeric reduction in most loci.

![\*\*Figure 6.\*\* (\*\*A\*\*) Sequence lengths (bp, log10 scale) per
locus before and after Step 1 trimming above 2,000 bp. (\*\*B\*\*)
Library species counts per locus grouped by distinct haplotype count
(\`1\`, \`2\`, \`3 to 5\`, \`6 or more\`), where single-sequence species
predominate across all 15
loci.](figures/Figure_TB4_lengths_and_replicates.png)

**Figure 6.** (**A**) Sequence lengths (bp, log10 scale) per locus
before and after Step 1 trimming above 2,000 bp. (**B**) Library species
counts per locus grouped by distinct haplotype count (`1`, `2`,
`3 to 5`, `6 or more`), where single-sequence species predominate across
all 15 loci.

![\*\*Figure 7.\*\* Taxonomic coverage of the 15-locus reference library
across the 1,965 accepted checklist species. (\*\*A\*\*) Fraction of
checklist species sampled per locus and across any locus combined
(\`1,205\` species), and (\*\*B\*\*) sampled species fraction per genus
against accepted genus richness (log10
scale).](figures/Figure_TB7_taxonomic_coverage.png)

**Figure 7.** Taxonomic coverage of the 15-locus reference library
across the 1,965 accepted checklist species. (**A**) Fraction of
checklist species sampled per locus and across any locus combined
(`1,205` species), and (**B**) sampled species fraction per genus
against accepted genus richness (log10 scale).

### Step 5: validation folds

In Step 5,
[`build_barcoding_folds()`](https://beeamerino.github.io/PhyloCactus/reference/build_barcoding_folds.md)
constructs two deterministic, leakage-checked cross-validation schemes
from the finalized library. Scheme `E` holds out one sequence at a time
from multi-sequence species to test species-level assignment when
conspecific reference records remain in training. Scheme `G` holds out
every sequence of a target species inside multi-species genera to test
genus-level assignment and false-positive species rates when the true
species is absent from the library.

``` r

build_barcoding_folds(
  library_dir = "11_barcoding/4_library",
  output_dir = "11_barcoding/5_folds"
)
```

### Step 6: barcode gap

In Step 6,
[`analyze_barcode_gap()`](https://beeamerino.github.io/PhyloCactus/reference/analyze_barcode_gap.md)
computes pairwise intraspecific distances and minimum interspecific
nearest-neighbour distances per locus under uncorrected *p*-distance and
Kimura’s two-parameter model (`K80`; Kimura, 1980) over pairs sharing at
least `100` aligned bases. Because intraspecific and interspecific
distance distributions overlap across every locus, no locus exhibits a
discrete barcode gap (Meyer & Paulay, 2005). Nearest-neighbour
remoteness cutoffs are therefore calibrated empirically on Scheme `G`
folds in Step 9, while user specimen queries rely on `IdTaxa` k-mer
confidence scores rather than pairwise distances.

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

In Step 7,
[`classify_barcoding_folds()`](https://beeamerino.github.io/PhyloCactus/reference/classify_barcoding_folds.md)
evaluates the Scheme `E` and Scheme `G` folds under two classification
engines. The local nearest-neighbour classifier strips gaps from each
held-out query, aligns it into its fold’s training alignment via
`MAFFT --add --keeplength` (Katoh & Frith, 2012), and classifies
`11,180` total queries across the 15 loci in `3 h 14 min` on an Apple M2
Pro (`8` workers, `24.1` core-hours). Alongside it, `IdTaxa`
(`DECIPHER`; Murali *et al*., 2018; Wright, 2024) trains an
alignment-free k-mer decision tree on each fold (`126` core-hours on a
computing cluster); setting `idtaxa_tables` copies those merged cluster
predictions directly into `11_barcoding/7_classifier/`.

``` r

# Fast internal check: exact leave-one-out over the pre-aligned locus distance matrix.
classify_barcoding_folds(
  library_dir = "11_barcoding/4_library",
  folds_dir = "11_barcoding/5_folds",
  output_dir = "11_barcoding/7_classifier",
  method = "nn",
  model = "raw",
  min_comparable = 100L
)

# Realistic de novo alignment evaluation: strip gaps, orient against training sequences, and align
# each query independently via MAFFT --add --keeplength across n_workers parallel processes.
classify_barcoding_folds(
  library_dir = "11_barcoding/4_library",
  folds_dir = "11_barcoding/5_folds",
  output_dir = "11_barcoding/7_classifier",
  method = "nn",
  alignment = "add",
  workers = n_workers,
  notify = notify_email
)

# Copy precomputed HPC cluster IdTaxa fold predictions when idtaxa_tables is set.
if (!is.null(idtaxa_tables)) {
  file.copy(list.files(idtaxa_tables, pattern = "^TABLE_barcoding_(predictions_(species|genus)|timing)_idtaxa\\.csv$",
                       full.names = TRUE),
            "11_barcoding/7_classifier", overwrite = FALSE)
}
```

### `IdTaxa` on a computing cluster

Because `IdTaxa` calls
[`DECIPHER::LearnTaxa()`](https://rdrr.io/pkg/DECIPHER/man/LearnTaxa.html)
afresh on every held-out fold, full cross-validation across all 15 loci
consumes `126` core-hours, and minor floating-point differences across
CPU architectures can shift boundary bootstrap scores. One SLURM cluster
run archived as merged prediction tables ensures bit-exact threshold
calibration. In R,
[`generate_barcoding_job_scripts()`](https://beeamerino.github.io/PhyloCactus/reference/generate_barcoding_job_scripts.md)
writes an 88-task SLURM job array, a dependent merge job invoking
[`merge_barcoding_chunks()`](https://beeamerino.github.io/PhyloCactus/reference/merge_barcoding_chunks.md)
once all array tasks complete, and a master `submit.sh` wrapper; the
sister-family outgroup control
(`run_barcoding_controls(method = "idtaxa", controls = "CN2")`) executes
on the cluster alongside those tasks.

``` r

generate_barcoding_job_scripts(
  library_dir = "11_barcoding/4_library",
  folds_dir = "11_barcoding/5_folds",
  classifier_dir = "11_barcoding/idtaxa_cluster",
  method = "idtaxa",
  n_chunks = 88L,              # one array task each
  seed = 1L,
  threshold = 60,
  cluster_mem = "24G",         # about 16 GiB peak memory when evaluating all 15 loci
  cluster_time = "06:00:00"
)
```

Set `idtaxa_tables` in the Setup block to `11_barcoding/idtaxa_cluster`
once the merged CSV files return from the cluster, then re-run Steps 7
through 10 so threshold sweeps and summary tables include both `nn_add`
and `idtaxa`.

### Step 8: negative controls

Before accuracy metrics are interpreted,
[`run_barcoding_controls()`](https://beeamerino.github.io/PhyloCactus/reference/run_barcoding_controls.md)
executes three negative controls (`CN1`, `CN2` and `CN3`). Label
permutation (`"CN1"`) shuffles training species labels across 10
replicates to confirm that predictions depend solely on taxonomic
training associations rather than pipeline artifacts (accession leakage
itself is blocked earlier by
[`build_barcoding_folds()`](https://beeamerino.github.io/PhyloCactus/reference/build_barcoding_folds.md)).
Outgroup specificity (`"CN2"`) challenges the cactus library with
sequences from sister Portulacineae genera in Anacampserotaceae,
Portulacaceae and Talinaceae (Nyffeler & Eggli, 2010), and
resubstitution (`"CN3"`) quantifies optimism when queries remain inside
their own training set. At operating cutoffs, `IdTaxa` rejects `100%` of
comparable Portulacineae outgroup queries across every locus, whereas
nearest-neighbour remoteness cutoffs reject outgroups across six plastid
loci but fail in nuclear ITS where inter-family distances overlap
intrafamilial cactus distances.

``` r

# Assemble sister-family outgroup queries from 0_phylotaR_raw_Outgroup without Cactaceae checklist filtering.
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

# Align outgroup queries via MAFFT --add --keeplength and run CN1, CN2 and CN3 (~11 minutes locally).
run_barcoding_controls(
  library_dir = "11_barcoding/4_library",
  folds_dir = "11_barcoding/5_folds",
  output_dir = "11_barcoding/8_controls",
  outgroup_dir = "11_barcoding/8_controls/outgroup/1_assembly",
  method = "nn",
  permutations = 10L,
  seed = 1L
)
if (!is.null(idtaxa_tables)) {
  file.copy(file.path(idtaxa_tables, "TABLE_barcoding_cn2_queries_idtaxa.csv"), "11_barcoding/8_controls",
            overwrite = FALSE)
}
```

### Step 9: thresholds

In Step 9,
[`sweep_barcoding_threshold()`](https://beeamerino.github.io/PhyloCactus/reference/sweep_barcoding_threshold.md)
calibrates decision cutoffs from the Scheme `G` (species-absent) fold
distributions. For nearest-neighbour classification, it sets per-locus
distance remoteness thresholds at the `0.99` quantile of Scheme `G`. For
`IdTaxa`, genus calls retain `DECIPHER`’s default operating confidence
of `60`, while `TABLE_barcoding_species_threshold_idtaxa.csv` sets a
stricter per-locus species threshold equal to the `0.95` quantile of
false-positive species confidence in Scheme `G` (floored at `60`). In
addition, *rbcL* is restricted permanently to genus rank
(`genus_only_loci = "rbcL"`) because empirical benchmarks across public
Sanger records and plastomes (Tutorial 6) showed that only `11` of `34`
*rbcL* species calls were correct.

``` r

sweep_barcoding_threshold(
  classifier_dir = "11_barcoding/7_classifier",
  controls_dir = "11_barcoding/8_controls",
  output_dir = "11_barcoding/9_threshold",
  alignment = "add",
  q = 0.99,
  quantile_type = 1L
)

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

In Step 10,
[`summarise_barcoding_metrics()`](https://beeamerino.github.io/PhyloCactus/reference/summarise_barcoding_metrics.md)
tabulates per-locus and per-scheme query counts alongside class-specific
precision and recall across five mutually exclusive outcomes: correct
species, correct genus, taxonomic abstention (`no answer`), wrong
species and wrong genus.

``` r

summarise_barcoding_metrics(
  classifier_dir = "11_barcoding/7_classifier",
  threshold_dir = "11_barcoding/9_threshold",
  library_dir = "11_barcoding/4_library",
  output_dir = "11_barcoding/11_metrics",
  methods = if (is.null(idtaxa_tables)) "nn_add" else c("nn_add", "idtaxa")
)
```

After Step 10 completes, the tutorial script exports diagnostic plots
into `11_barcoding/figures/` covering per-locus alignments,
taxon-by-locus occupancy, curation funnels and amplicon length trimming.
Additional figures summarize cross-validation accuracy against
congeneric sampling and gap fraction, checklist coverage, and regional
validation rates across Chilean cactus genera relative to *Opuntia* and
*Mammillaria*. Because cross-validation evaluates held-out records drawn
from the same curated GenBank pool, fold metrics provide an upper bound
relative to newly sequenced wild specimens evaluated in Step 11 and
Tutorial 6.

![\*\*Figure 8.\*\* Cross-validation accuracy per genus scaled by query
count, comparing (\*\*A\*\*) Scheme \`E\` correct-species rate against
library species per genus (log10 scale) and (\*\*B\*\*) expected
genus-level accuracy weighted by checklist sampling fraction against the
proportion of accepted species sampled in the
library.](figures/Figure_TB5_accuracy_against_sampling.png)

**Figure 8.** Cross-validation accuracy per genus scaled by query count,
comparing (**A**) Scheme `E` correct-species rate against library
species per genus (log10 scale) and (**B**) expected genus-level
accuracy weighted by checklist sampling fraction against the proportion
of accepted species sampled in the library.

![\*\*Figure 9.\*\* Proportions of cross-validation outcomes (\`species
correct\`, \`genus correct\`, taxonomic abstention, \`wrong species\`,
\`wrong genus\`) across query alignment-coverage bins in Scheme \`E\`
(species present in training) and Scheme \`G\` (species absent from
training).](figures/Figure_TB6_accuracy_against_missing_data.png)

**Figure 9.** Proportions of cross-validation outcomes
(`species correct`, `genus correct`, taxonomic abstention,
`wrong species`, `wrong genus`) across query alignment-coverage bins in
Scheme `E` (species present in training) and Scheme `G` (species absent
from training).

![\*\*Figure 10.\*\* Cross-validation outcome proportions under Scheme
\`E\` and Scheme \`G\` comparing genera native to Chile against
\*Opuntia\*, \*Mammillaria\* and all remaining Cactaceae
genera.](figures/Figure_TB9_chilean_genera.png)

**Figure 10.** Cross-validation outcome proportions under Scheme `E` and
Scheme `G` comparing genera native to Chile against *Opuntia*,
*Mammillaria* and all remaining Cactaceae genera.

### Step 11: identification of a sample

In Step 11,
[`identify_barcoding_query()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_query.md)
extracts target library loci from an unknown sequence input, classifies
each recovered locus independently with `IdTaxa` against its calibrated
per-locus thresholds, and writes both CSV prediction tables and a
self-contained HTML report.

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

# Additional entry points for multi-sample sheets, genome assemblies (minimap2 + samtools),
# and paired-end Illumina reads (fastp + GetOrganelle):
# identify_barcoding_samples("my_samples.csv")
# identify_barcoding_assembly("my_assembly.fasta", run_name = "my_assembly")
# identify_barcoding_reads("my_run_1.fastq.gz", "my_run_2.fastq.gz", run_name = "my_run")
```

When supplied with FASTA records, a GenBank flat file, a `DNAStringSet`
or a named character vector,
[`identify_barcoding_query()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_query.md)
processes each of the 15 library loci through four deterministic stages.
It first locates homologous segments on either strand by 20-mer matching
and crops target loci out of long records such as complete plastomes.
Recovered segments are then trimmed to the well-sampled alignment core
so flanking tails shared with only one or two reference accessions
cannot drive spurious species calls. Next, it scores the trimmed query
with `IdTaxa` trained on the full locus alignment and, whenever genus
confidence reaches `60`, re-evaluates the query on the core columns of
that named genus. State 1 (`Species`) is assigned only when species
confidence meets the locus-specific species threshold, and state 2
(`Genus`) is assigned when genus confidence reaches `60` without passing
the species cutoff. All remaining outcomes enter state 3, separating
taxonomic abstention (`no answer`, due to `low_confidence` or
`short_overlap` on a present locus) from physical absence of the locus
in the query (`Locus not in query`, `reason == "no_overlap"`).

In the bundled plastome example of *Mammillaria zephyranthoides*
(`MN517611.1`), *matK* assigns the specimen correctly to *M.
zephyranthoides* (`82.8` confidence versus its `66.9` threshold), the
remaining 11 plastid loci return `no answer` (`low_confidence` or
`short_overlap`), and the three nuclear loci (`ITS`, *pepC-like* and
*phyC*) are physically absent from the chloroplast genome
(`Locus not in query`, `no_overlap`).

Three wrapper functions extend the exact same per-locus `IdTaxa`
classifier and HTML report generator to other sequencing formats.
Multi-specimen projects pass a CSV manifest to
[`identify_barcoding_samples()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_samples.md),
while
[`identify_barcoding_assembly()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_assembly.md)
maps nuclear or organelle genome assemblies (`.fasta` or `.fna.gz`) onto
the 15 reference loci with `minimap2` (Li, 2018) and slices aligned
regions with `samtools` (Danecek *et al*., 2021). Raw paired-end
Illumina genome-skim reads are trimmed with `fastp` (Chen *et al*.,
2018) and assembled de novo into plastome and nuclear ribosomal contigs
with `GetOrganelle` (Jin *et al*., 2020) inside
[`identify_barcoding_reads()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_reads.md),
entering strictly as specimen queries rather than library training
records.

### Tables of the run

The nine CSV summaries below record the empirical state of the reference
library from initial Step 3 screening and Step 4 haplotype deduplication
through Step 6 barcode-gap distributions, Step 8 negative controls, Step
9 operating thresholds and Step 10 classification accuracy.

``` r

print(utils::read.csv("11_barcoding/3_screening/TABLE_barcoding_marker_screening.csv"))
print(utils::read.csv("11_barcoding/4_library/TABLE_barcoding_library_summary.csv"))
# Accessions and decisions per locus, from assembly to library
print(utils::read.csv("11_barcoding/4_library/TABLE_barcoding_funnel.csv"))
# Species and genera inside and outside the denominator, per locus and scheme
print(utils::read.csv("11_barcoding/5_folds/TABLE_barcoding_folds_summary.csv"))
# Barcode gap per locus and model, with the candidate threshold and its decision
print(utils::read.csv("11_barcoding/6_gap/TABLE_barcoding_gap_summary.csv"))
# Negative controls: label permutation (CN1) and Portulacineae outgroup specificity (CN2)
print(utils::read.csv("11_barcoding/8_controls/TABLE_barcoding_cn1_verdict.csv"))
print(utils::read.csv("11_barcoding/8_controls/TABLE_barcoding_cn2_outgroup.csv"))

# Operating remoteness and confidence thresholds per locus
print(utils::read.csv("11_barcoding/9_threshold/TABLE_barcoding_threshold_operating.csv"))
# Precision, recall and outcome counts per locus and validation scheme
print(utils::read.csv("11_barcoding/11_metrics/TABLE_barcoding_metrics_summary_nn_add.csv"))
```

## Limitations and design decisions

### Empirical limitations of the 15-locus library

Across `PhyloCactus` (`0.5.10`), taxonomic abstention (`no answer`) is
the most frequent per-locus outcome on recovered plastid regions.
Closely related cacti diverge weakly across standard plastid spacers,
most library species carry a single sequence per locus, and `IdTaxa`
withholds assignment whenever k-mer bootstrap confidence falls below
threshold. When a species-level call is issued, it typically rests on
one informative locus (most often *matK* in plastomes or `ITS` in Sanger
sets), making cross-locus agreement in the HTML report the primary
safeguard against error. False-positive species calls remain rare after
per-locus threshold calibration (quantified by input type in Tutorial 6)
and arise mainly when a query’s true species is absent from the
`1,205`-species library or shares an identical haplotype with a
congener. Finally, because nearest-neighbour remoteness cutoffs fail to
reject Portulacineae outgroups in nuclear `ITS`, distance-based
classification is restricted to internal benchmarking while specimen
queries run exclusively through `IdTaxa`.

### Architectural design decisions

Five deliberate methodological choices govern Module 14. First, loci are
never concatenated into a composite query alignment because independent
per-locus classification exposes cytonuclear discordance, chimeras and
single-locus misidentifications that concatenation masks. Second, every
present locus returns a graded three-state verdict (`Species`, `Genus`
or `no answer`, separated from `Locus not in query`), requiring species
confidence to clear the locus-specific Scheme `G` threshold while
listing sub-threshold species matches strictly as unaccepted
alternatives. Third, whenever two recovered loci assign conflicting
taxa, the specimen-level summary reports an explicit taxonomic conflict
rather than averaging confidence scores. Fourth, the reference library
is built from curated Sanger locus records (plus optional user vouchers)
rather than unverified raw genome-skim assemblies, reserving
[`identify_barcoding_reads()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_reads.md)
for query assembly. Fifth, multicopy paralogy (*pepC-like*) and
substitution saturation are flagged transparently in output tables
rather than silently censored, leaving disagreements between plastid
loci and nuclear loci visible as empirical inter-locus conflict. Worked
public queries across all input formats and empirical error benchmarks
are presented in [Tutorial 6: Identifying a
sample](https://beeamerino.github.io/PhyloCactus/articles/tutorial-6-cactus-barcoding-identification.html).

## References

- Bennett *et al*., 2018. phylotaR: an automated pipeline for retrieving
  orthologous DNA sequences from GenBank in R. *Life*, 8(2), 20.
  <https://doi.org/10.3390/life8020020>
- Chen *et al*., 2018. fastp: an ultra-fast all-in-one FASTQ
  preprocessor. *Bioinformatics*, 34(17), i884–i890.
  <https://doi.org/10.1093/bioinformatics/bty560>
- Danecek *et al*., 2021. Twelve years of SAMtools and BCFtools.
  *GigaScience*, 10(2), giab008.
  <https://doi.org/10.1093/gigascience/giab008>
- Jin *et al*., 2020. GetOrganelle: a fast and versatile toolkit for
  accurate de novo assembly of organelle genomes. *Genome Biology*,
  21, 241. <https://doi.org/10.1186/s13059-020-02154-5>
- Katoh & Frith, 2012. Adding unaligned sequences into an existing
  alignment using MAFFT and LAST. *Bioinformatics*, 28(23), 3144–3146.
  <https://doi.org/10.1093/bioinformatics/bts578>
- Katoh & Standley, 2013. MAFFT multiple sequence alignment software
  version 7: improvements in performance and usability. *Molecular
  Biology and Evolution*, 30(4), 772–780.
  <https://doi.org/10.1093/molbev/mst010>
- Kimura, 1980. A simple method for estimating evolutionary rates of
  base substitutions through comparative studies of nucleotide
  sequences. *Journal of Molecular Evolution*, 16(2), 111–120.
  <https://doi.org/10.1007/BF01731581>
- Korotkova *et al*., 2021. Cactaceae at Caryophyllales.org – a dynamic
  online species-level taxonomic backbone for the family. *Willdenowia*,
  51(2), 251–270. <https://doi.org/10.3372/wi.51.51208>
- Li, 2018. Minimap2: pairwise alignment for nucleotide sequences.
  *Bioinformatics*, 34(18), 3094–3100.
  <https://doi.org/10.1093/bioinformatics/bty191>
- Meyer & Paulay, 2005. DNA barcoding: error rates based on
  comprehensive sampling. *PLoS Biology*, 3(12), e422.
  <https://doi.org/10.1371/journal.pbio.0030422>
- Murali *et al*., 2018. IDTAXA: a novel approach for accurate taxonomic
  classification of microbiome sequences. *Microbiome*, 6, 140.
  <https://doi.org/10.1186/s40168-018-0521-5>
- Nyffeler & Eggli, 2010. Disintegrating Portulacaceae: a new familial
  classification of the suborder Portulacineae (Caryophyllales) based on
  molecular and morphological data. *Taxon*, 59(1), 227–240.
  <https://doi.org/10.1002/tax.591021>
- Wang *et al*., 2026. phylotaR: Automated Phylogenetic Sequence Cluster
  Identification from ‘GenBank’. *R package version 1.3.0*.
  <https://docs.ropensci.org/phylotaR/>
- Wright, 2024. Fast and flexible search for homologous biological
  sequences with DECIPHER v3. *The R Journal*, 16(2), 191–200.
  <https://doi.org/10.32614/RJ-2024-022>
