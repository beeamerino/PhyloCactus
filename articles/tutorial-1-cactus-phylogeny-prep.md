# Tutorial 1: Data assembly and preparation

## Abstract

Multilocus datasets assembled from GenBank inherit the heterogeneity of
decades of deposition, including inconsistent locus annotations,
duplicated accessions, unvouchered records, orthographic variants and
nomenclatural synonyms. Plant lineages that diversified recently and
rapidly, such as **Cactaceae** (Guerrero *et al*., 2019), compound those
repository errors with low plastid divergence that leaves few
parsimony-informative sites per locus. Incomplete lineage sorting (ILS),
hybridization and introgression make individual locus genealogies
diverge from one another and from the species tree, a discordance that
concatenation does not model. Paralogous gene copies and homeologous
ribotypes retained after polyploidy add a separate layer of orthology
error in multicopy regions such as nuclear ribosomal `ITS`.

Stage 1 of `PhyloCactus` (`0.5.10`, Modules 1 to 6) addresses those
data-quality barriers sequentially. It combines similarity-based
sequence clustering in `phylotaR`, strand-normalized alignment in
`MAFFT`, column masking in `DECIPHER`, saturation and outlier screening,
strict reconciliation against the Caryophyllales.org checklist
(Korotkova *et al*., 2021), joint ingroup-outgroup realignment and
supermatrix concatenation.

## Complete pipeline execution workflow

### Setup: creating a clean workspace

Modules 1 through 6 write numbered subdirectories inside a single
working directory so that intermediate alignments, curation tables and
provenance logs remain isolated from other projects and can be copied or
resumed directly from `tutorial-1-cactus-phylogeny-prep.R`.

``` r

# Create a dedicated tutorial folder on your Desktop (or any preferred location)
tutorial_dir <- "~/Desktop/PhyloCactus_Tutorial"
dir.create(tutorial_dir, showWarnings = FALSE)

# Set the tutorial folder as your working directory
setwd(tutorial_dir)

# Copy the standalone Stage 1 tutorial script into the workspace
file.copy(
  system.file("scripts", "tutorial-1-cactus-phylogeny-prep.R", package = "PhyloCactus"),
  file.path(tutorial_dir, "tutorial-1-cactus-phylogeny-prep.R")
)
```

### Module 1: mine orthologous sequence clusters and retrieve metadata

Module 1 retrieves orthologous sequence clusters from GenBank with
`phylotaR`, which groups records by all-by-all `BLAST+` similarity
rather than relying on submitter gene annotations (Bennett *et al*.,
2018; Wang *et al*., 2026). The default ingroup comprises **Cactaceae**
(NCBI Taxonomy ID `3593`), and outgroup sampling covers six genera
across three sister families in suborder Portulacineae of Caryophyllales
(Nyffeler & Eggli, 2010). Those outgroup genera are *Anacampseros*
(`107583`), *Talinopsis* (`107598`) and *Grahamia* (`107617`) in
**Anacampserotaceae**, *Portulaca* (`3582`) in **Portulacaceae**, and
*Talinum* (`107600`) plus *Talinella* (`108056`) in **Talinaceae**.

Sampling **Talinaceae** places the root outside the
Anacampserotaceae-Cactaceae-Portulacaceae (ACP) clade. In a supermatrix
containing only Cactaceae, Anacampserotaceae and Portulacaceae rooted on
Portulacaceae, sisterhood between Cactaceae and Anacampserotaceae would
be forced by outgroup rooting rather than tested by the alignments.
Including Talinaceae makes the ACP crown an internal node so
maximum-likelihood (ML) inference can evaluate competing branching
orders among the three families (Ramírez-Barahona *et al*., 2020;
Zuntini *et al*., 2024), while *Amphipetalum* (`1835425`) is omitted
because GenBank holds zero nucleotide records for that genus.

Eighteen of the 28 outgroup terminals in the October 2026 reference run
carry sequences for only a single locus. Within the eight Talinaceae
terminals, *Talinum afrum* is sampled only for *trnL-trnF*, *T. lineare*
and *T. polygaloides* only for *matK*, and *T. paniculatum* plus
*Talinella microphylla* only for `ITS`, so *T. afrum* and *T.
paniculatum* share zero aligned sites. Outgroup terminals populate five
of the 13 supermatrix partitions (`ITS`, *matK* and *rbcL* in
Anacampserotaceae, `ITS`, *matK*, *psbA-trnH*, *rbcL* and *trnL-trnF* in
Portulacaceae, and `ITS`, *matK* and *trnL-trnF* in Talinaceae) and are
absent from the remaining eight.

Molecular locus definitions and manual accession blacklists ship inside
`inst/extdata` and are resolved via
[`system.file()`](https://rdrr.io/r/base/system.file.html), whereas
`inst/extdata` bundles zero taxonomic checklist files. Instead, species
names are reconciled in Module 4 against the external Caryophyllales.org
taxonomic checklist, whose Excel workbook lists accepted species of
Cactaceae and Anacampserotaceae (Hernández-Ledesma *et al*., 2015) in
separate sheets and drops synonyms, infraspecific trinomials and
orthographic variants without automatic synonym expansion.

To supply that checklist, request the workbook from the
Caryophyllales.org editorial team (<https://caryophyllales.org>), save
it locally and store its path in `~/.Renviron` under
`PHYLOCACTUS_CHECKLIST`. Every downstream taxonomic module calls
[`phylocactus_checklist()`](https://beeamerino.github.io/PhyloCactus/reference/phylocactus_checklist.md),
which reads that environment variable, stops with setup instructions if
it is unset, and compares the file MD5 checksum against the `2026-07-01`
reference workbook (`0ab7855cef6fe7db0e0105646d5fee08`) because later
checklist releases can shift accepted species counts.

Locus retrieval is governed by two external lookup tables in
`inst/extdata` that users can customize for other plant groups without
editing package code. Specifically, `target_genes.txt` lists 73 query
entries (71 distinct gene and spacer strings) targeted during cluster
extraction, and `genes_map.csv` maps 87 synonymous or misspelled GenBank
sequence annotations (such as `"pbsA-trnH"`, `"trnH-psbA"` and
`"maturase K"`) onto 32 canonical locus identifiers.

Curated accession blacklists in `manual_exclusions_ingroup.csv` and
`manual_exclusions_outgroup.csv` remove 102 problematic GenBank records
keyed by locus and accession (`60` across five ingroup loci and `42`
across 13 outgroup loci). Those 102 excluded records comprise 25
non-homologous ITS sequences, 21 annotated ITS pseudogenes, one chimeric
*matK* accession, and 55 multi-cluster or mislabelled accessions
resolved manually (`13` ingroup and `42` outgroup). Passing
`apply_manual_exclusions = TRUE` (the default, stated explicitly below)
records the active blacklist in `TABLE_MANUAL_EXCLUSIONS_*.csv`, whereas
`apply_manual_exclusions = FALSE` retains the uncurated cluster pool so
users can quantify how manual exclusions affect downstream alignments.

During ingroup extraction,
[`assemble_ingroup_phylotar()`](https://beeamerino.github.io/PhyloCactus/reference/assemble_ingroup_phylotar.md)
parses `phylotaR` clusters for Cactaceae (`3593`), applies basic
organism-string formatting without checklist filtering, standardizes
locus labels through `genes_map.csv`, retains target loci from
`target_genes.txt` meeting `min_species`, and removes blacklisted
accessions. Accepted clusters are written as unaligned per-locus FASTA
files inside `1_phylotaR_out_Ingroup` (capital `I`) alongside
`TABLE_ACCESSION_OCCUPANCY_INGROUP_CLEAN.csv`; taxonomic reconciliation
against the Caryophyllales.org checklist occurs later in Module 4
([`integrate_and_clean_markers()`](https://beeamerino.github.io/PhyloCactus/reference/integrate_and_clean_markers.md)).

Although `phylotaR` mines accessions between 100 and 5,000 bp, records
longer than 2,000 bp (such as *matK* submissions carrying flanking
*trnK* introns) are trimmed before per-species deduplication to the
shared span covered by shorter records (`<= 2,000` bp) of the same
locus. Long accessions with zero overlap against that canonical amplicon
span are dropped, and any locus lacking records of `<= 2,000` bp
produces no FASTA output (`no_shorter_records` in
`TABLE_LONG_RECORDS_CUT_INGROUP.csv` and
`TABLE_LONG_RECORDS_CUT_OUTGROUP.csv`). In the reference run, Module 1
trimmed 595 ingroup and 51 outgroup records while dropping one ingroup
record and 15 outgroup records (`12` in *matK-trnK* and `3` in
*pepC-like*) that lacked shorter reference amplicons.

For the sister families,
[`assemble_outgroup_phylotar()`](https://beeamerino.github.io/PhyloCactus/reference/assemble_outgroup_phylotar.md)
applies the identical clustering, alias-mapping and length-trimming
rules across the six Portulacineae genera while restricting output to
canonical loci recovered in the ingroup. Its unaligned FASTA files and
`TABLE_ACCESSION_OCCUPANCY_OUTGROUP_CLEAN.csv` are written to
`1_phylotaR_out_Outgroup` (capital `O`) for alignment in Module 2.

``` r

library(PhyloCactus)

# Define and create working directories for `phylotaR`
dir.create("0_phylotaR_raw_Ingroup", showWarnings = FALSE)
dir.create("0_phylotaR_raw_Outgroup", showWarnings = FALSE)

# Mine ingroup taxonomic database
ingroup_assembly <- assemble_ingroup_phylotar(
  wd_path = "0_phylotaR_raw_Ingroup",
  target_genes_file = system.file("extdata", "target_genes.txt", package = "PhyloCactus"),
  genes_map_file = system.file("extdata", "genes_map.csv", package = "PhyloCactus"),
  manual_exclusions_file = system.file("extdata", "manual_exclusions_ingroup.csv", package = "PhyloCactus"),
  apply_manual_exclusions = TRUE,
  min_species = 50,
  force_download = FALSE,
  # The length limits of a new mining: records of 100 to 5000 bases (the defaults). The workspace
  # of 0_phylotaR_raw_Ingroup/ is read as it is when it exists, so they act only on a first mining.
  mnsql = 100L,
  mxsql = 5000L,
  # Email when a mining ends or fails; TRUE needs MY_EMAIL and a blastula credentials file, as in
  # Tutorial 2. The mining took 50 minutes for the ingroup and 10 for the outgroup.
  notify = FALSE
)

# Mine outgroup taxonomic database
outgroup_assembly <- assemble_outgroup_phylotar(
  wd_path = "0_phylotaR_raw_Outgroup",
  target_genes_file = system.file("extdata", "target_genes.txt", package = "PhyloCactus"),
  genes_map_file = system.file("extdata", "genes_map.csv", package = "PhyloCactus"),
  manual_exclusions_file = system.file("extdata", "manual_exclusions_outgroup.csv", package = "PhyloCactus"),
  apply_manual_exclusions = TRUE,
  # Anacampserotaceae: Talinopsis (107598), Grahamia (107617), Anacampseros (107583).
  # Portulacaceae: Portulaca (3582).
  # Talinaceae: Talinum (107600), Talinella (108056).
  outgroups = c("107598", "107617", "107583", "3582", "107600", "108056"),
  force_download = FALSE,
  mnsql = 100L,
  mxsql = 5000L,
  notify = FALSE
)

# Load the accepted species checklist from PHYLOCACTUS_CHECKLIST in ~/.Renviron
checklist_path <- phylocactus_checklist()
if (file.exists(checklist_path)) {
  sheets <- readxl::excel_sheets(checklist_path)
  checklist_sheets <- sheets[!grepl("^facts", sheets, ignore.case = TRUE)]
  list_df <- lapply(checklist_sheets, function(sh) {
    readxl::read_excel(checklist_path, sheet = sh)
  })
  cactaceae_checklist <- dplyr::bind_rows(list_df)
  message(paste("Loaded", nrow(cactaceae_checklist), "taxa from the accepted checklist."))
}
```

### Module 2: align sequences and mask low-confidence regions

Multiple sequence alignment defines the positional homology assumptions
on which model selection, tree search and divergence dating rely,
because misaligned indels or inverted strands introduce spurious
terminal substitutions. In Module 2,
[`run_alignment_pipeline()`](https://beeamerino.github.io/PhyloCactus/reference/run_alignment_pipeline.md)
aligns each locus from Module 1 with `MAFFT` (Katoh & Standley, 2013)
and masks hypervariable or poorly aligned column blocks in the ingroup
with
[`DECIPHER::MaskAlignment()`](https://rdrr.io/pkg/DECIPHER/man/MaskAlignment.html)
(Wright, 2024).

When column masking is active (`mask_alignment_regions = TRUE`),
[`run_alignment_pipeline()`](https://beeamerino.github.io/PhyloCactus/reference/run_alignment_pipeline.md)
filters rows and columns by gap occupancy (`min_non_gap_fraction`,
`max_missing_fraction`) and enforces
`min_masked_alignment_length = 100L` as an absolute post-masking width
floor. Because gap fractions are computed relative to the surviving
masked columns, a locus stripped down to a few conserved bases would
otherwise pass fractional occupancy checks. Higher values of
`min_masked_alignment_length` reject short, heavily masked loci and
record the threshold trigger under `decision_reason` in the alignment
manifest.

Before `MAFFT` runs, `fix_strand = TRUE` orients every accession of a
locus onto its majority 20-mer strand. Because GenBank archives
sequences on whichever strand the submitter uploaded and `MAFFT` does
not reverse-complement opposite-strand records by default, unflipped
reverse accessions align as false outliers and drop out silently during
Module 5 occupancy filtering. Forward and reverse k-mer match counts per
accession are written to `tables/LOG_STRAND_<marker>.csv`, while records
that share 20-mers with neither strand remain unflipped so
non-homologous contaminants stay visible.

In the reference dataset, *Portulaca oleracea* and *P. pilosa* *matK*
records and outgroup accessions of *atpI-atpH* and *ndhA* were deposited
in reverse orientation alongside 502 ingroup records concentrated in
*rpL16* (`156`), *rpl32-trnL* (`150`), *psbA-trnH* (`126`) and
*psbE-petL* (`45`). Without strand normalization, those accessions fail
Module 5 occupancy filters and drop out unrecorded; `fix_strand = TRUE`
rescues them, accounting for `120` of `690` retained ingroup sequences
in *rpL16*, `119` of `532` in *psbA-trnH*, `140` of `167` in
*rpl32-trnL* and `40` of `137` in *psbE-petL*. Because Module 2 orients
ingroup and outgroup pools separately, whole-pool strand disagreement
between them is checked later when Module 4 joins both pools
(`reversed_relative_to_ingroup`).

Passing `preserve_iupac = TRUE` retains partial nucleotide ambiguity
codes (`R`, `Y`, `S`, `W`, `K`, `M`, `B`, `D`, `H`, `V`) instead of
collapsing them to `N`. Likelihood kernels in `ModelTest-NG` and
`RAxML-NG` evaluate `R` as an exact `A`-or-`G` state constraint, whereas
collapsing ambiguity codes via `preserve_iupac = FALSE` discards
heterozygous polymorphic signal in multicopy nuclear loci such as ITS.
Raw and post-filtering ambiguity rates (`mean_fraction_ambiguous_*` and
`n_sites_ambiguous_*`) are written to the alignment manifest so loci
with elevated polymorphism can be inspected directly.

Occupancy thresholds (`min_non_gap_fraction`, `max_missing_fraction`,
`min_masked_alignment_length`) apply only to masked alignments and are
skipped whenever `mask_alignment_regions = FALSE`. Every threshold and
masking flag is logged in `2_MAFFT_*/logs/LOG_alignment_run_info.txt`
and `TABLE_marker_alignment_summary_<marker>.csv`, and cached locus
alignments are reused only when all five parameter values match the
previous run.

[`DECIPHER::MaskAlignment()`](https://rdrr.io/pkg/DECIPHER/man/MaskAlignment.html)
runs on the ingroup (`mask_alignment_regions = TRUE`), where dozens to
hundreds of sequences per locus stabilize column-profile scores, but is
disabled for the outgroup (`mask_alignment_regions = FALSE`). Because
outgroup alignments contain only `1` to `66` divergent accessions per
locus, independent outgroup masking collapses *rbcL* from `1,629` to
`67` bp and *psbA-trnH* from `377` to `1` bp, causing those rooting
terminals to fail Module 5 occupancy filters. Outgroup column masking
therefore waits until Module 5, where ingroup and outgroup sequences are
aligned and masked together against one shared column profile.

``` r

# Align ingroup sequences and mask alignments using the automated batch pipeline
ingroup_alignment_manifest <- run_alignment_pipeline(
  input_folder = "1_phylotaR_out_Ingroup",
  output_dir = "2_MAFFT_Cactaceae",
  mask_alignment_regions = TRUE,
  min_non_gap_fraction = 0.30,
  max_missing_fraction = 0.30,
  min_masked_alignment_length = 100L,
  preserve_iupac = TRUE,
  fix_strand = TRUE
)

# Align outgroup sequences, deferring masking to the joint realignment of Module 5.
# The occupancy thresholds are omitted: they are not applied when masking
# is disabled, so passing them here would only suggest a filtering that does not happen.
outgroup_alignment_manifest <- run_alignment_pipeline(
  input_folder = "1_phylotaR_out_Outgroup",
  output_dir = "2_MAFFT_Outgroup",
  mask_alignment_regions = FALSE,
  preserve_iupac = TRUE,
  fix_strand = TRUE
)

# Confirm the masking policy that was actually applied. The outgroup rows must read
# masking_applied = FALSE and status = "OK_NO_MASK". If they read TRUE and "OK", the
# argument did not take effect and every downstream table is the previous dataset.
print(outgroup_alignment_manifest[, c("marker", "masking_applied", "status")])
stopifnot(all(!outgroup_alignment_manifest$masking_applied))
```

### Module 3: evaluate phylogenetic signal and screen ingroup loci

Public Cactaceae clusters that align cleanly in Module 2 can still
harbour fast-saturating intergenic spacers or misidentified outlier
sequences that distort concatenated branch lengths. Module 3
([`run_marker_screening()`](https://beeamerino.github.io/PhyloCactus/reference/run_marker_screening.md))
screens each masked ingroup alignment against two quantitative failure
modes before taxonomic integration: multiple-hit substitution saturation
across the locus as a whole, and individual accessions whose pairwise
evolutionary distance departs sharply from the rest of the alignment.

To test for substitution saturation,
[`run_marker_screening()`](https://beeamerino.github.io/PhyloCactus/reference/run_marker_screening.md)
regresses uncorrected pairwise *p*-distance against gamma-corrected
`K80` distance (Kimura, 1980; Jin & Nei, 1990) computed with
`gamma_shape = 1`. Loci whose regression slope drops below
`saturation_keep_cutoff = 0.5` (with `0.3` as the severe-saturation
diagnostic flag calibrated under `gamma_shape = 1`) or that fail minimum
length (`min_aln_len_to_retain = 200`) and taxon-count
(`min_nseq_to_retain = 100`) thresholds are excluded. Within each
surviving locus, `detect_outlier_sequences()` removes accessions whose
mean ML pairwise distance
([`phangorn::dist.ml`](https://klausvigo.github.io/phangorn/reference/dist.hamming.html))
exceeds `Q3 + 1.5 * IQR`. In the reference run, outlier screening
removed 290 sequences across 14 retained loci, led by *rbcL* (`52`),
*psbA-trnH* (`39`), *trnS-trnG* (`33`), `ITS` (`29`), *trnQ-rps16*
(`29`) and *rpL16* (`27`), plus `81` across the other eight loci. Those
290 excluded records spanned 250 species in 66 genera, including
*Echinocereus* (`35`), *Gymnocalycium* (`21`), *Mammillaria* (`20`),
*Epithelantha* (`15`) and *Opuntia* (`15`).

Every removed sequence, regression slope and length summary is recorded
in `3_Saturation/SUPP_TABLE_marker_screening_summary.csv` (column
`removed`), while the surviving ingroup locus alignments are written to
`3_Saturation/filtered_markers/` for taxonomic reconciliation with the
outgroup pool in Module 4.

``` r

# Sub-select loci with stable saturation regression slopes (slope > 0.5)
screening_summary <- run_marker_screening(
  fasta_folder = "2_MAFFT_Cactaceae/alignments",
  out_base = "3_Saturation",
  min_cols_to_evaluate = 50,
  min_aln_len_to_retain = 200,
  min_nseq_to_retain = 100,
  # Reporting only, and only for the loci that have an outgroup counterpart. Which outgroup
  # loci have none is Module 4's business, not this module's.
  # The summary table gains n_outgroup and n_total so a rejected locus can be
  # seen to carry outgroup data. No retention decision here depends on the outgroup.
  outgroup_folder = "2_MAFFT_Outgroup/alignments",
  saturation_keep_cutoff = 0.5
)
```

### Module 4: integrate and decouple ingroup and outgroup loci

Modules 1 through 3 process ingroup and outgroup sequences independently
without taxonomic synonym filtering. Before joint realignment,
[`integrate_and_clean_markers()`](https://beeamerino.github.io/PhyloCactus/reference/integrate_and_clean_markers.md)
links both pools to cached GenBank accession metadata and reconciles
every ingroup organism label strictly against accepted binomials in the
Caryophyllales.org checklist
([`phylocactus_checklist()`](https://beeamerino.github.io/PhyloCactus/reference/phylocactus_checklist.md)),
rejecting unaccepted synonyms, infraspecific trinomials, hybrids and
orthographic variants rather than attempting fuzzy name resolution.

In the October 2026 reference run, checklist reconciliation rejected 329
of the 1,529 raw ingroup GenBank organism names (`962` of `5,527`
ingroup sequence records). Those 329 rejected labels comprised 291
unaccepted binomials (`879` records), 26 infraspecific trinomials (`23`
under accepted species), nine hybrid formulas, two hyphenated epithets
and one invalid designation. Among the 291 rejected binomials, 36 fall
in 16 unaccepted segregate genera led by *Loxanthocereus* (`13`), while
nine reflect gender or spelling variants of accepted epithets such as
*Ariocarpus agavioides* for *A. agavoides*; all rejected records are
audited in `4_Cleaned/tables/TABLE_raw_with_acceptance.csv`
(`record_status = "rejected_ingroup"`).

Distant Portulacineae outgroups widen total alignment span and inflate
parsimony-informative site counts relative to variation inside Cactaceae
alone. To keep ingroup-only variation auditable,
[`integrate_and_clean_markers()`](https://beeamerino.github.io/PhyloCactus/reference/integrate_and_clean_markers.md)
exports three decoupled FASTA subdirectories inside `4_Cleaned/`:
`cleaned_markers_ingroup` (accepted Cactaceae species only),
`cleaned_markers_outgroup` (*Portulaca*, *Anacampseros*, *Talinopsis*,
*Grahamia*, *Talinum* and *Talinella*), and `cleaned_markers_joint`
(combined FASTA files passed to Module 5).

Alongside the FASTA directories and
`4_Cleaned/logs/LOG_clean_integration_summary.txt`, `4_Cleaned/tables/`
records the full taxonomic and alignment audit trail. Taxon-level
registries comprise `TABLE_taxonomic_backbone_molecular_matrix.csv` (a
master checklist table storing Caryophyllales.org UUIDs, `sid_<marker>`
accessions, `retained_in_phylogeny` and `iucn_redlist_category`),
`TABLE_dataset_species_summary.csv` (checklist recovery rates and locus
counts across **Cactaceae**, **Anacampserotaceae**, **Portulacaceae**
and **Talinaceae**), and `TABLE_species_curation_status.csv`. Locus- and
sequence-level registries comprise decoupled metrics
(`TABLE_marker_metrics_ingroup.csv`,
`TABLE_marker_metrics_outgroup.csv`, `TABLE_marker_metrics_joint.csv`),
parsimony-informative site inflation ratios (`TABLE_marker_summary.csv`,
`pis_inflation_ratio = pis_joint / pis_ingroup`), sequence deduplication
logs (`TABLE_species_marker_sid_matrix.csv`,
`TABLE_sequence_registry_with_acceptance.csv`,
`TABLE_duplicate_resolution_species_marker.csv`), and checklist checksum
provenance (`TABLE_checklist_provenance.json`).

``` r

# Integrate datasets against the accepted names of the checklist and export decoupled directories
integrate_and_clean_markers(
  ingroup_dir = "3_Saturation/filtered_markers",
  outgroup_dir = "2_MAFFT_Outgroup/alignments",
  output_dir = "4_Cleaned",
  accepted_list_file = phylocactus_checklist(),
  metadata_in_file = "1_phylotaR_out_Ingroup/TABLE_ACCESSION_OCCUPANCY_INGROUP_CLEAN.csv",
  metadata_out_file = "1_phylotaR_out_Outgroup/TABLE_ACCESSION_OCCUPANCY_OUTGROUP_CLEAN.csv",
  # The two phylotaR runs cluster independently, so the same region can carry different names.
  # trnL (outgroup, the trnL intron) shares 63% of its 20-mers with trnL-trnF (ingroup), whose
  # amplicon contains that intron. Verified before aliasing: outgroup ndhF shares none with
  # ndhF-rpl32 despite the resemblance, and is not aliased.
  marker_aliases = c(trnL = "trnL_trnF"),
  # readmit_markers overrides the Module 3 verdict for a locus kept on outgroup grounds, not for
  # its ingroup resolution. Left empty; see the note below.
  readmit_markers = NULL,
  readmit_dir = NULL,
  # Alignment-free homology check, ingroup against outgroup, per locus.
  homology_check = TRUE
)
```

The rejected spacer *trnT-psbD* illustrates why outgroup sample size
alone cannot justify readmitting a locus dropped in Module 3. Although
GenBank yields 53 outgroup sequences (`52` *Portulaca* species and one
*Talinopsis*, median length `1,347` bp) alongside 57 ingroup sequences
(median `666` bp), the two clusters cover non-homologous segments. Only
`0.062` of outgroup 20-mers appear in unmasked ingroup *trnT-psbD*
(`0.043` after masking, all on the opposite strand), compared with
`0.27` to `0.58` on the forward strand across *trnL-trnF*, *matK* and
*rbcL* when measured on the Module 2 alignments
(`PhyloCactus:::.marker_homology_share()`).

Enabling `homology_check = TRUE` automates that alignment-free 20-mer
comparison across every retained locus shared by ingroup and outgroup,
writing `4_Cleaned/tables/TABLE_marker_homology_check.csv` and issuing a
warning whenever forward-strand k-mer overlap falls below threshold.
Because k-mer sharing is evaluated prior to joint alignment, low overlap
distinguishes non-homologous regions or opposite-strand pools from
genuinely fast-evolving orthologous spacers that warrant manual
inspection rather than blind exclusion.

### Module 5: joint realignment of curated loci

Separate `MAFFT` alignments of ingroup and outgroup pools cannot be
concatenated directly without misplacing indel boundaries between
Cactaceae and Portulacineae and distorting root branch lengths. In
Module 5,
[`run_joint_realignment()`](https://beeamerino.github.io/PhyloCactus/reference/run_joint_realignment.md)
realigns each combined locus in `4_Cleaned/cleaned_markers_joint` with
`MAFFT` and applies
[`DECIPHER::MaskAlignment()`](https://rdrr.io/pkg/DECIPHER/man/MaskAlignment.html)
once across the complete taxon sample, providing the sole masking pass
applied to outgroup sequences.

After joint masking,
[`run_joint_realignment()`](https://beeamerino.github.io/PhyloCactus/reference/run_joint_realignment.md)
filters individual sequences against `min_non_gap_fraction = 0.30` and
`max_missing_fraction = 0.30`, logging dropped terminals with
`Retained = FALSE` in `5_MAFFT_Cleaned/LOG_SEQ_FILTER_<marker>.csv`.
Because alignment width is dictated by longer ingroup amplicons, valid
outgroup accessions sequenced across a shorter nested primer pair can
fail fractional occupancy on length alone, as happens for *Portulaca*
*trnL-trnF* sequences needed to anchor deep calibrated nodes.

Three paired arguments protect rooting coverage without polluting the
supermatrix with fragmentary sequences across every locus. While
`rooting_pattern` triggers an explicit warning whenever an outgroup
terminal fails occupancy filtering, `protect_pattern` combined with
`protect_markers = "trnL_trnF"` restricts the occupancy exemption
strictly to outgroup sequences in *trnL-trnF*, preserving the
*Portulaca* rooting terminals without retaining short outgroup fragments
across the other twelve loci.

``` r

run_joint_realignment(
  input_dir = "4_Cleaned/cleaned_markers_joint",
  output_fasta_dir = "5_MAFFT_Cleaned",
  output_aln_dir = "5_MAFFT_Cleaned/aligned_markers",
  min_non_gap_fraction = 0.30,
  max_missing_fraction = 0.30,
  rooting_pattern = "^(Anacampseros|Grahamia|Talinopsis|Portulaca|Talinum|Talinella)_",
  protect_pattern = "^(Anacampseros|Grahamia|Talinopsis|Portulaca|Talinum|Talinella)_",
  protect_markers = "trnL_trnF"
)
```

### Module 6: construct the multilocus supermatrix

Module 6 concatenates the jointly realigned locus alignments into a
partitioned multilocus supermatrix for model selection and ML inference.
In the default 13-locus configuration, 11 partitions derive from the
plastome (*atpB-rbcL*, *matK*, *ndhF-rpl32*, *psbA-trnH*, *psbE-petL*,
*rbcL*, *rpL16*, *rpl32-trnL*, *trnL-trnF*, *trnQ-rps16* and
*trnS-trnG*) and two from the nuclear genome (ITS and *pepC-like*),
while `outgroup_pattern` invokes
[`report_marker_group_coverage()`](https://beeamerino.github.io/PhyloCactus/reference/report_marker_group_coverage.md)
to tabulate ingroup and family-by-family outgroup representation per
partition.

During concatenation,
[`run_concatenation_pipeline()`](https://beeamerino.github.io/PhyloCactus/reference/run_concatenation_pipeline.md)
matches terminal labels across alignments, fills unsampled
taxon-by-locus cells with gap characters (`-`), and writes the
supermatrix in FASTA (`.fasta`), PHYLIP (`.phy`) and NEXUS (`.nex`)
formats alongside partition definitions for `ModelTest-NG`, `RAxML-NG`
and `IQ-TREE`. It also exports
`TABLE_partition_informativeness_comparison.csv` and updates the final
retained-locus rows of
`4_Cleaned/tables/TABLE_dataset_species_summary.csv` in place to reflect
any terminals removed during Module 5 occupancy filtering.

We can omit named loci from a supermatrix via `exclude_markers` without
deleting their Module 5 alignments, while logging exclusions to
`logs_and_qc/TABLE_markers_excluded.csv` and warning if a requested name
matches no file. Below, `exclude_markers = "phyC"` leaves nuclear *phyC*
out of the 13-locus phylogenetic supermatrix (set
`exclude_markers = NULL` to retain all 14 screened loci), while *phyC*
remains active in the 15-locus molecular identification library of Stage
5 (Tutorial 5). The resulting partitioned supermatrix in
`6_Concatenated/` feeds directly into [Tutorial 2: Phylogenetic
inference and divergence time
estimation](https://beeamerino.github.io/PhyloCactus/articles/tutorial-2-cactus-phylogeny-inference.html).

``` r

run_concatenation_pipeline(
  input_dir = "5_MAFFT_Cleaned/aligned_markers",
  output_dir = "6_Concatenated",
  outgroup_pattern = c(
    Anacampserotaceae = "^(Anacampseros|Grahamia|Talinopsis)_",
    Portulacaceae     = "^Portulaca_",
    Talinaceae        = "^(Talinum|Talinella)_"
  ),
  exclude_markers = "phyC"   # NULL to retain all loci
)
```

## References

- Bennett *et al*., 2018. phylotaR: an automated pipeline for retrieving
  orthologous DNA sequences from GenBank in R. *Life*, 8(2), 20.
  <https://doi.org/10.3390/life8020020>
- Guerrero *et al*., 2019. Phylogenetic relationships and evolutionary
  trends in the cactus family. *Journal of Heredity*, 110(1), 4–21.
  <https://doi.org/10.1093/jhered/esy064>
- Hernández-Ledesma *et al*., 2015. A taxonomic backbone for the global
  synthesis of species diversity in the angiosperm order Caryophyllales.
  *Willdenowia*, 45(3), 281–383. <https://doi.org/10.3372/wi.45.45301>
- Jin & Nei, 1990. Limitations of the evolutionary parsimony method of
  phylogenetic analysis. *Molecular Biology and Evolution*, 7(1),
  82–102. <https://doi.org/10.1093/oxfordjournals.molbev.a040588>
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
- Nyffeler & Eggli, 2010. Disintegrating Portulacaceae: a new familial
  classification of the suborder Portulacineae (Caryophyllales) based on
  molecular and morphological data. *Taxon*, 59(1), 227–240.
  <https://doi.org/10.1002/tax.591021>
- Ramírez-Barahona *et al*., 2020. The delayed and geographically
  heterogeneous diversification of flowering plant families. *Nature
  Ecology & Evolution*, 4(9), 1232–1238.
  <https://doi.org/10.1038/s41559-020-1241-3>
- Wang *et al*., 2026. phylotaR: Automated Phylogenetic Sequence Cluster
  Identification from ‘GenBank’. *R package version 1.3.0*.
  <https://docs.ropensci.org/phylotaR/>
- Wright, 2024. Fast and flexible search for homologous biological
  sequences with DECIPHER v3. *The R Journal*, 16(2), 191–200.
  <https://doi.org/10.32614/RJ-2024-022>
- Zuntini *et al*., 2024. Phylogenomics and the rise of the angiosperms.
  *Nature*, 629(8013), 843–850.
  <https://doi.org/10.1038/s41586-024-07324-0>
