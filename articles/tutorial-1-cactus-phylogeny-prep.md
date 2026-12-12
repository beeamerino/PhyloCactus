# Tutorial 1: Data assembly and preparation

## Abstract

Multilocus datasets assembled from GenBank inherit the heterogeneity of
decades of deposition: inconsistent locus annotations, duplicated
accessions, records without vouchers, orthographic variants and
nomenclatural synonyms. Plant lineages that diversified recently and
rapidly, such as **Cactaceae** (Guerrero *et al*., 2019), add problems
of their own. Low plastid divergence leaves few informative sites per
locus. Incomplete lineage sorting (ILS) and reticulate evolution make
the histories of loci differ from each other and from the species tree,
a discordance that a concatenated analysis does not model. Errors of
orthology assessment have other sources: paralogous copies, and
homeologous copies left by hybridization or polyploidy, as in the
nuclear ribosomal ITS region.

This tutorial covers the first stage of the `PhyloCactus` workflow
(Modules 1 to 6): orthology-based sequence retrieval with `phylotaR`,
taxonomic curation against the Caryophyllales.org checklist (Korotkova
*et al*., 2021), alignment with `MAFFT`, masking with `DECIPHER`, a
saturation screen, and concatenation of the curated loci into a
partitioned supermatrix. The supermatrix and its partition scheme are
the input of Tutorial 2.

## Complete pipeline execution workflow

The code below runs Modules 1 to 6 in order.

### Setup: creating a clean workspace

Create a dedicated folder for the outputs of the tutorial.

``` r

# Create a dedicated tutorial folder on your Desktop (or any preferred location)
tutorial_dir <- "~/Desktop/PhyloCactus_Tutorial"
dir.create(tutorial_dir, showWarnings = FALSE)

# Set the tutorial folder as your working directory
setwd(tutorial_dir)

# You can also copy the complete tutorial R script to this folder for easy execution
file.copy(
  system.file("scripts", "tutorial-1-cactus-phylogeny-prep.R", package = "PhyloCactus"),
  file.path(tutorial_dir, "tutorial-1-cactus-phylogeny-prep.R")
)
```

### Module 1: mine orthologous sequence clusters and retrieve metadata

The first module retrieves orthologous sequence clusters identified by
`phylotaR`, which groups sequences by similarity and does not depend on
the gene annotations of GenBank records (Bennett *et al*., 2018; Wang
*et al*., 2026).

For the default workflow, the ingroup is defined as the family
**Cactaceae** (NCBI Taxonomy ID: **3593**). Outgroup sampling spans six
genera across three families of the suborder Portulacineae of
Caryophyllales (Nyffeler & Eggli, 2010): **Anacampserotaceae**, with
*Anacampseros* (NCBI Taxonomy ID: **107583**), *Talinopsis*
(**107598**), and *Grahamia* (**107617**); **Portulacaceae**, with
*Portulaca* (**3582**); and **Talinaceae**, with *Talinum* (**107600**)
and *Talinella* (**108056**).

**Talinaceae** are sampled to root the tree outside the ACP clade
(Anacampserotaceae, Cactaceae, Portulacaceae). In a matrix only with
Cactaceae, Anacampserotaceae and Portulacaceae and rooted on
Portulacaceae, the relationship of Cactaceae with Anacampserotaceae is
imposed by the rooting and not tested by the data. With Talinaceae
sampled, the root falls outside the three families, the crown of the ACP
clade is an internal node, and maximum-likelihood inference can compare
alternative topologies among the three families (Ramírez-Barahona *et
al*., 2020; Zuntini *et al*., 2024). *Amphipetalum* (**1835425**) is not
sampled because GenBank holds no nucleotide records for it.

In the reference run, 18 of the 28 outgroup terminals carry a single
locus. For example, of the 8 Talinaceae, 5 carry a single locus:
*Talinum afrum* `trnL-trnF` only, *T. lineare* and *T. polygaloides*
`matK` only, *T. paniculatum* and *Talinella microphylla* `ITS` only, so
that *T. afrum* and *T. paniculatum* share no site. The outgroup carries
data in five of the 13 partitions of the supermatrix (Anacampserotaceae
in `ITS`, `matK` and `rbcL`; Portulacaceae in `ITS`, `matK`,
`psbA-trnH`, `rbcL` and `trnL-trnF`; Talinaceae in `ITS`, `matK` and
`trnL-trnF`) and none in the other eight.

Taxonomic and molecular curation relies on reference files distributed
with the package in `inst/extdata` and read with
[`system.file()`](https://rdrr.io/r/base/system.file.html). Species
names are curated against a taxonomic backbone derived from the
Caryophyllales.org project, which lists the accepted species of
Cactaceae and of Anacampserotaceae (Hernández-Ledesma *et al*., 2015) in
one sheet each. Matching GenBank names against the accepted names of
this checklist keeps only names it accepts: outdated names, spelling
variants and synonyms are rejected, not resolved (Module 4).

The user requests the checklist from the Caryophyllales.org team
(<https://caryophyllales.org>), saves the Excel workbook locally and
sets its path in `~/.Renviron` as `PHYLOCACTUS_CHECKLIST`.
[`phylocactus_checklist()`](https://beeamerino.github.io/PhyloCactus/reference/phylocactus_checklist.md)
returns that path to every module that reads the checklist and stops
with this instruction when the variable is not set. The reference run
read the checklist of 2026-07-01, md5
`0ab7855cef6fe7db0e0105646d5fee08`. Caryophyllales.org updates the
checklist, so a copy obtained later can change the species counts;
[`phylocactus_checklist()`](https://beeamerino.github.io/PhyloCactus/reference/phylocactus_checklist.md)
warns when the md5 of the file read differs from that of the reference
run.

Locus selection is controlled by `target_genes.txt`, which lists the
markers targeted during retrieval. The default list contains loci
commonly used in Cactaceae phylogenetics and can be edited or replaced.
Gene names are standardized with `genes_map.csv`, a dictionary of
synonymous gene names found in GenBank, so that the same locus is
recognized under the different names used by independent studies. Both
files are separate from the package code, so the marker set can be
changed without changing the code.

The exclusion lists record curation decisions.
`manual_exclusions_ingroup.csv` and `manual_exclusions_outgroup.csv`
remove 102 accessions, keyed by locus and accession: 60 in 5 ingroup
loci and 42 in 13 outgroup loci. Of the 102, 25 are `ITS` sequences not
homologous to the cactus locus, 21 are `ITS` pseudogenes annotated in
GenBank, one is a chimeric `matK`, and 55 were removed by manual
conflict resolution (13 ingroup and all 42 outgroup). The
`apply_manual_exclusions` argument defaults to `TRUE` and is stated
explicitly in the call below so that the curation is visible. Setting it
to `FALSE` reproduces the uncurated cluster set and allows the effect of
the curation to be measured. The applied list is written to
`TABLE_MANUAL_EXCLUSIONS_*.csv` in the output directory, so every run
documents its own curation state.

The
[`assemble_ingroup_phylotar()`](https://beeamerino.github.io/PhyloCactus/reference/assemble_ingroup_phylotar.md)
function retrieves all orthologous sequence clusters associated with the
focal taxonomic ingroup from the `phylotaR` database. Cluster metadata
are parsed, taxonomic names are curated against the checklist, gene
names are standardized using `genes_map.csv`, and only loci matching the
predefined marker list in `target_genes.txt` are retained. The resulting
orthologous sequence clusters are exported as individual FASTA files
within the `1_phylotaR_out_ingroup` directory, together with an
occupancy table summarizing taxonomic representation, cluster
characteristics, and associated metadata.

The mining keeps records of 100 to 5000 bases, but a record over 2000
bases may not reach the alignment whole. Before one record per species
is kept over 2000 bases, it is cut to the extent that the records of
2000 bases or fewer of its marker cover. For example, a `matK` record
that carries the flanking `trnK` intron keeps only the region the other
`matK` records share. A long record that does not overlap that extent is
left out, and a marker with no record of 2000 bases or fewer gets no
FASTA file. Each long record, with what was done to it, is written to
`TABLE_LONG_RECORDS_CUT_INGROUP.csv`
(`TABLE_LONG_RECORDS_CUT_OUTGROUP.csv` for the outgroup). In the
reference run, 595 ingroup records were cut, and 51 outgroup records
were cut. One ingroup record and 15 outgroup records (12 of `matK-trnK`
and 3 of `pepC_like`) belong to clusters with no record of 2000 bases or
fewer, so those clusters get no FASTA file. The tables list them as
`no_shorter_records`.

The
[`assemble_outgroup_phylotar()`](https://beeamerino.github.io/PhyloCactus/reference/assemble_outgroup_phylotar.md)
function applies the same procedure to the outgroup taxa and retains
only the loci of the standardized marker set recovered for the ingroup.
The FASTA files and occupancy metadata are written to
`1_phylotaR_out_outgroup` and are the input of the next module.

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
  #
  outgroups = c("107598", "107617", "107583", "3582", "107600", "108056"),
  force_download = FALSE,
  mnsql = 100L,
  mxsql = 5000L,
  notify = FALSE
)

# Load the accepted species checklist
# Path of the local checklist, from PHYLOCACTUS_CHECKLIST in ~/.Renviron
checklist_path <- phylocactus_checklist()
if (file.exists(checklist_path)) {
  sheets <- readxl::excel_sheets(checklist_path)
  checklist_sheets <- sheets[!grepl("^facts", sheets, ignore.case = TRUE)]
  list_df <- lapply(checklist_sheets, function(sh) {
    readxl::read_excel(checklist_path, sheet = sh)
  })
  cactaceae_checklist <- dplyr::bind_rows(list_df)
  message(paste("Loaded", nrow(cactaceae_checklist), "taxa from the accepted checklist. \U0001f335"))
}
```

### Module 2: align sequences and mask low confidence regions

A multiple sequence alignment is the hypothesis of positional homology
on which all later analyses depend. Alignment errors propagate to branch
length estimation and nodal support and can lead to incorrect
topologies, so each alignment is checked before the loci are
concatenated.

The
[`run_alignment_pipeline()`](https://beeamerino.github.io/PhyloCactus/reference/run_alignment_pipeline.md)
function aligns the clusters produced in Module 1 with `MAFFT` (Katoh &
Standley, 2013) and masks poorly aligned regions, ambiguous positions,
long insertions or deletions and other segments of doubtful positional
homology with `DECIPHER` (Wright, 2024).

When masking is enabled, the pipeline then filters sequences and sites
by occupancy, removing sequences with excessive missing data and poorly
occupied columns. The `min_masked_alignment_length` argument sets an
absolute floor on the number of columns that must remain after masking:
because `min_non_gap_fraction` is evaluated relative to the post-masking
width, a locus reduced to a handful of columns would otherwise pass the
filter and be exported as a near-empty alignment.

`min_masked_alignment_length = 100L` sets the floor described above. It
detects alignments that masking has reduced to an uninformative remnant.
Raising the floor can only reject markers, and a rejected marker is
reported with a `decision_reason` naming the threshold.

`fix_strand = TRUE` puts every sequence of a marker on the same strand
before `MAFFT` sees it. GenBank stores each record on whichever strand
the submitter deposited, and `MAFFT` compares only the orientation it is
given: a reverse-complemented accession is aligned anyway, and the
resulting row carries no positional homology to the rest of the block.
Nothing in Module 2 detects this (Module 4 compares the ingroup and
outgroup pools). The row simply looks like a very divergent sequence, or
fails the occupancy filter of Module 5 and disappears without
explanation.

In the reference dataset, the `matK` accessions of *Portulaca oleracea*
and *P. pilosa* are deposited reversed, as are outgroup accessions of
`atpI-atpH` and `ndhA`, and so are 502 ingroup sequences, most of them
of `rpL16` (156), `rpl32-trnL` (150), `psbA-trnH` (126) and `psbE-petL`
(45). Uncorrected, these sequences align to nothing, lose occupancy and
are removed by the occupancy filter of Module 5, so no reversed sequence
remains visible in the curated output. Correcting the strand retains
them: of the ingroup sequences kept in the cleaned alignments, 120 of
690 in `rpL16`, 119 of 532 in `psbA-trnH`, 140 of 167 in `rpl32-trnL`
and 40 of 137 in `psbE-petL` were reverse-complemented.

Orientation is decided over the majority orientation of each marker
because no external reference is guaranteed to exist for a mined marker.
Every sequence is logged with its k-mer match in both directions in
`tables/LOG_STRAND_<marker>.csv`. A sequence matching the marker in
neither direction is left unchanged and reported separately: that is a
homology problem, which reversing the sequence would conceal.

The ingroup and the outgroup are aligned in separate runs, so each is
oriented within its own pool and a disagreement between the two pools is
not detected here. That comparison is made in Module 4, where the two
sets are joined, and `homology_check` reports it as
`reversed_relative_to_ingroup`.

`preserve_iupac = TRUE` retains the IUPAC ambiguity codes (`R`, `Y`,
`S`, `W`, `K`, `M`, `B`, `D`, `H`, `V`) instead of collapsing them to
`N`. `RAxML-NG` and `ModelTest-NG` treat an ambiguity code as a partial
constraint on the state: an `R` site restricts the state to A or G,
whereas an `N` does not restrict it. Collapsing the codes discards that
information and erases heterozygous signal in multicopy nuclear markers
such as `ITS`. Setting `preserve_iupac = FALSE` collapses them for
analyses that require alignments without ambiguity codes.

The amount of ambiguity is reported. The manifest gives
`mean_fraction_ambiguous_*` for each processing stage and
`n_sites_ambiguous_*` for the raw input and the final alignment,
alongside the gap and missing-data columns. The `raw_input` values are
computed before any cleaning, so they record what the source records
contain under either setting, and a locus with concentrated ambiguity
can be examined individually.

`min_non_gap_fraction`, `max_missing_fraction` and
`min_masked_alignment_length` are evaluated on the post-masking column
set, so none of them is applied at this stage when
`mask_alignment_regions = FALSE`. With masking deferred, occupancy
filtering takes place once, on the joint ingroup and outgroup alignment
of Module 5. The masking policy and the value of every threshold are
recorded in `2_MAFFT_*/logs/LOG_alignment_run_info.txt` and in each
`TABLE_marker_alignment_summary_<marker>.csv`. The same values control
caching: a marker is reused from a previous run only if all five
parameters match, so changing `mask_alignment_regions` in a populated
output directory forces reprocessing.

Masking is applied to the ingroup, where each locus is represented by
dozens to hundreds of sequences and
[`DECIPHER::MaskAlignment`](https://rdrr.io/pkg/DECIPHER/man/MaskAlignment.html)
has enough signal to behave reliably. It is disabled for the outgroup
(`mask_alignment_regions = FALSE`). With one to a few dozen divergent
accessions per locus (1 to 66 in the reference run), masking the
outgroup separately defines a column set that the ingroup does not share
and can reduce an outgroup alignment to a few base pairs. Those
fragments then fail the occupancy filter in the joint realignment of
Module 5 and are lost from the supermatrix, together with the characters
needed to root the tree. Masking is therefore deferred to Module 5,
where ingroup and outgroup are masked together against a single column
set.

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

### Module 3: evaluate phylogenetic signal and screen ingroup markers

Although orthologous loci can be accurately aligned, not all contribute
equally to phylogenetic inference. Differences in evolutionary rate,
substitution saturation, sequence completeness, and structural anomalies
may reduce the phylogenetic information contained within individual loci
or introduce systematic bias into concatenated analyses. Consequently,
each marker should be evaluated before inclusion in the final multilocus
dataset.

The
[`run_marker_screening()`](https://beeamerino.github.io/PhyloCactus/reference/run_marker_screening.md)
function performs an automated quality assessment of the ingroup
alignments generated in Module 2. During screening, substitution
saturation is evaluated first using regression-based statistics to
identify loci in which multiple substitutions may have eroded the
underlying phylogenetic signal. The function screens each locus with a
regression of uncorrected p-distance against a Gamma-corrected K80
distance (Kimura, 1980; Jin & Nei, 1990) with a gamma shape of 1
(`gamma_shape`), and rejects loci whose slope falls below the retention
threshold; the thresholds of 0.3 and 0.5 (0.3 to flag a locus, 0.5 to
keep it) were set with that shape. The function then removes, in each
locus, every sequence whose mean maximum-likelihood distance to the
other sequences of the locus
([`phangorn::dist.ml`](https://klausvigo.github.io/phangorn/reference/dist.hamming.html))
is above Q3 + 1.5 IQR of those means (`detect_outlier_sequences()`). In
the reference run it removed 290 sequences from the 14 loci retained
(`rbcL` 52, `psbA-trnH` 39, `trnS-trnG` 33, `ITS` 29, `trnQ-rps16` 29,
`rpL16` 27, and 81 in the other eight), under 250 species of 66 genera,
most in *Echinocereus* (35), *Gymnocalycium* (21), *Mammillaria* (20),
*Epithelantha* (15) and *Opuntia* (15). The removed sequences are listed
in `3_Saturation/SUPP_TABLE_marker_screening_summary.csv` (column
`removed`).

Loci and sequences that fail the thresholds are excluded from the
following modules. The function writes the retained markers and a
diagnostic table with the saturation statistics, sequence length
distributions, outliers and filtering decision for each locus. The
retained markers are combined with the corresponding outgroup sequences
in Module 4.

``` r

# Sub-select markers with stable saturation regression slopes (slope > 0.5)
screening_summary <- run_marker_screening(
  fasta_folder = "2_MAFFT_Cactaceae/alignments",
  out_base = "3_Saturation",
  min_cols_to_evaluate = 50,
  min_aln_len_to_retain = 200,
  min_nseq_to_retain = 100,
  # Reporting only, and only for the loci that have an outgroup counterpart. Which outgroup
  # markers have none is Module 4's business, not this module's.
  # The summary table gains n_outgroup and n_total so a rejected locus can be
  # seen to carry outgroup data. No retention decision here depends on the outgroup.
  outgroup_folder = "2_MAFFT_Outgroup/alignments",
  saturation_keep_cutoff = 0.5
)
```

### Module 4: integrate and decouple ingroup and outgroup markers

The previous modules retrieve, align and evaluate ingroup and outgroup
sequences separately. Before concatenation, the two datasets are curated
against the checklist, so synonyms, infraspecific names and spelling
variants are rejected, not resolved.

In the reference run, the module rejected 329 of the 1529 GenBank names
of the ingroup, which carry 962 of its 5527 records: 291 binomials (879
records), 26 infraspecific names (23 of them of accepted species), 9
hybrid names, 2 binomials with a hyphenated epithet and one invalid
name. Among the 291 binomials, 36 belong to 16 genera the checklist does
not accept, led by *Loxanthocereus* (13), and nine read as spelling or
gender variants of accepted epithets (for example *Ariocarpus
agavioides* for *A. agavoides*). The rejected names are listed in
`4_Cleaned/tables/TABLE_raw_with_acceptance.csv` (`record_status` =
`rejected_ingroup`).

So that outgroup divergence does not inflate the informativeness metrics
of the ingroup (parsimony informative sites, alignment length),
[`integrate_and_clean_markers()`](https://beeamerino.github.io/PhyloCactus/reference/integrate_and_clean_markers.md)
writes its outputs to separate subdirectories:

1.  `4_Cleaned/cleaned_markers_ingroup`: Contains curated sequences
    exclusively for accepted **Cactaceae** species, preserved for
    single-locus analyses.
2.  `4_Cleaned/cleaned_markers_outgroup`: Contains corresponding
    outgroup sequences (*Portulaca*, *Anacampseros*, *Talinopsis*,
    *Grahamia*, *Talinum*, *Talinella*).
3.  `4_Cleaned/cleaned_markers_joint`: Contains the integrated ingroup
    and outgroup sequences prepared for joint realignment in Module 5.
4.  `4_Cleaned/tables`: Contains the complete taxonomic synthesis and
    curation table suite:
    - `TABLE_taxonomic_backbone_molecular_matrix.csv`: Master taxonomic
      matrix anchored to all accepted species in the checklist. Has
      GenBank accession columns (`sid_<marker>`), Caryophyllales.org
      UUIDs, and standardized placeholder columns for phylogenetic
      inclusion (`retained_in_phylogeny`) and conservation status
      (`iucn_redlist_category`).
    - `TABLE_dataset_species_summary.csv`: Global dataset-level
      synthesis reporting total species in the checklist, raw GenBank
      species recovered, accepted vs. rejected species counts, outgroups
      retained, total unique taxa in the joint dataset, and overall
      checklist recovery percentage, plus the number of standardized
      loci mined per taxonomic group (**Cactaceae**,
      **Anacampserotaceae**, **Portulacaceae**, **Talinaceae**) at Stage
      1.
    - `TABLE_species_curation_status.csv`: Taxon-level master registry
      detailing acceptance status, source classification
      (`accepted_ingroup`, `rejected_ingroup`, `accepted_outgroup`), and
      retained multi-marker occupancy for every species retrieved.
    - `TABLE_marker_metrics_ingroup.csv`,
      `TABLE_marker_metrics_outgroup.csv`,
      `TABLE_marker_metrics_joint.csv`: Decoupled molecular alignment
      metrics (length, gaps, GC content, variable sites, parsimony
      informative sites) calculated independently for the accepted
      ingroup, outgroups, and joint datasets.
    - `TABLE_marker_summary.csv`: Per-marker comparative summary
      calculating the parsimony informative site inflation ratio
      (`pis_inflation_ratio = pis_joint / pis_ingroup`) and taxon
      retention percentages.
    - `TABLE_species_marker_sid_matrix.csv`,
      `TABLE_sequence_registry_with_acceptance.csv`,
      `TABLE_duplicate_resolution_species_marker.csv`: Full
      sequence-level traceability and deduplication audit registries.
5.  `4_Cleaned/logs`: Contains the integration and curation log
    (`LOG_clean_integration_summary.txt`).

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
  # Alignment-free homology check, ingroup against outgroup, per marker.
  homology_check = TRUE
)
```

`trnT-psbD` shows why a locus is not readmitted on coverage alone. Its
outgroup sample is large (53 sequences, of 52 *Portulaca* species and
one *Talinopsis*, against 57 ingroup sequences), but the two sets are
not the same region: 0.062 of the outgroup 20-mers occur in the unmasked
ingroup sequences, all of them on the opposite strand and none on the
same one, against 0.27 to 0.58 for `trnL_trnF`, `matK` and `rbcL`. Since
`trnT-psbD` fails Module 3, `homology_check` does not report it; the
value is the same measure applied to the alignments of Module 2,
`PhyloCactus:::.marker_homology_share("2_MAFFT_Cactaceae/alignments/ALN_clean_input_trnT-psbD.fasta", "2_MAFFT_Outgroup/alignments/ALN_masked_final_trnT-psbD.fasta")`,
and it is 0.043 on the masked ingroup alignment. The median length is
666 bp in the ingroup and 1347 bp in the outgroup.

`homology_check` detects this case, which neither counts nor a coverage
table can show. For each marker present on both sides, it measures the
fraction of outgroup k-mers that occur in the ingroup sequences of the
same name, writes `4_Cleaned/tables/TABLE_marker_homology_check.csv`,
and warns for the markers below both thresholds. The measure is
alignment-free, so a low value cannot be corrected by a better
alignment: it separates sequences that are difficult to align from
sequences of different regions. It does not block, because a low value
on a fast-evolving locus calls for inspection and is reported, not used
to exclude.

### Module 5: joint realignment of curated markers

Ingroup and outgroup markers were aligned separately in Module 2, and
concatenating separate alignments can shift indel boundaries at the
junction between divergent lineages and bias branch lengths.

The
[`run_joint_realignment()`](https://beeamerino.github.io/PhyloCactus/reference/run_joint_realignment.md)
function executes multiple sequence alignment using `MAFFT` on the joint
marker FASTA files, followed by alignment quality masking with
`DECIPHER`. This sets the hypothesis of positional homology for the
complete taxonomic sampling before supermatrix assembly, and it is the
single point at which masking is applied to the outgroup.

This module also applies a per-sequence occupancy filter
(`min_non_gap_fraction`, `max_missing_fraction`). Sequences that arrive
as short fragments fail the filter and disappear from the supermatrix;
the affected terminals are recorded in
`5_MAFFT_Cleaned/LOG_SEQ_FILTER_<marker>.csv` with `Retained = FALSE`.

The threshold is a fraction of the alignment width, which is set by the
longest sequences of the ingroup. An outgroup accession that covers a
shorter amplicon of the same region therefore fails on length alone. In
the reference dataset this affects the *Portulaca* sequences of
`trnL_trnF`. Losing them removes most of the terminals on the branch
that holds the outgroup, and with them the information that dates the
deepest calibrated nodes.

Three arguments address this. `rooting_pattern` exempts nothing but
names, in a warning, any rooting terminal removed by the filter, so the
loss is reported where it occurs. `protect_pattern` retains matching
terminals regardless of occupancy. `protect_markers` restricts that
exemption to the named marker: an exemption applied to the whole matrix
retains every short fragment of every protected terminal in every locus,
which raises the gap fraction of the supermatrix and destabilizes those
terminals during inference. Restricting it to the loci that lose rooting
terminals keeps them without that cost.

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

The curated and realigned loci are concatenated into a multilocus
supermatrix for partitioned maximum-likelihood inference.

The tree inferred from it is a total-evidence estimate dominated by the
plastid partitions: 11 of its 13 partitions are plastid, and the two
nuclear ones are `ITS` and `pepC_like`. Passing `outgroup_pattern` runs
[`report_marker_group_coverage()`](https://beeamerino.github.io/PhyloCactus/reference/report_marker_group_coverage.md)
on the loci that enter the matrix. It counts the ingroup and outgroup
terminals carrying sequence in each locus and warns when either side is
empty.

The
[`run_concatenation_pipeline()`](https://beeamerino.github.io/PhyloCactus/reference/run_concatenation_pipeline.md)
function combines the aligned markers, matches taxa across loci, inserts
missing data characters (`-`) where accessions are absent, and
calculates the exact nucleotide coordinates defining every gene
partition. The module generates concatenated alignments in FASTA
(`.fasta`), PHYLIP (`.phy`), and NEXUS (`.nex`) formats, exports
partition schemes formatted for `RAxML-NG` and `IQ-TREE`, and writes
`TABLE_partition_informativeness_comparison.csv` comparing ingroup
versus joint parsimony informative sites across all partitions. It also
updates the “Final loci retained” rows of
`4_Cleaned/tables/TABLE_dataset_species_summary.csv` (written
provisionally by Module 4) in place, replacing them with the true
post-realignment counts now that Module 5’s joint realignment may have
dropped individual taxa from a locus.

`exclude_markers` names the loci left out of this supermatrix. The
excluded names are written to the run log and to
`logs_and_qc/TABLE_markers_excluded.csv`, and a name matching no
alignment raises a warning, so a misspelled name cannot leave a locus in
the matrix unnoticed.

Set `exclude_markers = NULL` to build the full matrix. `phyC` is
excluded below. Its cleaned alignment holds 25 outgroup terminals (16
Anacampserotaceae, 8 Portulacaceae and one Talinaceae) against 167
ingroup terminals (counted in
`5_MAFFT_Cleaned/aligned_markers/phyC.fasta`), but only 0.196 of the
outgroup 20-mers occur in the ingroup sequences
(`TABLE_marker_homology_check.csv`, verdict “low”; 0.27 to 0.58 for
`trnL_trnF`, `matK` and `rbcL`), so it is not established that its
outgroup sequences are the same region as its ingroup sequences. The
exclusion is a property of this matrix; `phyC` remains the more
discriminating of the two nuclear markers for molecular identification
(Module 14).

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

## Conclusion

Stage 1 ends with the curated markers, the partitioned supermatrix and
its partition scheme, and the tables documenting each curation step.

Tutorial 2 infers the maximum-likelihood phylogeny with `RAxML-NG`,
estimates branch support, and dates the tree by penalized likelihood
with `treePL`.

[Continue to Tutorial 2: Phylogenetic inference and divergence time
estimation](https://beeamerino.github.io/PhyloCactus/articles/tutorial-2-cactus-phylogeny-inference.html)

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
