# Tutorial 2: Phylogenetic inference and divergence time estimation

## Abstract

Taxon sampling and sequence availability are irregular across a
supermatrix assembled from public sequences. The maximum-likelihood
search is therefore run under a topological constraint built from
`cactus_constraints.csv`, which assigns the sampled species to 21
groups. The constraint takes the relationships among the major lineages
of **Cactaceae** from published trees and summaries, some of which
published analyses contest (Module 8 lists them), and leaves the
relationships within the groups to be estimated from the data.

No fossil of Cactaceae can be placed on a node with confidence. The
fossil pollen of Ramírez-Arriaga *et al*. (2026), from 15.6 Ma
evaporites of the Tehuacán Formation, is compared with *Cephalocereus*
and *Mammillaria*, an affinity and not an assignment to a clade, and the
same paper cites *Eopuntia douglassii*, an Eocene macrofossil of the
Green River Formation compared with *Opuntia*. Divergence times are
therefore estimated with one secondary calibration, a fixed age on the
crown of the clade of Anacampserotaceae, Cactaceae and Portulacaceae
taken from a published chronogram (`calibrations_bounds.csv`; three
calibration schemes, the main one from the young tree of Zuntini *et
al*., 2024). The resulting chronogram is conditional on that age and on
the models selected here.

This tutorial covers the second stage of the `PhyloCactus` workflow
(Modules 7 to 10): substitution model selection per partition,
constrained maximum-likelihood inference, bootstrap support, and
divergence time estimation by penalized likelihood, starting from the
supermatrix assembled in [Tutorial
1](https://beeamerino.github.io/PhyloCactus/articles/tutorial-1-cactus-phylogeny-prep.html).

## Complete pipeline execution workflow

### Setup: creating a clean workspace

The external software `ModelTest-NG`, `RAxML-NG` and `treePL` must be
installed and available on the system `PATH` before Module 7.

*On macOS and Linux, several of them can be installed with Homebrew
(`brew install raxml-ng`). If R reports “command not found”, pass the
absolute path of the executable in the corresponding argument (for
example, `raxml_path = "/usr/local/bin/raxml-ng"`).*

The complete script of this tutorial can be copied to the working
directory:

``` r

tutorial_dir <- "~/Desktop/PhyloCactus_Tutorial"
setwd(tutorial_dir)

# Copy the entire tutorial script for easy execution
file.copy(
  system.file("scripts", "tutorial-2-cactus-phylogeny-inference.R", package = "PhyloCactus"),
  file.path(tutorial_dir, "tutorial-2-cactus-phylogeny-inference.R")
)
```

### Module 7: preprocess and substitution models

Loci differ in substitution pattern, base composition and rate, and a
single model applied to the whole matrix can describe them poorly and
bias likelihood-based inference. Each partition of the supermatrix is
therefore assigned its own substitution model.

The
[`preprocess_partitions()`](https://beeamerino.github.io/PhyloCactus/reference/preprocess_partitions.md)
function reads the supermatrix and partition file produced in Module 6,
checks their compatibility with the `RAxML-NG` parser, and writes the
input files for model selection and maximum-likelihood inference.

The modules of this tutorial run for hours, and a complete analysis
spans several R sessions, so each module has to run on its own. Passing
results between modules in variables fails after a restart, and typing
the file names at each call site lets them drift out of step with the
run prefix.

The
[`resolve_run_paths()`](https://beeamerino.github.io/PhyloCactus/reference/resolve_run_paths.md)
function reconstructs the path of every file of the run from the output
directory, the run prefix and the supermatrix location, and each module
below starts by calling it. Two entries depend on what happened in the
run: `analysed_phy` points to the reduced matrix when `RAxML-NG`
collapsed identical terminals and to the supermatrix otherwise, and
`best_tree` points to `ml_search/` when the maximum-likelihood search
ran on a cluster and to the run root when it ran locally. The `require`
argument names the entries a module needs, so that a missing input
raises an error naming the module that produces it.

The
[`run_modeltest_ng()`](https://beeamerino.github.io/PhyloCactus/reference/run_modeltest_ng.md)
function selects a substitution model for each partition with
`ModelTest-NG` (Darriba *et al*., 2020; Flouri *et al*., 2015) under the
corrected Akaike information criterion (AICc; Akaike, 1974; Hurvich &
Tsai, 1989). The selected scheme is the model used in the
maximum-likelihood search.

``` r

library(PhyloCactus)

# --- SETUP: run this block first, in every session -----------------------------------------
output_dir <- "7_Phylogenetics"
dir.create(output_dir, showWarnings = FALSE)

# Get model test path. Note: Configure these in your .Renviron file
modeltest_path <- Sys.getenv("PATH_MODELTEST_NG", "modeltest-ng")
raxml_path     <- Sys.getenv("PATH_RAXML_NG", "raxml-ng")
treepl_path    <- Sys.getenv("PATH_TREEPL", "treePL")

# Email notification for the long steps that run on this machine. Module 10 dates the tree and its
# bootstrap replicates locally, for hours, with no scheduler to mail on its behalf. Declared here,
# once, so the whole script is switched from one line.
#
# FALSE sends nothing and needs no configuration. TRUE needs two things, both outside this
# repository: MY_EMAIL in your .Renviron, and a blastula credentials file created once with
# blastula::create_smtp_creds_file() (use an application password if the account is Gmail). The
# package reads MY_EMAIL as the default recipient and passes the path of the credentials file to
# blastula without reading it. A notification that cannot be sent is
# reported and ignored, so it never fails a run. See ?send_run_notification.
notify_email <- FALSE

# Every file of the run carries this prefix, so the run is renamed by changing one value.
run_prefix <- "cactus"

# Where Module 6 left the concatenated supermatrix.
supermatrix_file <- "6_Concatenated/concatenated_alignments/ALIGNMENT_supermatrix.phy"
partition_file   <- "6_Concatenated/concatenated_alignments/PARTITION_raxml_style.txt"

# Rooting terminals, declared once and reused by every step that needs them. The whole Talinaceae
# sample is used, not one terminal of it; see the note below for why. Taxon names are read from the
# first field of each PHYLIP record. Adapt `pattern` to the outgroup lineage sampled in your dataset.
supermatrix_taxa <- sub("\\s.*$", "", readLines(supermatrix_file)[-1])
rooting_outgroup <- resolve_rooting_outgroup(supermatrix_taxa[nzchar(supermatrix_taxa)],
                                             pattern = "^(Talinum|Talinella)_")
cat("Rooting on", length(rooting_outgroup), "terminals:",
    paste(rooting_outgroup, collapse = ", "), "\n")
# --- end of SETUP --------------------------------------------------------------------------

# model_handling = "force_dna" writes the datatype token DNA into the model field. RAxML-NG
# expands a bare DNA token into its own default (GTR+FC+G4m+B) and writes that expansion into the
# reduced partition file; handing that to ModelTest-NG would both pre-empt the model selection and
# crash its partition parser.
preprocess_partitions(
  phy_matrix = supermatrix_file,
  part_file = partition_file,
  raxml_path = raxml_path,
  output_dir = output_dir,
  prefix = run_prefix,
  force_check = FALSE,
  model_handling = "force_dna"
)

# Resolve every path of the run from the naming convention. RAxML-NG --check collapses terminals
# whose concatenated sequences are identical and writes a reduced matrix; those terminals are
# absent from the tree, so `paths$analysed_phy` points at the reduced matrix when one was written
# and at the supermatrix when it was not.
paths <- resolve_run_paths(output_dir, run_prefix, supermatrix_file)
print(paths)

dup_groups_file <- "6_Concatenated/logs_and_qc/SUPP_TABLE_identical_sequence_groups.csv"
if (file.exists(dup_groups_file)) {
  dup_groups <- utils::read.csv(dup_groups_file)
  cat("Identical-sequence groups exported by Module 6:", length(unique(dup_groups$group)),
      "covering", nrow(dup_groups), "terminals;",
      nrow(dup_groups) - length(unique(dup_groups$group)), "will be collapsed.\n")
}
if (isTRUE(paths$was_reduced)) {
  cat("Reduced matrix header (taxa sites):", readLines(paths$analysed_phy, n = 1), "\n")
} else {
  cat("No reduced matrix written: RAxML-NG kept every terminal of the supermatrix.\n")
}

# Run `ModelTest-NG` to select substitution models for each partition.
# ModelTest-NG resolves its output prefix relative to the working directory, so the call is made
# from inside output_dir. resolve_run_paths() already returns absolute paths, which matters because
# when RAxML-NG applied no reduction the analysed matrix still lives in 6_Concatenated.
setwd(output_dir)
run_modeltest_ng(
  modeltest_exec_path = modeltest_path,
  aln_file = paths$analysed_phy,
  part_file = paths$validated_part,
  prefix = paste0(run_prefix, "_modeltest"),
  threads = 8
)
setwd("..")
```

### Module 8: constraint trees and maximum likelihood search

The maximum-likelihood tree is the topology that maximizes the
likelihood of the alignment under the selected models and the
topological constraint. Taxon sampling is incomplete and irregular, so
relationships among major lineages taken from published phylogenies
restrict the search to the rest of tree space.

The
[`build_constraint_scaffold()`](https://beeamerino.github.io/PhyloCactus/reference/build_constraint_scaffold.md)
function builds the constraint tree from `cactus_constraints.csv`, which
assigns each sampled species to one of 21 groups.

The constraint tree written by
[`build_constraint_scaffold()`](https://beeamerino.github.io/PhyloCactus/reference/build_constraint_scaffold.md)
fixes four kinds of relationship. The first is the monophyly of the
groups whose terminals the scaffold collapses into one polytomy each: 14
in Cactaceae (*Leuenbergeria*, *Pereskia*, Cylindropuntieae,
Tephrocacteae, Opuntieae, *Maihuenia*, Cacteae, *Frailea*,
*Calymmanthium*, *Copiapoa*, core Cactoideae I, Rhipsalideae,
Notocacteae and BCT) and five genera of the outgroup (*Portulaca*,
*Grahamia*, *Anacampseros*, *Talinum* and *Talinella*); *Blossfeldia*
and *Talinopsis* are single terminals and add no bipartition. The second
is the backbone of Cactaceae: the monophyly of the family, the order
*Leuenbergeria*, *Pereskia*, Opuntioideae, *Maihuenia*, Cactoideae, in
which each lineage is sister to all those after it, and *Blossfeldia* as
sister to the rest of Cactoideae. The third is the arrangement within
the two large subfamilies, (Cylindropuntieae, (Tephrocacteae,
Opuntieae)) in Opuntioideae and, in Cactoideae without *Blossfeldia*,
Cacteae sister to core Cactoideae, core Cactoideae I sister to core
Cactoideae II, and (Rhipsalideae, (Notocacteae, BCT)) within core
Cactoideae II. The fourth is the outgroup families: the monophyly of
Anacampserotaceae with the order (*Talinopsis*, (*Grahamia*,
*Anacampseros*)), and the monophyly of Talinaceae (*Talinum* and
*Talinella*), the bipartition that separates Talinaceae from the clade
of Anacampserotaceae, Cactaceae and Portulacaceae (ACP). In the
reference run these are 34 bipartitions, 19 of groups, 6 of the
backbone, 6 within subfamilies and 3 of the outgroup families (26 in
Cactaceae and 8 in the outgroup).

The data decide the other 1171 of the 1205 internal bipartitions of the
reference maximum-likelihood tree: the relationships among
Anacampserotaceae, Cactaceae and Portulacaceae, which the scaffold
leaves as a trichotomy; the base of core Cactoideae, a polytomy of
*Frailea*, *Calymmanthium*, *Copiapoa* and core Cactoideae I plus II;
and every relationship within the collapsed groups. The topology is
written in the code of the function (`R/inference.R`, step 7 of
[`build_constraint_scaffold()`](https://beeamerino.github.io/PhyloCactus/reference/build_constraint_scaffold.md)),
and `cactus_constraints.csv` only assigns each species to one of 21
groups in its `Clade` column. The relationships among groups follow
published phylogenies, principally Hernández-Hernández *et al*. (2014),
Guerrero *et al*. (2019), Zuntini *et al*. (2024) and de Vos *et al*.
(2025). Published analyses contest two of them: the relationships among
the three tribes of Opuntioideae, where the constraint follows
transcriptome trees and plastome trees place Opuntieae sister to the
other two tribes (Majure *et al*., 2019, 2023), and the internal
arrangement of core Cactoideae II (Rhipsalideae sister to Notocacteae
plus BCT), which conflicts with Amaral *et al*. (2022) and with Zuntini
*et al*. (2024).

In the reference run, the constrained tree differs slightly from the
reference trees in Stage 4 at shared terminals. Of the eleven
constrained bipartitions absent from Zuntini *et al*. (2024) and de Vos
*et al*. (2025), only two conflict with supported relationships above
the level of single terminals: the monophyly of *Pereskia* and of
*Copiapoa* (two terminals each in the tree of Zuntini *et al*., 2024).
No conflict at the level of a tribe remains when *Haageocereus
fascicularis* and *Neoraimondia arequipensis*, which Zuntini *et al*.
(2024) places differently, are excluded.

Zuntini *et al*. (2024) also relies on a constrained backbone, with at
most five samples per family. The first split in Cactaceae is unresolved
in its quartet frequencies (0.346, 0.324, 0.330), so its deep
relationships do not provide an independent test. The constrained
placement of Rhipsalideae as sister to Notocacteae + BCT (core
Cactoideae II, following Guerrero *et al*., 2019) conflicts with Amaral
*et al*. (2022) (ultrafast bootstrap 87, below the threshold of 95
recommended for `IQ-TREE`; Minh *et al*., 2013; Hoang *et al*., 2018)
and with Zuntini *et al*. (2024), whose tree has no node joining
Rhipsalideae with Notocacteae + BCT and places Rhipsalideae with
*Frailea* (local posterior probability 0.58) and that clade with
*Calymmanthium* and core Cactoideae I (0.93). Amaral *et al*. (2022)
also differs in supported tribe relationships within Opuntioideae and in
the placement of *Copiapoa* and *Calymmanthium*. Core Cactoideae II was
then checked on this matrix by repeating the maximum-likelihood search
with that bipartition removed from the constraint and everything else
unchanged: the relaxed search recovered core Cactoideae II, with
Rhipsalideae (56 terminals) sister to BCT (250) plus Notocacteae (64).

The
[`calculate_ml_tree()`](https://beeamerino.github.io/PhyloCactus/reference/calculate_ml_tree.md)
function runs the constrained search in `RAxML-NG` (Kozlov *et al*.,
2019) with the partition models selected in Module 7. The search runs on
a local workstation with
[`calculate_ml_tree()`](https://beeamerino.github.io/PhyloCactus/reference/calculate_ml_tree.md),
or on a cluster with
[`generate_ml_search_script()`](https://beeamerino.github.io/PhyloCactus/reference/generate_ml_search_script.md),
which writes a SLURM batch script for the same constrained search. The
`run_local_ml` flag below selects between them, as `run_local_bs` does
for the bootstrap replicates of Module 9. The search is a single job:
`RAxML-NG` distributes the starting trees among workers within the job
and writes one best tree.

The wall-clock time of this stage depends mainly on `n_workers`.
`RAxML-NG` gives each worker `threads / workers` threads and one
starting tree at a time, so the search takes
`ceiling(n_init_trees / workers)` rounds: 50 starting trees take 50
rounds on one worker and two rounds on 25 workers. On an AMD EPYC 9754
node with 25 workers and 75 threads (3 per worker), 50 starting trees
took 4468 s (about 75 minutes), corresponding to an average of 89.4 s
per tree.

With `n_workers = NULL` the worker count is chosen as a divisor of the
number of starting trees, so that no worker is idle in the last round;
16 workers on 50 trees run four rounds with two workers busy in the last
one, and finish no sooner than 25 workers on two full rounds. Each
worker should keep several hundred site patterns per thread, below which
parallel efficiency within a worker saturates. `min_threads_per_worker`
sets that floor; on unfamiliar hardware it can be checked with a short
trial search (`n_init_trees = "rand{2}"`).

The
[`calculate_rf_distances()`](https://beeamerino.github.io/PhyloCactus/reference/calculate_rf_distances.md)
function computes Robinson-Foulds distances (Robinson & Foulds, 1981)
among the trees of independent searches, as a measure of their
convergence.

In the reference run the 50 searches ended in 50 distinct topologies
(mean relative RF 0.2246; log-likelihoods from -132207.2 to -132294.1;
`cactus_RF.raxml.log` and `cactus_search.raxml.log`), and the best of
them is the maximum-likelihood tree. The constrained bipartitions do not
vary among searches, and of the 1171 free bipartitions of the best tree,
the share found in all 50 searches is 487 of 911 among those with 2 to
10 terminals on their smaller side, 67 of 210 with 11 to 50, 4 of 39
with 51 to 200 and 4 of 11 with more than 200 (the least frequent of
these in 4 of the 50 searches).

The root is placed after the search. Under time-reversible substitution
models the likelihood of a topology is the same for all its rootings
(Felsenstein, 1981), so the data carry no information on the position of
the root, and constraint trees, like the search, are unrooted. The
`--outgroup` option of `RAxML-NG` only orders the output. The root is
placed by
[`automate_treePL()`](https://beeamerino.github.io/PhyloCactus/reference/automate_treePL.md)
through
[`root_on_clade()`](https://beeamerino.github.io/PhyloCactus/reference/root_on_clade.md),
and its position determines which groups are monophyletic, which nodes
exist and where each calibration falls, because `treePL` addresses nodes
by the MRCA of the terminals declared for them.

The root is placed on the whole outgroup clade. Rooting on a single
terminal places the root inside the clade: the other terminals of that
lineage fall on the ingroup side, the lineage becomes paraphyletic, and
its crown node collapses onto the root, so a calibration addressed by
the MRCA of that lineage falls on the root.
[`resolve_rooting_outgroup()`](https://beeamerino.github.io/PhyloCactus/reference/resolve_rooting_outgroup.md)
returns the full set, and
[`root_on_clade()`](https://beeamerino.github.io/PhyloCactus/reference/root_on_clade.md)
places the root on its stem edge and stops with an error when the
terminals are not a clade of the unrooted topology.
[`ape::root()`](https://rdrr.io/pkg/ape/man/root.html) is not used
directly because `RAxML-NG` writes the tree as an unrooted trifurcation,
and when the rooting terminals fall on more than one of its basal
branches, as in the reference dataset,
[`ape::root()`](https://rdrr.io/pkg/ape/man/root.html) does not
recognize them as a clade.

In the reference dataset the rooting set comprises the 8 sampled
terminals of Talinaceae (*Talinum* and *Talinella*); their occupancy is
reported in
`6_Concatenated/final_tables/TABLE_final_species_alignment_summary.csv`.
Rooting on Talinaceae places the root on the stem of the ACP clade
(Anacampserotaceae, Cactaceae, Portulacaceae). Rooting on Portulacaceae,
without a fourth lineage, would impose a sister relationship between
Cactaceae and Anacampserotaceae.

With this rooting the crown of the ACP clade is an internal node, and
the likelihood can choose among the three resolutions of the three
families (Arakaki *et al*., 2011; Ramírez-Barahona *et al*., 2020;
Zuntini *et al*., 2024). Relationships among these families are in
conflict across published analyses, and the resolution in the tree is an
estimate from this supermatrix. The outgroup is sampled as GenBank holds
it: 18 of its 28 terminals carry one locus, and it has data in five of
the 13 partitions (Tutorial 1). Module 8 constrains each of the four
families to be monophyletic, and in the unrooted tree the bipartition of
Talinaceae is that of the ACP clade, so the only relationship among the
families that the data decide is the grouping of Anacampserotaceae with
Portulacaceae (FBP 81, not constrained).

``` r

# Module 8 needs the outputs of Module 7. Asking for them by name turns a missing input into an
# error that says which module has not run yet, instead of a missing object after a restart.
paths <- resolve_run_paths(output_dir, run_prefix, supermatrix_file,
                           require = c("analysed_phy", "best_models"))

# Assembles taxonomic classifications into a constraint scaffold
build_constraint_scaffold(
  alignment_path = paths$analysed_phy,
  constraints_csv_path = system.file("extdata", "cactus_constraints.csv", package = "PhyloCactus"),
  output_dir = output_dir,
  prefix = run_prefix
)

# Execute the constrained maximum-likelihood search with `RAxML-NG`, either on this machine or as a
# SLURM job on an HPC allocation. Set run_local_ml to TRUE to search now, or FALSE to write a batch
# script to submit on the cluster.
run_local_ml <- FALSE

# Starting trees, declared once so that the local run and the cluster script search the same space.
ml_start_trees <- "rand{25},pars{25}"

if (run_local_ml) {
  # n_workers = NULL derives the worker count from threads and the starting tree count. Leaving it
  # at 1 puts every starting tree in its own sequential round, which is the single largest avoidable
  # cost in this stage.
  calculate_ml_tree(
    raxml_bin_path = raxml_path,
    aln_file = paths$analysed_phy,
    part_file = paths$best_models,
    constraint_file = paths$constraint_tree,
    outgroup = rooting_outgroup,
    n_init_trees = ml_start_trees,
    seed = 1111,
    n_workers = NULL,
    min_threads_per_worker = 4L,
    threads = 8,
    output_dir = output_dir,
    prefix = paste0(run_prefix, "_search")
  )
} else {
  ml_script <- generate_ml_search_script(
    alignment_file = paths$analysed_phy,
    partition_file = paths$best_models,
    constraint_file = paths$constraint_tree,
    outgroup = rooting_outgroup,
    n_init_trees = ml_start_trees,
    seed = 1111,
    # --- SLURM & HPC Resource Configuration ---
    cluster_job_name = "cactus_ml",
    cluster_partition = "main",                        # Partition name (e.g., "main", "standard", "general")
    cluster_nodes = 1L,                               # Number of compute nodes requested
    threads = 75,                                     # CPU cores requested (--cpus-per-task)
    cluster_mem = "24G",                              # RAM memory allocation (--mem; 15.5 GB used, 1208 terminals)
    cluster_time = "02:00:00",                        # Walltime limit (--time HH:MM:SS; 1 h 15 min used, 1208 terminals)
    cluster_mail_user = Sys.getenv("MY_EMAIL", ""),   # Notification email address (reads MY_EMAIL from .Renviron)
    load_module = c("gcc/14.2.0-nlhpc", "openmpi/5.0.3-o", "raxml-ng/1.1.0-mpi-zen4-n"), # Cluster environment modules; on Leftraru this module runs RAxML-NG 1.2.2-master, as its logs report
    raxml_exec = "raxml-ng-mpi",                      # Executable binary in $PATH
    # --- Search Tuning ---
    workers = NULL,
    min_threads_per_worker = 3L,
    preparse = TRUE,
    output_dir = output_dir,
    prefix = paste0(run_prefix, "_search")
  )
  cat("Submit on cluster with: cd ml_search && sbatch run_ml_search.sh\n")
  cat("When the job finishes, sync results back and resume from the Module 9 block below.\n")
}

# Re-resolve now that Module 8 has written its outputs. `resolve_run_paths()` finds the best tree in
# `ml_search/` when the search ran on the cluster and in the run root when it ran locally, so every
# step below is identical either way.
paths <- resolve_run_paths(output_dir, run_prefix, supermatrix_file)

# Calculate Robinson-Foulds distance among maximum-likelihood trees
cat("Calculating distances among maximum-likelihood trees...\n")
rf_dist <- calculate_rf_distances(
  raxml_bin_path = raxml_path,
  ml_trees_file = paths$ml_trees,
  output_dir = output_dir
)
```

### Module 9: bootstrap support

Bootstrap analysis measures how consistently each clade of the
maximum-likelihood tree is recovered when the alignment is resampled.

The
[`generate_bootstrap_script()`](https://beeamerino.github.io/PhyloCactus/reference/generate_bootstrap_script.md)
and
[`run_local_bootstraps()`](https://beeamerino.github.io/PhyloCactus/reference/run_local_bootstraps.md)
functions run the bootstrap searches in `RAxML-NG` with the same models,
constraint and partition scheme as the maximum-likelihood search.

The
[`collect_bootstraps()`](https://beeamerino.github.io/PhyloCactus/reference/collect_bootstraps.md)
function gathers the replicates, and
[`check_bs_convergence()`](https://beeamerino.github.io/PhyloCactus/reference/check_bs_convergence.md)
tests whether their number is sufficient with the autoMRE bootstopping
criterion (Pattengale *et al*., 2010) on Felsenstein bootstrap
proportions (FBP), with a cutoff of 0.03. In the reference run the
criterion was met after 550 of 1000 replicates.

The
[`map_branch_supports()`](https://beeamerino.github.io/PhyloCactus/reference/map_branch_supports.md)
function maps the bootstrap support onto the maximum-likelihood tree.
FBP is the primary measure, as in published phylogenies of Cactaceae,
which report bipartition frequencies or posterior probabilities (Arakaki
*et al*., 2011; Hernández-Hernández *et al*., 2014). The transfer
bootstrap expectation (TBE; Lemoine *et al*., 2018) is computed as a
secondary measure. TBE is less sensitive to unstable terminals in large
matrices with missing data, but it is higher than FBP on large clades:
on the 1171 unconstrained nodes of the reference tree, clades of 51 to
200 terminals have a median FBP of 8 (in percent, as the tree labels it)
and a median TBE of 0.930. FBP is reported for comparability with
published studies, and TBE as a measure of the stability of taxon
placement.

Nodes imposed by the constraint (`cactus_constraints.tree`) are
recovered in every bootstrap replicate by construction and receive a
support of 100. That value reproduces the constraint and does not
measure support from the data. These nodes are reported as constrained
in publication tables.

Outside the 34 constrained nodes the backbone is weakly supported:
clades of 51 to 200 terminals have a median FBP of 8; the supermatrix is
76.9% gaps, and 214 of the 1208 terminals are represented by a single
locus, whose parent nodes have a median FBP of 49.5, against 58 for
terminals with two loci or more. These nodes are soft polytomies. With
so much missing data the supermatrix cannot tell short internodes from
rapid diversification, which de Vos *et al*. (2025) infer at the base of
Cactaceae, Opuntioideae, Cactoideae s.s. and Cereeae, from a plain lack
of informative sites; only more loci could test a hard polytomy.

#### Temporal bootstrap replicates for divergence time estimation

Following Maurin (2020), a second set of bootstrap replicates is
generated for dating, to measure the uncertainty in branch lengths.

The
[`calculate_temporal_bootstraps()`](https://beeamerino.github.io/PhyloCactus/reference/calculate_temporal_bootstraps.md)
function resamples the alignment and estimates branch lengths for each
replicate with the topology fixed to the maximum-likelihood tree.

In the reference run the 500 temporal replicates were estimated on the
cluster by `RAxML-NG` 1.2.2-master with its default branch length
optimization, `NR-FAST`, as `cactus_temporal.raxml.log` records. From
0.5.5 the cluster script of
[`generate_temporal_bootstrap_script()`](https://beeamerino.github.io/PhyloCactus/reference/generate_temporal_bootstrap_script.md)
writes `--blopt` with the same default as
[`calculate_temporal_bootstraps()`](https://beeamerino.github.io/PhyloCactus/reference/calculate_temporal_bootstraps.md),
`nr_safe`; the calls below pass `blopt = "nr_fast"` to reproduce the
reference run.

Because the topology is fixed, the dated replicates measure uncertainty
in branch lengths only. The confidence intervals of node ages do not
include topological uncertainty, which is measured separately by the
bootstrap support of Module 9.

Following Maurin (2020), the penalized likelihood parameters and the
smoothing value are selected on the maximum-likelihood tree with
`treePL` (Smith & O’Meara, 2012) and then applied to the temporal
replicates, whose dated trees give the confidence intervals of node
ages.

The two bootstrap procedures therefore measure different things: the
standard bootstrap measures topological support (FBP, TBE), and the
temporal bootstrap measures uncertainty in branch lengths for dating.

``` r

# -------------------------------------------------------------
# Estimate Bootstrap Replicates
# -------------------------------------------------------------
# Resuming here after a restart: run the SETUP block of Module 7, then continue from this line.
paths <- resolve_run_paths(output_dir, run_prefix, supermatrix_file,
                           require = c("analysed_phy", "best_models",
                                       "constraint_tree"))

# `RAxML-NG` supports running Bootstraps either locally or via HPC array chunks.
# You can set run_local_bs to TRUE to run them now on your machine, 
# or FALSE to generate an HPC bash script to run them remotely.
run_local_bs <- FALSE

if (run_local_bs) {
  cat("\n1. Estimating bootstraps locally...\n")
  bs_dir <- file.path(output_dir, "local_bs")
  local_bs <- run_local_bootstraps(
    raxml_bin_path = raxml_path,
    aln_file = paths$analysed_phy,
    part_file = paths$best_models,
    constraint_file = paths$constraint_tree,
    bs_trees = 500,
    outgroup = rooting_outgroup,
    threads = 8,
    workers = 1,
    output_dir = bs_dir
  )
} else {
  cat("\n1. Generating BS script for HPC chunks...\n")
  bs_dir <- file.path(output_dir, "bs_chunks")
  bs_script <- generate_bootstrap_script(
    alignment_file = paths$analysed_phy,
    partition_file = paths$best_models,
    constraint_file = paths$constraint_tree,
    outgroup = rooting_outgroup,
    # Base of the seeds of the reference run: task i of the array runs with seed i * 2150.
    base_seed = 2150,
    # --- SLURM & HPC Resource Configuration ---
    cluster_job_name = "cactus_bs",
    cluster_partition = "main",                        # Partition name (e.g., "main", "standard", "general")
    cluster_nodes = 1L,                               # Number of compute nodes requested
    threads = 40,                                     # CPU cores per array task (--cpus-per-task)
    cluster_mem = "16G",                              # RAM memory allocation per task (--mem; 6.0 GiB used, 250 replicates, 1208 terminals)
    cluster_time = "24:00:00",                        # Walltime limit per task (--time HH:MM:SS; 13 h 05 min used at most, 250 replicates, 1208 terminals)
    cluster_mail_user = Sys.getenv("MY_EMAIL", ""),   # Notification email address (reads MY_EMAIL from .Renviron)
    load_module = c("gcc/14.2.0-nlhpc", "openmpi/5.0.3-o", "raxml-ng/1.1.0-mpi-zen4-n"), # Cluster environment modules; on Leftraru this module runs RAxML-NG 1.2.2-master, as its logs report
    raxml_exec = "raxml-ng-mpi",                      # Executable binary in $PATH
    # --- Bootstrap Array Settings ---
    bs_per_rep = 250,                                 # Bootstrap replicates per array task
    max_reps = 4,                                     # Number of array tasks (4 x 250 = 1000 total replicates)
    workers = 10,
    output_dir = file.path(output_dir)
  )
  cat("Submit on cluster with: cd bs_chunks && sbatch run_bs_chunks.sh\n")
  cat("When all array tasks finish, sync results back and continue with collect_bootstraps().\n")
}

# -------------------------------------------------------------
# Collect Bootstrap Replicates
# -------------------------------------------------------------
# Run this step after all bootstrap replicates have finished.
# If you ran them on HPC, make sure all chunks completed successfully and
# optionally sync the files back to your local repository.

cat("\n2. Collecting bootstrap replicates...\n")
# bs_dir was set above by run_local_bs (local run or HPC chunks)
bs_concat_file <- collect_bootstraps(
  bs_dir = bs_dir,
  output_dir = output_dir,
  prefix = paste0(run_prefix, "_ALL_bootstraps")
)
cat("   Bootstraps concatenated to:", bs_concat_file, "\n")

# Pick up the file collect_bootstraps() just wrote.
paths <- resolve_run_paths(output_dir, run_prefix, supermatrix_file,
                           require = c("all_bootstraps", "best_tree"))

# -------------------------------------------------------------
# Check Bootstrap Convergence
# -------------------------------------------------------------
# autoMRE bootstopping criterion evaluated under FBP (Felsenstein's Bootstrap Proportions)
cat("\n3. Checking bootstrap convergence (FBP autoMRE)...\n")
converge_log <- check_bs_convergence(
  raxml_bin_path = raxml_path,
  bs_trees_file = paths$all_bootstraps,
  bs_metric = "fbp",
  bs_cutoff = 0.03,
  seed = 111,
  threads = 8,
  output_dir = output_dir,
  prefix = paste0(run_prefix, "_bs_convergence")
)
print(converge_log)

# -------------------------------------------------------------
# Map Bootstrap supports onto Best Tree (FBP Primary, TBE Secondary)
# -------------------------------------------------------------
cat("\nMapping bootstrap supports onto the best tree...\n")

# Primary metric: FBP support (comparable with published literature)
support_tree <- map_branch_supports(
  raxml_bin = raxml_path,
  best_tree = paths$best_tree,
  bootstraps_file = paths$all_bootstraps,
  metric = "fbp",
  output_dir = output_dir,
  prefix = paste0(run_prefix, "_support")
)
cat("   Primary FBP support tree generated at:", support_tree, "\n")

# Secondary metric: TBE support (complementary missing-data assessment)
support_tree_tbe <- map_branch_supports(
  raxml_bin = raxml_path,
  best_tree = paths$best_tree,
  bootstraps_file = paths$all_bootstraps,
  metric = "tbe",
  output_dir = output_dir,
  prefix = paste0(run_prefix, "_support_tbe")
)
cat("   Secondary TBE support tree generated at:", support_tree_tbe, "\n")

# Note: for Dating, run sequential temporal bootstraps constrained over the best tree.
run_local_temporal_bs <- FALSE  # Set to TRUE to execute locally on your machine

if (run_local_temporal_bs) {
  cat("Running temporal bootstraps locally on machine...\n")
  temporal_bs <- calculate_temporal_bootstraps(
    raxml_bin_path = raxml_path,
    aln_file = paths$analysed_phy,
    part_file = paths$best_models,
    best_tree_file = paths$best_tree,
    outgroup = rooting_outgroup,
    bs_trees = 100, # Adjust to 500 or 1000 for production.
    threads = 8,
    workers = 2,
    blopt = "nr_fast",                                # As the replicates of the reference run (NR-FAST in their log)
    output_dir = paths$temporal_bs_dir,
    prefix = paths$temporal_bs_prefix
  )
} else {
  cat("Generating HPC SLURM submission script for temporal bootstraps...\n")
  hpc_temp_bs_script <- generate_temporal_bootstrap_script(
    alignment_file = paths$analysed_phy,
    partition_file = paths$best_models,
    best_tree_file = paths$best_tree,
    outgroup = rooting_outgroup,
    bs_trees = 500,
    base_seed = 87786,                                # Seed of the reference run
    threads = 40,
    workers = 10,
    threads_per_worker = 4L,
    preparse = TRUE,
    output_dir = output_dir,
    script_name = "run_temporal_bs.sh",
    cluster_job_name = "cactus_temp_bs",
    cluster_partition = "main",
    cluster_nodes = 1L,
    cluster_mem = "24G",                              # RAM memory allocation (--mem; 6.0 GiB used, 500 replicates, 1208 terminals)
    cluster_time = "04:00:00",                        # Walltime limit (--time HH:MM:SS; 1 h 08 min used, 500 replicates, 1208 terminals)
    cluster_mail_user = Sys.getenv("MY_EMAIL", ""),
    blopt = "nr_fast"                                 # As the replicates of the reference run (NR-FAST in their log)
  )
  cat("   Temporal bootstrap HPC script generated at:", hpc_temp_bs_script, "\n")
  cat("   Submit on cluster: cd cactus_temporal_bs && sbatch run_temporal_bs.sh\n")
}
```

### Module 10: estimating divergence times via penalized likelihood

Divergence times are estimated by penalized likelihood in `treePL`
(Sanderson, 2002; Smith & O’Meara, 2012), which allows rates to vary
among lineages and is computationally feasible for trees of thousands of
terminals.

Temporal constraints are provided through the `calibrations_bounds.csv`
reference file distributed with the package. Each row declares the node
it constrains as a set of taxa (`column` and `value`), the kind of node
it represents (`node_type`, either `stem` or `crown`), the minimum and
maximum age bounds, and the reference the bounds were taken from.
`treePL` addresses nodes by the MRCA of the terminals listed for them,
so the taxon set, not the row label, is what determines where a bound
lands.

The distinction between stem and crown nodes governs which bound may be
assigned to which node. A crown node is the first divergence within a
clade and a stem node is the divergence separating that clade from its
sister, and is therefore always older. Assigning a stem age to a crown
node inflates the node by construction, and propagates that inflation to
every node below it.

No calibration is placed inside Cactaceae. The crown ages of
Opuntioideae, of Cactoideae after the split of *Blossfeldia* and of
Cacteae from Hernández-Hernández *et al*. (2014) are kept in
`calibrations_bounds.csv` with `used_in_analysis = FALSE`, as references
against which the estimated ages can be read.

No fossil of Cactaceae can be placed on an internal node with confidence
(Ramírez-Arriaga *et al*., 2026). The scale of the chronogram is
therefore set by one secondary calibration with a fixed age (`min` equal
to `max`) on one node:

- `ACP_root`: the crown of the clade of Anacampserotaceae, Portulacaceae
  and Cactaceae. `calibrations_bounds.csv` holds three calibration
  schemes for this node, each a fixed age from a published chronogram
  (below). Scheme 1 is the row with `used_in_analysis = TRUE`, and the
  distributed chronogram is dated under it.

The three calibration schemes of `ACP_root` are:

1.  Zuntini *et al*. (2024): 53.22 Ma, the stem age of Cactaceae on
    their young tree (Supplementary Table 3), which on the topology of
    this tree is the ACP crown. Their tree was inferred from the
    Angiosperms353 loci, samples 117 terminals of Cactaceae, recovers
    the relationships among the three families found here, and was dated
    with `treePL`.
2.  Ramírez-Barahona *et al*. (2020): 41.82 Ma, the height of the stem
    node of Portulacaceae on the maximum clade credibility tree of the
    `RC_complete` BEAST analysis (`Data4_Ages.xlsx`, column
    `Stem_BEAST`). In their tree, where Cactaceae is sister to
    Anacampserotaceae, that node is the ACP crown.
3.  Arakaki *et al*. (2011): 37.0 Ma, their age for this node (Table
    S4), applied as a fixed age and not as the interval of 31.90 to
    42.10 Ma (mean ± 1.96 SD).

Scheme 1 is the main scheme. The tree of Zuntini *et al*. (2024)
resolves Cactaceae as sister to Anacampserotaceae plus Portulacaceae, as
this tree does, while Ramírez-Barahona *et al*. (2020) place Cactaceae
sister to Anacampserotaceae. Six published crown ages come from none of
the three sources: four of Hernández-Hernández *et al*. (2014), the
crowns of Cactaceae, Cactoideae without *Blossfeldia* (Cacteae plus core
Cactoideae), Cacteae and Opuntioideae, and two of Wu *et al*. (2026),
the most recent common ancestor of Cactaceae and Portulacaceae in a
sampling without Anacampserotaceae, and the root. Scheme 1 places five
of them inside their intervals, and five of its six ages are 1.2 to 1.4
times the point estimates. Schemes 2 and 3 place all six.

Each scheme fixes one age, and every age of its chronogram is
conditional on that age, so the chronogram does not carry the
uncertainty of the study the age was taken from. Ages in Ma on the
maximum-likelihood chronogram of each scheme, dated at $`10^{-5}`$, with
the 2.5 and 97.5 percentiles over the 100 dated replicates:

| Node | Scheme 1 (53.22 Ma) | Scheme 2 (41.82 Ma) | Scheme 3 (37.0 Ma) |
|----|----|----|----|
| Root (ACPT crown) | 58.10 (55.15 to 60.03) | 45.53 (43.28 to 49.57) | 40.45 (38.29 to 42.08) |
| Cactaceae crown | 27.33 (23.51 to 30.37) | 23.16 (18.63 to 25.19) | 20.71 (16.54 to 23.41) |
| Cacteae plus core Cactoideae (Cactoideae without *Blossfeldia*) | 21.54 (18.99 to 23.14) | 17.90 (15.13 to 19.26) | 16.42 (13.60 to 17.97) |
| Cacteae crown | 16.77 (14.54 to 18.66) | 13.76 (11.48 to 15.09) | 12.81 (10.61 to 14.15) |
| Opuntioideae crown | 12.97 (11.25 to 14.81) | 10.71 (8.80 to 11.85) | 9.51 (7.91 to 10.98) |

`inst/scripts/analysis-calibration-schemes.R` dates the three schemes.

The
[`automate_treePL()`](https://beeamerino.github.io/PhyloCactus/reference/automate_treePL.md)
function runs the dating: it prepares the maximum-likelihood tree and
the calibrations for `treePL`, selects the optimization parameters and
the smoothing value, and dates the maximum-likelihood tree and the
temporal replicates.

Following Maurin (2020), the optimization parameters and the smoothing
value are selected on the maximum-likelihood tree and applied unchanged
to every temporal replicate. Repeating the cross-validation for each
replicate is computationally prohibitive; as a consequence, the
confidence intervals do not include uncertainty in the smoothing value.

100 of the 500 temporal replicates, drawn at random with the seed of the
run (`num_bs = 100`, `seed`), are then dated with those parameters;
`num_bs = NULL` dates all of them. The dated replicates give the
distribution of each node age, from which the confidence intervals are
obtained.

`treePL` does not accept a branch shorter than one expected substitution
over the alignment. When it read the maximum-likelihood tree of the
reference run, it set 563 branches (300 of them terminal) to that
minimum, 0.0073 in the rescaled units (100 / 13 700 sites), and lists
each one in its log (`cv_ML_tree.log`, “tiny branch length at … setting
to 0.0072992701”). These are near-zero branches, such as those leading
to identical or nearly identical composite terminals, which therefore
receive a small nonzero duration in the chronogram. The effect of this
on the ages of the shallowest nodes has not been measured.

This is the longest step that runs on the local machine, and it has no
scheduler to send a notification. With `notify_email <- TRUE` in the
SETUP block,
[`automate_treePL()`](https://beeamerino.github.io/PhyloCactus/reference/automate_treePL.md)
sends an email when the run ends, with its status, start and end times,
elapsed time, host, output paths and, if the run failed, the R error.
This requires `MY_EMAIL` in `.Renviron` and a `blastula` credentials
file created with
[`blastula::create_smtp_creds_file()`](https://rstudio.github.io/blastula/reference/create_smtp_creds_file.html).
`PhyloCactus` passes the path of that file to `blastula` and does not
read it. A notification that cannot be sent is reported and does not
fail the run. See
[`?send_run_notification`](https://beeamerino.github.io/PhyloCactus/reference/send_run_notification.md).

#### Summarizing dated temporal bootstrap replicates

The dated replicates are summarized with `TreeAnnotator`, the summary
program of BEAST 2.7 (Bouckaert *et al*., 2019; Heled & Bouckaert,
2013), following Maurin (2020).

All replicates share the maximum-likelihood topology, so the summary
estimates the distribution of node ages and does not compare topologies,
and the choice of target tree does not change the ages.

`TreeAnnotator` is run with the settings of Maurin (2020), 0% burn-in
and mean node heights, and with the maximum clade credibility tree as
target tree; Maurin (2020) notes that the other settings do not matter
when every replicate has the same topology. It computes the mean age of
each node and its interval across the dated replicates.

``` bash
treeannotator -burnin 0 -height mean -topology MCC 8_Dating/Zuntini2024_young/bsTree_treePL.tree 8_Dating/Zuntini2024_young/dated_summary_hpd.tree
```

The distributed summary (`phylocactus_chronogram_hpd.tree`, 2415 nodes)
is the output of this command on the 100 dated replicates of scheme 1.
Its node ages are the means of the replicates and its intervals the
shortest that hold 95% of them, so they differ from the
maximum-likelihood ages and percentiles of the table above.

`TreeAnnotator` labels these intervals as highest posterior density
(HPD) intervals because it is written for Bayesian analyses. Here they
are confidence intervals from independently dated bootstrap replicates,
not posterior distributions.

Mean ages in Ma on the `TreeAnnotator` summary of each scheme, with the
shortest interval that holds 95% of the 100 dated replicates (confidence
intervals, not posterior intervals):

| Node | Scheme 1 (53.22 Ma) | Scheme 2 (41.82 Ma) | Scheme 3 (37.0 Ma) |
|----|----|----|----|
| Root (ACPT crown) | 57.47 (54.96 to 59.39) | 45.36 (43.21 to 48.39) | 39.97 (38.26 to 41.82) |
| Cactaceae crown | 26.60 (22.87 to 28.93) | 21.74 (18.44 to 24.80) | 20.16 (16.74 to 23.53) |
| Cacteae plus core Cactoideae (Cactoideae without *Blossfeldia*) | 21.12 (19.10 to 23.15) | 17.13 (15.28 to 19.31) | 15.62 (13.91 to 18.04) |
| Cacteae crown | 16.57 (14.85 to 18.76) | 13.28 (11.45 to 14.83) | 12.06 (10.58 to 14.01) |
| Opuntioideae crown | 12.88 (11.44 to 14.88) | 10.30 (8.72 to 11.69) | 9.28 (8.07 to 10.98) |

#### Selecting the rate-smoothing parameter

In penalized likelihood dating, the rate-smoothing parameter
($`\lambda`$) governs the roughness penalty that balances adherence to
observed branch lengths against the enforcement of rate autocorrelation
across ancestral-descendant lineages (Sanderson, 2002). When $`\lambda`$
approaches zero, each branch is permitted its own independent
substitution rate (approaching a clockless model); as $`\lambda`$
increases toward infinity, rate variation across lineages is penalized
until rates become identical across the entire tree (enforcing a strict
molecular clock).

Cross-validation (`randomcv`) removes subsets of the data, re-estimates
rates and times without them, and scores the prediction error of each
smoothing value as a chi-square ($`\chi^2`$); the value with the lowest
$`\chi^2`$ is selected (Maurin, 2020).
[`automate_treePL()`](https://beeamerino.github.io/PhyloCactus/reference/automate_treePL.md)
evaluates one value per order of magnitude from $`10^3`$ to
$`10^{-14}`$. The meaning of the selected value depends on the shape of
the curve, which
[`run_treePL_cv()`](https://beeamerino.github.io/PhyloCactus/reference/run_treePL_cv.md)
classifies and reports:

1.  **Interior minimum.** The curve decreases and then increases within
    the grid. The chronogram is dated at the lowest value.
2.  **Edge.** The lowest value lies at the end of the grid, and the
    curve is still decreasing there. The optimum lies beyond the grid;
    `cvstop` has to be extended and the analysis repeated before any age
    is interpreted (Maurin, 2020).
3.  **Plateau.** The curve decreases and then levels off, so that
    smoothing values below a threshold fit the data about equally well.
    The lowest $`\chi^2`$ is one of several equivalent values, and node
    ages have to be reported across the plateau.

Some random subsamples fit badly at intermediate smoothing values (0.1
to about $`10^{-7}`$) but normally at the lowest values, so the
chi-square summed over all subsamples is lowest at the smallest values.
In the reference run (scheme 1) the fourth of the ten subsamples added
18 to 31 times the median increment of the subsamples at $`10^{-2}`$ to
$`10^{-7}`$.
[`run_treePL_cv()`](https://beeamerino.github.io/PhyloCactus/reference/run_treePL_cv.md)
therefore leaves out of the selection a subsample that fails, or adds
more than `cv_outlier_factor` (default 5) times the median increment of
the subsamples, at any value of 0.1 or below, and compares the values on
one set of subsamples. It warns when it does so, writes both curves to
`cv_<label>_selection.csv` and its account to
`cv_<label>_selection.txt`. `cv_outlier_factor = NULL` selects on every
subsample.

``` r

# Resuming here after a restart: run the SETUP block of Module 7, then continue from this line.
paths <- resolve_run_paths(output_dir, run_prefix, supermatrix_file,
                           require = c("analysed_phy", "best_tree", "temporal_bs"))

# The calibration scheme to date: 1, Zuntini et al. (2024), young tree, 53.22 Ma, the distributed
# chronogram; 2, Ramirez-Barahona et al. (2020), 41.82 Ma; 3, Arakaki et al. (2011), 37.0 Ma.
# Each is one fixed age on ACP_root, read from the row of calibrations_bounds.csv whose reference
# ends in "_calibration_scheme_<n>", and each is dated in a folder of its own.
calibration_scheme <- 1
scheme_dirs <- c("Zuntini2024_young", "RamirezBarahona2020", "Arakaki2011")
dating_dir <- file.path("8_Dating", scheme_dirs[calibration_scheme])
dir.create(dating_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Calibrations
cat("Creating `treePL` calibrations configurations...\n")
calibs_all <- read.csv(system.file("extdata", "calibrations_bounds.csv", package = "PhyloCactus"))
calibs <- calibs_all[grepl(paste0("_calibration_scheme_", calibration_scheme, "$"), calibs_all$reference), ]
stopifnot(nrow(calibs) == 1L)

constraints <- read.csv(system.file("extdata", "cactus_constraints.csv", package = "PhyloCactus"))
ml_tree <- ape::read.tree(paths$best_tree)
tip_labels <- ml_tree$tip.label

# `numsites` must be the length of the matrix RAxML-NG actually analysed, not a rounded figure.
# treePL uses it to convert branch lengths into expected substitution counts, so it is read from
# the header of the matrix Module 7 reported as analysed. `paths$analysed_phy` already resolves to the
# reduced PHYLIP when terminals were collapsed and to the supermatrix when they were not, so no
# second guess at the filename is needed here.
phy_header <- strsplit(trimws(readLines(paths$analysed_phy, n = 1)), "\\s+")[[1]]
num_sites <- as.integer(phy_header[2])
cat("   Matrix analysed:", paths$analysed_phy, "-", phy_header[1], "taxa x", num_sites, "sites\n")

# Rooting terminals, declared once in Module 8 and re-derived here so this block also runs
# standalone after a restart.
if (!exists("rooting_outgroup")) rooting_outgroup <- resolve_rooting_outgroup(tip_labels, pattern = "^(Talinum|Talinella)_")

# `treePL` resolves every `mrca` entry by the MRCA of the listed terminals, so a correct
# label is no guarantee of a correct node. The rooted topology is reconstructed here to
# verify node identity before any bound is written.
rooted_ml <- root_on_clade(ml_tree, rooting_outgroup)
root_node <- ape::Ntip(rooted_ml) + 1L

# `value` accepts a semicolon-separated list, which is required by ACP_root: a node shared by
# several families cannot be addressed by a single family name.
tips_for <- function(column, value) calibration_tips(constraints, column, value, tip_labels)

# Bounds are declared per node, but the nodes are nested and an ultrametric tree forces every
# ancestor to be older than each of its descendants. A set that is defensible row by row can still
# describe a tree that cannot exist, and treePL does not report the violation: it pins the
# offending node to a bound and returns a chronogram that reads like an estimate.
check_calibration_consistency(calibs, rooted_ml, constraints)

cfg_lines <- c()
for (i in seq_len(nrow(calibs))) {
  row <- calibs[i, ]
  tips_in_tree <- tips_for(row$column, row$value)

  if (length(tips_in_tree) < 2) next

  mrca_line <- paste("mrca =", row$mrca, paste(tips_in_tree, collapse = " "))
  min_line  <- sprintf("min = %s %f", row$mrca, row$min)
  max_line  <- sprintf("max = %s %f", row$mrca, row$max)

  cfg_lines <- c(cfg_lines, mrca_line, min_line, max_line)
}

# Node-identity assertions. With Talinaceae rooting the tree, the root is the crown of the ACPT
# clade and ACP_root is an internal node with a parent branch, which makes its age identifiable.
#
# What still has to hold, and what these lines check:
#   1. The rooting clade is monophyletic. Rooting on a single terminal instead of the clade leaves
#      the lineage paraphyletic and collapses its crown onto the root, which silently reassigns
#      every bound addressed by that lineage.
#   2. ACP_root resolves to a node that is NOT the root, so the fixed age is placed on an internal
#      node and not on the deepest split of the tree.
#   3. ACP_root is monophyletic. If the likelihood placed Talinaceae inside the ACP clade, the
#      calibration would be addressing something other than the node it was written for.
# Lines 1 and 3 assert relationships that the constraint imposes: Talinaceae is a constrained clade, and
# in the unrooted tree its bipartition is that of the ACP clade. They cannot fail on a constrained
# run; they guard the rooting and the calibrated node, not a result of the data.
stopifnot(ape::is.monophyletic(rooted_ml, grep("^(Talinum|Talinella)_", tip_labels, value = TRUE)))
acp_tips <- tips_for("Family", "Cactaceae;Anacampserotaceae;Portulacaceae")
stopifnot(ape::getMRCA(rooted_ml, acp_tips) != root_node)
stopifnot(ape::is.monophyletic(rooted_ml, acp_tips))

# The resolution of the ACPT quartet is estimated by this run, so it is reported and not asserted. Whether Cactaceae_Anacampserotaceae_stem can be reactivated in
# calibrations_bounds.csv depends on what this prints.
cact_anac <- tips_for("Family", "Cactaceae;Anacampserotaceae")
anac_por  <- tips_for("Family", "Anacampserotaceae;Portulacaceae")
cact_por  <- tips_for("Family", "Cactaceae;Portulacaceae")
cat("ACPT quartet resolution recovered by this run:\n")
cat("   Cactaceae + Anacampserotaceae monophyletic: ",
    ape::is.monophyletic(rooted_ml, cact_anac), "\n")
cat("   Anacampserotaceae + Portulacaceae monophyletic: ",
    ape::is.monophyletic(rooted_ml, anac_por), "\n")
cat("   Cactaceae + Portulacaceae monophyletic: ",
    ape::is.monophyletic(rooted_ml, cact_por), "\n")

# `num_sites` here is the true length of the analysed matrix, which is what belongs in a file
# meant to document the analysis. `automate_treePL()` rescales branch lengths and divides this
# value by the same factor before handing a copy to `treePL`, so the substitution count per
# branch stays correct. The copy it actually runs is written to `auto_results/ML_tree/`.
treepl_cfg <- c(
  paste0("numsites = ", num_sites),
  cfg_lines,
  "nthreads = 8",
  "thorough"
)

calibrations_cfg_path <- file.path(dating_dir, "calibrations_treePL_fulltips.cfg")
writeLines(treepl_cfg, calibrations_cfg_path)
cat("   Calibrations compiled successfully to:", calibrations_cfg_path, "\n")

# 2. Dating with automate_treePL()
cat("\nRunning automated `treePL` wrapper script over maximum-likelihood tree and bootstrap replicates...\n")

# Priming, cross-validation and dating follow the protocol of Maurin (2020, arXiv:2008.07054) and
# run through run_treePL_cv(). Priming is repeated with consecutive seeds from the seed of the run
# (0.5.5; up to 0.5.4 every repeat had the same seed and gave the same parameters), and the
# priming parameters are the lowest of the repeats,
# cross-validation uses `randomcv`, and the smoothing grid runs from 1e+03 to 1e-14, one value per
# order of magnitude. The grid extends well below the 1e-06 to 1e-08 range reported by Maurin, so
# that a plateau can be distinguished from a search that stopped at the edge of the grid.
#
# The seed fixes every stochastic step of the dating. 79992967 is the seed of the reference run:
# keep it to reproduce the published chronogram, or change it for an independent run. The published
# chronogram was dated with 0.5.3, whose ten priming repeats all ran with that one seed; the same
# priming is n_prime = 1, which runs the first repeat at the seed of the run. With the default
# n_prime = 10 the lowest of ten seeds is kept, which can select other priming parameters, and
# whether the ages then change has not been measured.
#
# num_bs = 100 dates 100 of the 500 temporal bootstrap replicates, drawn at random with the seed;
# num_bs = NULL dates all of them.
automate_treePL(
  cfg_file = calibrations_cfg_path,
  ml_tree_file = paths$best_tree,
  bs_trees_file = paths$temporal_bs,
  numsites = num_sites,
  outgroup = rooting_outgroup,
  results_dir = file.path(dating_dir, "auto_results"),
  treePL_out = dating_dir,
  num_bs = 100,
  seed = 79992967,
  # Declared in the SETUP block. Reports the outcome, the timings and the output paths by email.
  notify = notify_email
)

# 3. Checks of the dating
cat("\n--- Chronological Dating Results Summary ---\n")
if (file.exists(file.path(dating_dir, "BestTree_treePL.tree"))) {
  ml_chronogram <- ape::read.tree(file.path(dating_dir, "BestTree_treePL.tree"))
  cat("   Best ML Chronogram:\n")
  cat("     - File path:", file.path(dating_dir, "BestTree_treePL.tree"), "\n")
  cat("     - Root age:", max(ape::node.depth.edgelength(ml_chronogram)), "Mya\n")
  cat("     - Number of tips:", length(ml_chronogram$tip.label), "\n")

  # A node whose age equals one of its own bounds was not estimated: penalized likelihood returned
  # the constraint, and the chronogram gives no sign of it. ACP_root is fixed (min = max), so it
  # sits on its bound by construction; the check matters when a bound with min < max is added.
  # The bootstrap chronograms are passed because a single point estimate can land just inside
  # a bound while the underlying age is unidentifiable, and only the replicates separate the two.
  bs_chronograms <- file.path(dating_dir, "bsTree_treePL.tree")
  adherence <- report_bound_adherence(
    ml_chronogram, calibs, constraints,
    bootstraps = if (file.exists(bs_chronograms)) bs_chronograms else NULL
  )
  cat("\n   Calibrated node ages against their bounds:\n")
  print(adherence)
}
cat("--------------------------------------------\n")

# 4. The cross-validation curves
# run_treePL_cv() reported the shape of the curve when it ran (interior minimum, edge or plateau).
# cv_ML_tree_selection.csv holds the chi-square summed over every random subsample and, beside it,
# the sum without the anomalous subsamples, on which the smoothing was selected (NA where a value
# was left out). Values from 1 upward are of the order of 1e38 or more: treePL fails numerically at
# high smoothing, and those rows carry no information.
cv_file <- file.path(dating_dir, "auto_results", "ML_tree", "cv_ML_tree_selection.csv")
if (file.exists(cv_file)) {
  cv_tab <- read.csv(cv_file)
  print(cv_tab[order(cv_tab$smoothing), ], row.names = FALSE)
}

# 5. Smoothing sensitivity
# The same tree dated across the grid and beyond it. ACP_root is the only calibrated node, and its
# age is fixed, so the ages read are those of the root and of the crowns of Cactaceae, Cactoideae
# without Blossfeldia (Subfam of Blossfeldia is "Blossfeldia"), Cacteae and Opuntioideae, given to `nodes` as sets of terminals. Read the range of each node from
# 1e-14 to 1e-02; values of 1 and above lie outside the part of the curve the selection reads.
sensitivity_cfg <- file.path(dating_dir, "auto_results", "ML_tree", "configure_smooth_ML_tree")
if (file.exists(sensitivity_cfg)) {
  cat("\nRunning smoothing sensitivity analysis across 1e-14 to 100...\n")
  sensitivity <- report_smoothing_sensitivity(
    cfg_file = sensitivity_cfg,
    smoothing_values = c(1e-14, 1e-12, 1e-10, 1e-8, 1e-6, 1e-5, 1e-4, 1e-2, 1, 10, 100),
    treepl_bin = treepl_path,
    nodes = list(
      root = tip_labels,
      Cactaceae_crown = tips_for("Family", "Cactaceae"),
      Cactoideae_without_Blossfeldia_crown = tips_for("Subfam", "Cactoideae"),
      Cacteae_crown = tips_for("Clade", "Cacteae"),
      Opuntioideae_crown = tips_for("Subfam", "Opuntioideae")
    )
  )
  cat("\n--- Node Age Sensitivity Table ---\n")
  print(sensitivity)
  cat("--------------------------------------------\n")
}
```

## Conclusion

Stage 2 ends with the maximum-likelihood tree, its bootstrap support,
and the dated chronogram with confidence intervals for node ages.

Tutorial 3 adds IUCN Red List assessments and produces the tree,
chronogram and conservation figures.

[Continue to Tutorial 3: Visualization and metadata
integration](https://beeamerino.github.io/PhyloCactus/articles/tutorial-3-cactus-phylogeny-visualization.html)

## References

- Akaike, 1974. A new look at the statistical model identification.
  *IEEE Transactions on Automatic Control*, 19(6), 716–723.
  <https://doi.org/10.1109/TAC.1974.1100705>
- Amaral *et al*., 2022. Spatial patterns of evolutionary diversity in
  Cactaceae show low ecological representation within protected areas.
  *Biological Conservation*, 273, 109677.
  <https://doi.org/10.1016/j.biocon.2022.109677>
- Arakaki *et al*., 2011. Contemporaneous and recent radiations of the
  world’s major succulent plant lineages. *Proceedings of the National
  Academy of Sciences of the United States of America*, 108(20),
  8379–8384. <https://doi.org/10.1073/pnas.1100628108>
- Bouckaert *et al*., 2019. BEAST 2.5: an advanced software platform for
  Bayesian evolutionary analysis. *PLoS Computational Biology*, 15(4),
  e1006650. <https://doi.org/10.1371/journal.pcbi.1006650>
- Darriba *et al*., 2020. ModelTest-NG: a new and scalable tool for the
  selection of DNA and protein evolutionary models. *Molecular Biology
  and Evolution*, 37(1), 291–294.
  <https://doi.org/10.1093/molbev/msz189>
- de Vos *et al*., 2025. Phylogenomics and classification of Cactaceae
  based on hundreds of nuclear genes. *Plant Systematics and Evolution*,
  311(5), 28. <https://doi.org/10.1007/s00606-025-01948-z>
- Felsenstein, 1981. Evolutionary trees from DNA sequences: A maximum
  likelihood approach. *Journal of Molecular Evolution*, 17(6), 368–376.
  <https://doi.org/10.1007/BF01734359>
- Flouri *et al*., 2015. The phylogenetic likelihood library.
  *Systematic Biology*, 64(2), 356–362.
  <https://doi.org/10.1093/sysbio/syu084>
- Guerrero *et al*., 2019. Phylogenetic relationships and evolutionary
  trends in the cactus family. *Journal of Heredity*, 110(1), 4–21.
  <https://doi.org/10.1093/jhered/esy064>
- Heled & Bouckaert, 2013. Looking for trees in the forest: summary tree
  from posterior samples. *BMC Evolutionary Biology*, 13, 221.
  <https://doi.org/10.1186/1471-2148-13-221>
- Hernández-Hernández *et al*., 2014. Beyond aridification: multiple
  explanations for the elevated diversification of cacti in the New
  World Succulent Biome. *New Phytologist*, 202(4), 1382–1397.
  <https://doi.org/10.1111/nph.12752>
- Hoang *et al*., 2018. UFBoot2: improving the ultrafast bootstrap
  approximation. *Molecular Biology and Evolution*, 35(2), 518–522.
  <https://doi.org/10.1093/molbev/msx281>
- Hurvich & Tsai, 1989. Regression and time series model selection in
  small samples. *Biometrika*, 76(2), 297–307.
  <https://doi.org/10.1093/biomet/76.2.297>
- Kozlov *et al*., 2019. RAxML-NG: a fast, scalable and user-friendly
  tool for maximum likelihood phylogenetic inference. *Bioinformatics*,
  35(21), 4453–4455. <https://doi.org/10.1093/bioinformatics/btz305>
- Lemoine *et al*., 2018. Renewing Felsenstein’s phylogenetic bootstrap
  in the era of big data. *Nature*, 556(7702), 452–456.
  <https://doi.org/10.1038/s41586-018-0043-0>
- Majure *et al*., 2019. Phylogenomics in Cactaceae: a case study using
  the chollas sensu lato (Cylindropuntieae, Opuntioideae) reveals a
  common pattern out of the Chihuahuan and Sonoran deserts. *American
  Journal of Botany*, 106(10), 1327–1345.
  <https://doi.org/10.1002/ajb2.1364>
- Majure *et al*., 2023. Phylogenomics of one of the world’s most
  intriguing groups of CAM plants, the opuntioids (Opuntioideae:
  Cactaceae): adaptation to tropical dry forests helped drive prominent
  morphological features in the clade. *Diversity*, 15(4), 570.
  <https://doi.org/10.3390/d15040570>
- Maurin, 2020. An empirical guide for producing a dated phylogeny with
  treePL in a maximum likelihood framework. *arXiv preprint
  arXiv:2008.07054*. <https://doi.org/10.48550/arXiv.2008.07054>
- Minh *et al*., 2013. Ultrafast approximation for phylogenetic
  bootstrap. *Molecular Biology and Evolution*, 30(5), 1188–1195.
  <https://doi.org/10.1093/molbev/mst024>
- Pattengale *et al*., 2010. How many bootstrap replicates are
  necessary?. *Journal of Computational Biology*, 17(3), 337–354.
  <https://doi.org/10.1089/cmb.2009.0179>
- Ramírez-Arriaga *et al*., 2026. Cactaceae fossil pollen grains
  recovered from 15.6-Ma evaporites in south-central Mexico. *Review of
  Palaeobotany and Palynology*, 344, 105463.
  <https://doi.org/10.1016/j.revpalbo.2025.105463>
- Ramírez-Barahona *et al*., 2020. The delayed and geographically
  heterogeneous diversification of flowering plant families. *Nature
  Ecology & Evolution*, 4(9), 1232–1238.
  <https://doi.org/10.1038/s41559-020-1241-3>
- Robinson & Foulds, 1981. Comparison of phylogenetic trees.
  *Mathematical Biosciences*, 53(1-2), 131–147.
  <https://doi.org/10.1016/0025-5564(81)90043-2>
- Sanderson, 2002. Estimating absolute rates of molecular evolution and
  divergence times: a penalized likelihood approach. *Molecular Biology
  and Evolution*, 19(1), 101–109.
  <https://doi.org/10.1093/oxfordjournals.molbev.a003974>
- Smith & O’Meara, 2012. treePL: divergence time estimation using
  penalized likelihood for large phylogenies. *Bioinformatics*, 28(20),
  2689–2690. <https://doi.org/10.1093/bioinformatics/bts492>
- Wu *et al*., 2026. Integrated analysis of fossils and molecular
  divergence time estimates a latest Jurassic origin of angiosperms.
  *Nature Plants*, 12(6), 1242–1251.
  <https://doi.org/10.1038/s41477-026-02311-x>
- Zuntini *et al*., 2024. Phylogenomics and the rise of the angiosperms.
  *Nature*, 629(8013), 843–850.
  <https://doi.org/10.1038/s41586-024-07324-0>
