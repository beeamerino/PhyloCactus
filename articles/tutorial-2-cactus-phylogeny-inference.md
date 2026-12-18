# Tutorial 2: Phylogenetic inference and divergence time estimation

## Abstract

Public sequence supermatrices of recent plant radiations combine uneven
locus occupancy with sharp contrasts in resolving power across
phylogenetic depths. In **Cactaceae**, the 13-locus supermatrix
assembled in [Tutorial
1](https://beeamerino.github.io/PhyloCactus/articles/tutorial-1-cactus-phylogeny-prep.html)
(`76.9%` missing cells across `1,208` terminals, `11` plastid and `2`
nuclear partitions) carries informative variation within genera and
tribes. Along early-radiation internodes, however, plastid loci
accumulate too few substitutions for an unconstrained search to order
deep lineages reliably. `PhyloCactus` (`0.5.10`) therefore estimates the
maximum-likelihood (ML) tree under a multifurcating constraint tree
built from `cactus_constraints.csv`. That scaffold fixes 34 deep and
group-monophyly bipartitions synthesized from published trees while
leaving all 1,171 intrageneric and basal polytomy relationships free for
the alignments to resolve.

Fossil calibration faces an analogous structural constraint because no
macrofossil or pollen record can be assigned confidently to an internal
node of Cactaceae. Middle Miocene cactus pollen from `15.6 Ma`
evaporites of the Tehuacán Formation (Ramírez-Arriaga *et al*., 2026)
shows morphological affinity to *Cephalocereus* and *Mammillaria* rather
than synapomorphic placement in a crown clade, and the Eocene Green
River impression *Eopuntia douglassii* carries equally uncertain
affinity to *Opuntia*. Stage 2 (Modules 7 to 10) selects
partition-specific substitution models and runs constrained ML inference
and Felsenstein bootstrap proportions (`FBP`) in `RAxML-NG`. Divergence
times on the ML tree and temporal bootstrap replicates are then
estimated by penalized likelihood in `treePL` under an external
secondary calibration on the Anacampserotaceae-Cactaceae-Portulacaceae
(ACP) crown (`calibrations_bounds.csv`).

## Complete pipeline execution workflow

### Setup: creating a clean workspace

Modules 7 through 10 invoke `ModelTest-NG`, `RAxML-NG` and `treePL`
either through the system `PATH` or through explicit executable paths
stored in `~/.Renviron` (`PATH_MODELTEST_NG`, `PATH_RAXML_NG`,
`PATH_TREEPL`). On macOS and Linux workstations, binaries installed via
Homebrew or Conda can also be passed directly to each wrapper function
if graphical R sessions do not inherit the shell `PATH`. Copying
`tutorial-2-cactus-phylogeny-inference.R` into
`~/Desktop/PhyloCactus_Tutorial` places the full Stage 2 script
alongside the `6_Concatenated/` outputs generated in Tutorial 1.

``` r

tutorial_dir <- "~/Desktop/PhyloCactus_Tutorial"
setwd(tutorial_dir)

# Copy the standalone Stage 2 tutorial script into the workspace
file.copy(
  system.file("scripts", "tutorial-2-cactus-phylogeny-inference.R", package = "PhyloCactus"),
  file.path(tutorial_dir, "tutorial-2-cactus-phylogeny-inference.R")
)
```

### Module 7: preprocess partitions and select substitution models

Plastid coding genes, plastid intergenic spacers and nuclear loci differ
in base composition, transition-transversion bias and among-site rate
heterogeneity, so fitting one homogeneous model across the whole
supermatrix distorts branch lengths and likelihood rankings. Module 7
validates partition coordinates first with
[`preprocess_partitions()`](https://beeamerino.github.io/PhyloCactus/reference/preprocess_partitions.md)
against the `RAxML-NG` parser and then selects an independent
substitution model for each of the 13 partitions.

Because ML searches, bootstrap arrays and penalized-likelihood dating
span hours across separate local and cluster R sessions, passing file
paths in transient R variables breaks whenever a session restarts. Every
block below therefore calls
[`resolve_run_paths()`](https://beeamerino.github.io/PhyloCactus/reference/resolve_run_paths.md),
which reconstructs canonical paths deterministically from `output_dir`,
`run_prefix` and `supermatrix_file`. In that object, `analysed_phy`
points automatically to the deduplicated PHYLIP alignment when
`RAxML-NG --check` collapsed identical composite terminals (or to the
full supermatrix otherwise). At the same time, `best_tree` resolves
either to `ml_search/` (HPC cluster execution) or to the run root (local
execution), and `require` halts early with an error naming whichever
upstream module has not yet run.

Once partition headers pass validation,
[`run_modeltest_ng()`](https://beeamerino.github.io/PhyloCactus/reference/run_modeltest_ng.md)
evaluates candidate nucleotide substitution models per partition in
`ModelTest-NG` (Flouri *et al*., 2015; Darriba *et al*., 2020) under the
corrected Akaike information criterion (`AICc`; Akaike, 1974; Hurvich &
Tsai, 1989) and writes the optimal partition table consumed by
`RAxML-NG` in Modules 8 and 9.

``` r

library(PhyloCactus)

# --- SETUP: run this block first, in every session -----------------------------------------
output_dir <- "7_Phylogenetics"
dir.create(output_dir, showWarnings = FALSE)

# Get executable paths (configure these in ~/.Renviron if outside system PATH)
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
# whose concatenated sequences are identical and writes a reduced alignment; those terminals are
# absent from the tree, so `paths$analysed_phy` points at the reduced alignment when one was written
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
  cat("Reduced alignment header (taxa sites):", readLines(paths$analysed_phy, n = 1), "\n")
} else {
  cat("No reduced alignment written: RAxML-NG kept every terminal of the supermatrix.\n")
}

# Run `ModelTest-NG` to select substitution models for each partition.
# ModelTest-NG resolves its output prefix relative to the working directory, so the call is made
# from inside output_dir. resolve_run_paths() already returns absolute paths, which matters because
# when RAxML-NG applied no reduction the analysed supermatrix still lives in 6_Concatenated.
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

### Module 8: constraint tree construction and ML search

Under the partition models selected in Module 7, `RAxML-NG` searches for
the ML tree within the topological subspace permitted by a
multifurcating constraint tree. Calling
[`build_constraint_scaffold()`](https://beeamerino.github.io/PhyloCactus/reference/build_constraint_scaffold.md)
on `cactus_constraints.csv` maps each sampled species to one of 21 major
lineages and writes a Newick constraint tree that imposes 34 internal
bipartitions (`26` inside Cactaceae and `8` in the outgroup) across four
hierarchical levels.

At the group-monophyly level (`19` bipartitions), the constraint tree
collapses 14 multi-species Cactaceae groups (*Leuenbergeria*,
*Pereskia*, Cylindropuntieae, Tephrocacteae, Opuntieae, *Maihuenia*,
Cacteae, *Frailea*, *Calymmanthium*, *Copiapoa*, core Cactoideae I,
Rhipsalideae, Notocacteae and the BCT clade) into one basal polytomy
each. Five multi-species outgroup genera (*Portulaca*, *Grahamia*,
*Anacampseros*, *Talinum* and *Talinella*) are likewise collapsed into
group polytomies, while *Blossfeldia* and *Talinopsis* enter as single
terminals. Along the deep nodes of Cactaceae (`6` bipartitions), the
scaffold fixes family monophyly, the sequential grade *Leuenbergeria*,
*Pereskia*, Opuntioideae, *Maihuenia* and Cactoideae, and *Blossfeldia*
sister to the remaining Cactoideae. Within the two largest subfamilies
(`6` bipartitions), it enforces
`(Cylindropuntieae, (Tephrocacteae, Opuntieae))` in Opuntioideae and
places Cacteae sister to core Cactoideae, core Cactoideae I sister to
core Cactoideae II, and `(Rhipsalideae, (Notocacteae, BCT))` inside core
Cactoideae II. Across the outgroups (`3` bipartitions), it constrains
`(*Talinopsis*, (*Grahamia*, *Anacampseros*))` in Anacampserotaceae, the
monophyly of Talinaceae (*Talinum* plus *Talinella*), and the root
bipartition separating Talinaceae from the ACP clade.

Sequence alignments alone resolve the remaining 1,171 of the 1,205
internal bipartitions of the ML tree. Those free nodes cover the
three-family branching order inside the ACP trichotomy, the four-way
basal polytomy of core Cactoideae (*Frailea*, *Calymmanthium*,
*Copiapoa* and core Cactoideae I plus II), and every interspecific
relationship within the 19 collapsed groups. While
`cactus_constraints.csv` records only the 21 group assignments in its
`Clade` column, step 7 of
[`build_constraint_scaffold()`](https://beeamerino.github.io/PhyloCactus/reference/build_constraint_scaffold.md)
(`R/inference.R`) encodes the inter-group topology synthesized from
published trees (Hernández-Hernández *et al*., 2014; Guerrero *et al*.,
2019; Zuntini *et al*., 2024; de Vos *et al*., 2025). Two constrained
nodes remain contested among published trees. In Opuntioideae, plastome
trees place Opuntieae sister to Cylindropuntieae plus Tephrocacteae
against transcriptome topologies (Majure *et al*., 2019, 2023), while
the sisterhood of Rhipsalideae to Notocacteae plus BCT conflicts with
Amaral *et al*. (2022) and Zuntini *et al*. (2024).

Across shared terminals, the constraint tree shows minimal conflict with
the nuclear target-capture published trees evaluated in Stage 4. Of the
eleven constrained bipartitions absent from Zuntini *et al*. (2024) and
de Vos *et al*. (2025), only two contradict supported relationships
above individual terminals, specifically the monophyly of *Pereskia* and
of *Copiapoa* (each sampled by two terminals in Zuntini *et al*., 2024).
Excluding *Haageocereus fascicularis* and *Neoraimondia arequipensis*,
which occupy discordant positions in Zuntini *et al*. (2024), removes
all tribal-level conflict.

Note that Zuntini *et al*. (2024) likewise estimated their angiosperm
tree onto a constrained backbone tree sampling at most five species per
family, and their earliest divergence within Cactaceae carries equivocal
quartet frequencies (`0.346`, `0.324`, `0.330`), so it does not test
early cactus branching independently. The constrained sister
relationship between Rhipsalideae and Notocacteae plus BCT (core
Cactoideae II, after Guerrero *et al*., 2019) differs from Amaral *et
al*. (2022), where ultrafast bootstrap reaches `87` (below the `95`
threshold recommended for `IQ-TREE`; Minh *et al*., 2013; Hoang *et
al*., 2018), and from Zuntini *et al*. (2024), which groups Rhipsalideae
with *Frailea* (local posterior probability `0.58`) alongside
*Calymmanthium* and core Cactoideae I (`0.93`). Amaral *et al*. (2022)
also diverges in Opuntioideae tribal topology and the placements of
*Copiapoa* and *Calymmanthium*. To verify whether core Cactoideae II
depends solely on the scaffold, repeating the ML search on our
supermatrix with that single constraint bipartition removed still
recovered core Cactoideae II, placing Rhipsalideae (`56` terminals)
sister to BCT (`250`) plus Notocacteae (`64`).

Constrained ML tree inference runs locally via
[`calculate_ml_tree()`](https://beeamerino.github.io/PhyloCactus/reference/calculate_ml_tree.md)
or on a SLURM cluster via
[`generate_ml_search_script()`](https://beeamerino.github.io/PhyloCactus/reference/generate_ml_search_script.md)
(`RAxML-NG`; Kozlov *et al*., 2019), toggled by `run_local_ml` below.
Within a single job, `RAxML-NG` distributes independent starting trees
across parallel workers and retains the highest-likelihood topology.

Wall-clock runtime scales primarily with `n_workers`, because `RAxML-NG`
assigns `threads / workers` CPU cores and one starting tree at a time to
each worker across `ceiling(n_init_trees / workers)` sequential rounds.
A 50-tree search (`25` random and `25` parsimony) runs 50 sequential
rounds on a single worker versus two rounds across 25 workers. On an AMD
EPYC 9754 node (`25` workers, `75` threads, `3` threads per worker),
those 50 searches finished in `4,468 s` (~`75` minutes, `89.4 s` per
tree).

Leaving `n_workers = NULL` chooses a divisor of the starting-tree count
automatically so workers do not sit idle during a partial final round
(for instance, `16` workers on `50` trees require four rounds and finish
no faster than `25` workers in two full rounds). At the same time,
`min_threads_per_worker` preserves several hundred compressed site
patterns per thread so intra-worker vectorization does not saturate,
which users can benchmark on new hardware with a quick two-tree trial
(`n_init_trees = "rand{2}"`).

After the search completes,
[`calculate_rf_distances()`](https://beeamerino.github.io/PhyloCactus/reference/calculate_rf_distances.md)
computes pairwise normalized Robinson-Foulds (`RF`) distances (Robinson
& Foulds, 1981) across the 50 starting-tree optima to diagnose
likelihood-surface ruggedness. In the reference run, the 50 searches
converged on 50 distinct topologies (mean relative `RF = 0.2246`,
log-likelihoods `-132,207.2` to `-132,294.1` in `cactus_RF.raxml.log`
and `cactus_search.raxml.log`), with the highest-likelihood tree
retained as the ML tree. All 34 constrained bipartitions appear in every
search by construction. Among the 1,171 free bipartitions, exact
recovery across all 50 replicates reached `487` of `911` for clades of
`2` to `10` terminals on the smaller side, `67` of `210` for `11` to
`50` terminals, `4` of `39` for `51` to `200` terminals, and `4` of `11`
above `200` terminals.

Outgroup rooting is applied after ML optimization rather than during
tree search. Under time-reversible substitution models, likelihood
scores are invariant to root placement (Felsenstein, 1981), and
`--outgroup` in `RAxML-NG` merely formats Newick drawing order. Instead,
[`automate_treePL()`](https://beeamerino.github.io/PhyloCactus/reference/automate_treePL.md)
roots the unrooted ML tree via
[`root_on_clade()`](https://beeamerino.github.io/PhyloCactus/reference/root_on_clade.md)
before dating, a critical step because `treePL` locates calibrated nodes
by the most recent common ancestor (MRCA) of their declared terminal
sets.

Outgroup rooting must target the entire sister family rather than a
single species. When the root is placed on one terminal, its remaining
family members fall on the ingroup side, the outgroup family becomes
paraphyletic, and its crown node collapses onto the global tree root. To
prevent that bug,
[`resolve_rooting_outgroup()`](https://beeamerino.github.io/PhyloCactus/reference/resolve_rooting_outgroup.md)
gathers all matching terminals (`8` sampled *Talinum* and *Talinella*
species in Talinaceae) and
[`root_on_clade()`](https://beeamerino.github.io/PhyloCactus/reference/root_on_clade.md)
bisects their shared stem edge, halting with an error if they fail to
form a clade. Direct calls to
[`ape::root()`](https://rdrr.io/pkg/ape/man/root.html) are avoided
because `RAxML-NG` exports unrooted basal trifurcations across which
multi-branch outgroup clades are misparsed by
[`ape::root()`](https://rdrr.io/pkg/ape/man/root.html).

With Talinaceae as the outgroup, the root falls on the ACP stem so the
ACP crown becomes an internal node. Likelihood search can then test the
three-family branching order directly rather than forcing it through
Portulacaceae rooting (Arakaki *et al*., 2011; Ramírez-Barahona *et
al*., 2020; Zuntini *et al*., 2024). Eighteen of the 28 outgroup
terminals carry a single locus across five of the 13 partitions
(Tutorial 1), yet the constraint tree fixes monophyly for each of the
four families individually without pre-ordering the ACP crown. Sequence
alignments alone therefore recover Anacampserotaceae sister to
Portulacaceae (`FBP 81`, unconstrained).

``` r

# Module 8 needs the outputs of Module 7. Asking for them by name turns a missing input into an
# error that says which module has not run yet, instead of a missing object after a restart.
paths <- resolve_run_paths(output_dir, run_prefix, supermatrix_file,
                           require = c("analysed_phy", "best_models"))

# Assemble taxonomic classifications into a constraint tree scaffold
build_constraint_scaffold(
  alignment_path = paths$analysed_phy,
  constraints_csv_path = system.file("extdata", "cactus_constraints.csv", package = "PhyloCactus"),
  output_dir = output_dir,
  prefix = run_prefix
)

# Execute the constrained ML search with `RAxML-NG`, either on this machine or as a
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

# Calculate Robinson-Foulds distance among independent ML search optima
cat("Calculating distances among ML search trees...\n")
rf_dist <- calculate_rf_distances(
  raxml_bin_path = raxml_path,
  ml_trees_file = paths$ml_trees,
  output_dir = output_dir
)
```

### Module 9: bootstrap proportions and temporal replicates

Non-parametric bootstrapping quantifies how consistently each
unconstrained bipartition of the ML tree reappears when alignment
columns are resampled with replacement. Module 9 executes constrained
bootstrap replicates under the Module 7 partition models via
[`run_local_bootstraps()`](https://beeamerino.github.io/PhyloCactus/reference/run_local_bootstraps.md)
or SLURM job arrays generated by
[`generate_bootstrap_script()`](https://beeamerino.github.io/PhyloCactus/reference/generate_bootstrap_script.md).
Completed replicate batches are merged with
[`collect_bootstraps()`](https://beeamerino.github.io/PhyloCactus/reference/collect_bootstraps.md)
and checked for replicate sufficiency via
[`check_bs_convergence()`](https://beeamerino.github.io/PhyloCactus/reference/check_bs_convergence.md)
under the `autoMRE` criterion (`bs_cutoff = 0.03` on `FBP`; Pattengale
*et al*., 2010), which converged at 550 of 1,000 replicates in the
reference run.

In R,
[`map_branch_supports()`](https://beeamerino.github.io/PhyloCactus/reference/map_branch_supports.md)
projects `FBP` onto the ML tree as the primary support measure alongside
transfer bootstrap expectation (`TBE`; Lemoine *et al*., 2018) as a
secondary summary. While `FBP` matches bipartition frequencies reported
in published trees of Cactaceae (Arakaki *et al*., 2011;
Hernández-Hernández *et al*., 2014), `TBE` dampens rogue-terminal
instability in sparse supermatrices at the cost of elevated scores on
deep clades. Across the 39 unconstrained clades of 51 to 200 terminals
in the ML tree, median `FBP` is `8` (`%`) whereas median `TBE` reaches
`0.930`. Biologically, concatenated `FBP` measures site-sampling
stability conditional on the 11-plastid plus 2-nuclear supermatrix
rather than locus-by-locus gene-tree agreement. Under rapid
diversification with incomplete lineage sorting (Kubatko & Degnan,
2007), hybridization or plastid capture, high concatenated `FBP` can
reflect a coherent plastome genealogy that diverges from nuclear
coalescent species trees (Zuntini *et al*., 2024; de Vos *et al*.,
2025).

The 34 bipartitions imposed by the constraint tree
(`cactus_constraints.tree`) appear in every replicate by construction
and carry a nominal label of `100`. Because that number reflects the
input constraint rather than empirical support from sequence alignments,
publication figures and tables classify those 34 nodes separately
(`Fixed by constraint tree`) and never report them as empirical
`FBP = 100`.

Outside the 34 constrained nodes, several intermediate and deep nodes
remain weakly supported (`median FBP = 8` across clades of `51` to `200`
terminals) because `76.9%` of supermatrix cells are unsampled. Among the
1,208 terminals, 214 are sampled for only a single locus, and their
immediate parent nodes show median `FBP = 49.5` compared with `58` for
multi-locus terminals. When collapsed below `FBP 70`, those weakly
supported nodes form soft polytomies caused by insufficient substitution
signal rather than hard polytomies of simultaneous speciation. Dense
multi-locus nuclear sampling rather than sparse GenBank concatenation is
needed to test whether the rapid basal radiations inferred by de Vos *et
al*. (2025) across Cactaceae, Opuntioideae, Cactoideae *s.s.* and
Cereeae approach hard polytomies.

#### Temporal bootstrap replicates for divergence time estimation

To propagate branch-length variance into divergence-time confidence
intervals without altering node identity, Module 9 generates a second
bootstrap ensemble following Maurin (2020). In
[`calculate_temporal_bootstraps()`](https://beeamerino.github.io/PhyloCactus/reference/calculate_temporal_bootstraps.md)
(or its cluster counterpart
[`generate_temporal_bootstrap_script()`](https://beeamerino.github.io/PhyloCactus/reference/generate_temporal_bootstrap_script.md)),
alignment sites are resampled while holding the tree topology fixed to
the ML tree so `RAxML-NG` re-optimizes branch lengths alone on every
replicate.

In the October 2026 reference run, 500 temporal bootstrap replicates
were optimized on the cluster with `RAxML-NG` `1.2.2-master` under its
default `NR-FAST` branch-length optimizer (`cactus_temporal.raxml.log`).
Beginning in `PhyloCactus` `0.5.5`,
[`generate_temporal_bootstrap_script()`](https://beeamerino.github.io/PhyloCactus/reference/generate_temporal_bootstrap_script.md)
defaults to `nr_safe` to match
[`calculate_temporal_bootstraps()`](https://beeamerino.github.io/PhyloCactus/reference/calculate_temporal_bootstraps.md);
the calls below pass `blopt = "nr_fast"` explicitly to reproduce the
archived reference run.

Because topology is locked across all temporal replicates, their
resulting chronograms capture branch-length substitution uncertainty
conditional on the ML tree and exclude topological uncertainty (which is
quantified separately by the standard `FBP` replicates above) as well as
secondary calibration prior uncertainty.

``` r

# -------------------------------------------------------------
# Estimate Bootstrap Replicates
# -------------------------------------------------------------
# Resuming here after a restart: run the SETUP block of Module 7, then continue from this line.
paths <- resolve_run_paths(output_dir, run_prefix, supermatrix_file,
                           require = c("analysed_phy", "best_models",
                                       "constraint_tree"))

# `RAxML-NG` supports running Bootstraps either locally or via HPC array chunks.
# Set run_local_bs to TRUE to run them now on your machine,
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
cat("\n2. Collecting bootstrap replicates...\n")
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
# Map Bootstrap proportions onto Best Tree (FBP Primary, TBE Secondary)
# -------------------------------------------------------------
cat("\nMapping bootstrap proportions onto the best tree...\n")

# Primary metric: FBP (comparable with published literature)
support_tree <- map_branch_supports(
  raxml_bin = raxml_path,
  best_tree = paths$best_tree,
  bootstraps_file = paths$all_bootstraps,
  metric = "fbp",
  output_dir = output_dir,
  prefix = paste0(run_prefix, "_support")
)
cat("   Primary FBP tree generated at:", support_tree, "\n")

# Secondary metric: TBE (complementary missing-data assessment)
support_tree_tbe <- map_branch_supports(
  raxml_bin = raxml_path,
  best_tree = paths$best_tree,
  bootstraps_file = paths$all_bootstraps,
  metric = "tbe",
  output_dir = output_dir,
  prefix = paste0(run_prefix, "_support_tbe")
)
cat("   Secondary TBE tree generated at:", support_tree_tbe, "\n")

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

Full Bayesian relaxed-clock dating does not scale tractably across a
1,208-terminal, 13-partition supermatrix and 100 bootstrap replicates,
so Module 10 estimates divergence times by penalized likelihood in
`treePL` (Sanderson, 2002; Smith & O’Meara, 2012), accommodating
branch-specific rate variation while penalizing abrupt
parent-to-daughter rate jumps.

Node age constraints are read from `calibrations_bounds.csv` in
`inst/extdata`. Each row defines a target clade by taxon membership
(`column` and semicolon-separated `value`), records whether the bound
applies to a `stem` or `crown` node (`node_type`), and stores its `min`
and `max` ages alongside the source citation. Because `treePL`
identifies calibrated nodes solely from the MRCA of the terminals passed
in `mrca =`, exact terminal resolution rather than row naming determines
where every constraint lands.

Stem and crown nodes must remain distinct to prevent systematic age
inflation. A clade’s crown node (the earliest divergence among its
extant sampled lineages) is always younger than its stem node (its
divergence from its sister clade). When a published stem age is placed
on a crown MRCA, that crown and every descendant divergence shift
backward in time by construction.

No calibration is placed inside Cactaceae because no fossil can be
assigned unambiguously to an internal cactus clade (Ramírez-Arriaga *et
al*., 2026); published crown estimates for Opuntioideae, Cactoideae
after the divergence of *Blossfeldia*, and Cacteae from
Hernández-Hernández *et al*. (2014) remain in `calibrations_bounds.csv`
with `used_in_analysis = FALSE` strictly as external comparison
benchmarks. Instead, the temporal scale of the chronogram is anchored by
one fixed secondary age (`min = max`) on `ACP_root`, the crown node
uniting Anacampserotaceae, Cactaceae and Portulacaceae, evaluated across
three published calibration schemes
([`evaluate_calibration_schemes()`](https://beeamerino.github.io/PhyloCactus/reference/evaluate_calibration_schemes.md)).

Scheme 1 sets `ACP_root` to `53.22 Ma` (`used_in_analysis = TRUE`, the
distributed reference chronogram), matching the stem age of Cactaceae on
the `treePL`-dated Angiosperms353 young chronogram of Zuntini *et al*.
(2024, Supplementary Table 3, `117` Cactaceae terminals). Scheme 2 sets
`ACP_root` to `41.82 Ma`, matching the `BEAST` stem age of Portulacaceae
on the `RC_complete` chronogram of Ramírez-Barahona *et al*. (2020,
`Data4_Ages.xlsx`, column `Stem_BEAST`), where Cactaceae is sister to
Anacampserotaceae. Scheme 3 sets `ACP_root` to `37.0 Ma`, the point
estimate reported for the ACP crown by Arakaki *et al*. (2011, Table S4,
applied without its `31.90` to `42.10 Ma` `mean +/- 1.96 SD` interval).

Scheme 1 is the primary reference configuration because Zuntini *et al*.
(2024) recovers our `(Cactaceae, (Anacampserotaceae, Portulacaceae))`
branching order whereas Ramírez-Barahona *et al*. (2020) groups
Cactaceae with Anacampserotaceae. When benchmarked against six
independent published node intervals outside the three calibration
sources, namely four internal cactus crowns from Hernández-Hernández *et
al*. (2014; Cactaceae, Cactoideae without *Blossfeldia*, Cacteae and
Opuntioideae) and two outer nodes from Wu *et al*. (2026; the
Cactaceae-Portulacaceae ancestor and the root), Scheme 1 falls inside
five of the six intervals (`1.2` to `1.4` times their point estimates),
while Schemes 2 and 3 fall inside all six.

Because each scheme fixes a single point age on `ACP_root`, all
downstream node ages are conditional on that anchor and omit the
posterior credible interval of the donor study. The table below reports
point ages (Ma) on the chronogram of each scheme dated at smoothing
$`\lambda = 10^{-5}`$, followed in parentheses by the `2.5` and `97.5`
percentiles across the 100 dated temporal bootstrap replicates.

| Node | Scheme 1 (53.22 Ma) | Scheme 2 (41.82 Ma) | Scheme 3 (37.0 Ma) |
|----|----|----|----|
| Root (ACPT crown) | 58.10 (55.15 to 60.03) | 45.53 (43.28 to 49.57) | 40.45 (38.29 to 42.08) |
| Cactaceae crown | 27.33 (23.51 to 30.37) | 23.16 (18.63 to 25.19) | 20.71 (16.54 to 23.41) |
| Cacteae plus core Cactoideae (Cactoideae without *Blossfeldia*) | 21.54 (18.99 to 23.14) | 17.90 (15.13 to 19.26) | 16.42 (13.60 to 17.97) |
| Cacteae crown | 16.77 (14.54 to 18.66) | 13.76 (11.48 to 15.09) | 12.81 (10.61 to 14.15) |
| Opuntioideae crown | 12.97 (11.25 to 14.81) | 10.71 (8.80 to 11.85) | 9.51 (7.91 to 10.98) |

In
[`automate_treePL()`](https://beeamerino.github.io/PhyloCactus/reference/automate_treePL.md),
the wrapper roots and rescales the ML tree, then runs `treePL` priming
and random-subsample cross-validation to select optimizer settings and
the rate-smoothing penalty. After dating the ML tree, it applies those
selected parameters unchanged across `num_bs = 100` randomly sampled
temporal replicates (`seed = 79992967`, or all 500 replicates when
`num_bs = NULL`). Per-replicate cross-validation across hundreds of
1,208-terminal trees is computationally prohibitive (Maurin, 2020), so
the resulting bootstrap age intervals hold the smoothing penalty fixed
at the ML optimum.

Because `treePL` enforces a floor of one expected substitution across
the analysed alignment, it clamped 563 branches of the reference ML tree
(`300` terminal branches) to `0.0072992701` in rescaled units
(`100 / 13,700` sites, logged in `cv_ML_tree.log`). Those clamped
near-zero branches occur primarily on identical or nearly identical
composite terminals and therefore receive small positive durations in
the chronogram whose local effect on terminal-adjacent ages remains
unmeasured.

Module 10
([`automate_treePL()`](https://beeamerino.github.io/PhyloCactus/reference/automate_treePL.md))
is the longest step executed on a local workstation without a cluster
scheduler to report completion. Setting `notify_email <- TRUE` in the
`SETUP` block instructs
[`automate_treePL()`](https://beeamerino.github.io/PhyloCactus/reference/automate_treePL.md)
to dispatch a summary email via
[`send_run_notification()`](https://beeamerino.github.io/PhyloCactus/reference/send_run_notification.md)
containing exit status, wall-clock timings, output paths and any R error
message. Email delivery requires `MY_EMAIL` in `~/.Renviron` together
with a `blastula` SMTP credentials file whose path `PhyloCactus`
forwards to `blastula` without reading; failed mail attempts print a
console warning without aborting the dating run.

#### Summarizing dated temporal bootstrap replicates

Following Maurin (2020), the 100 dated temporal bootstrap chronograms
are summarized outside R with `TreeAnnotator` (`BEAST` 2.7; Heled &
Bouckaert, 2013; Bouckaert *et al*., 2019) using `0%` burn-in, mean node
heights and the maximum clade credibility target option
(`-burnin 0 -height mean -topology MCC`). Because all 100 temporal
replicates share the identical ML tree topology, target-tree selection
never alters branching order and `TreeAnnotator` simply aggregates the
empirical age distribution at every node.

``` bash
treeannotator -burnin 0 -height mean -topology MCC 8_Dating/Zuntini2024_young/bsTree_treePL.tree 8_Dating/Zuntini2024_young/dated_summary_hpd.tree
```

On the 100 dated replicates of Scheme 1, `TreeAnnotator` writes the
bundled reference chronogram (`phylocactus_chronogram_hpd.tree`, `2,415`
total nodes and terminals) with replicate mean node heights. Each node’s
`height_0.95_HPD` annotation stores the shortest interval containing
`95%` of the bootstrap replicate ages, which is a frequentist bootstrap
confidence interval rather than a Bayesian posterior interval despite
`TreeAnnotator`’s `HPD` tag. Notice in the `TreeAnnotator` summary table
below that the `6.44 Myr` shift in the Cactaceae crown mean across
Schemes 1 to 3 (`26.60`, `21.74` and `20.16 Ma`) exceeds the `6.06 Myr`
within-scheme bootstrap interval under Scheme 1 (`22.87` to `28.93 Ma`).

| Node | Scheme 1 (53.22 Ma) | Scheme 2 (41.82 Ma) | Scheme 3 (37.0 Ma) |
|----|----|----|----|
| Root (ACPT crown) | 57.47 (54.96 to 59.39) | 45.36 (43.21 to 48.39) | 39.97 (38.26 to 41.82) |
| Cactaceae crown | 26.60 (22.87 to 28.93) | 21.74 (18.44 to 24.80) | 20.16 (16.74 to 23.53) |
| Cacteae plus core Cactoideae (Cactoideae without *Blossfeldia*) | 21.12 (19.10 to 23.15) | 17.13 (15.28 to 19.31) | 15.62 (13.91 to 18.04) |
| Cacteae crown | 16.57 (14.85 to 18.76) | 13.28 (11.45 to 14.83) | 12.06 (10.58 to 14.01) |
| Opuntioideae crown | 12.88 (11.44 to 14.88) | 10.30 (8.72 to 11.69) | 9.28 (8.07 to 10.98) |

#### Selecting the rate-smoothing parameter

In penalized-likelihood dating, the smoothing parameter ($`\lambda`$)
controls the roughness penalty trading off branch-length likelihood fit
against parent-daughter rate autocorrelation (Sanderson, 2002),
approaching free branch-specific rates as $`\lambda \to 0`$ and a strict
molecular clock as $`\lambda \to \infty`$. Inside
[`automate_treePL()`](https://beeamerino.github.io/PhyloCactus/reference/automate_treePL.md),
[`run_treePL_cv()`](https://beeamerino.github.io/PhyloCactus/reference/run_treePL_cv.md)
runs random-subsample cross-validation (`randomcv`; Maurin, 2020) across
one value per order of magnitude from $`10^3`$ down to $`10^{-14}`$ and
classifies the resulting $`\chi^2`$ prediction-error profile into one of
three diagnostic shapes.

An interior minimum occurs when $`\chi^2`$ drops and rises again inside
the tested grid, allowing the tree to be dated unambiguously at the
lowest-error $`\lambda`$. An edge minimum occurs when the lowest
$`\chi^2`$ sits at the boundary of the grid while error is still
falling, requiring `cvstop` to be extended further before ages are
interpreted (Maurin, 2020). A plateau occurs when $`\chi^2`$ flattens
across several small $`\lambda`$ orders of magnitude that fit the
subsamples almost equally well, in which case node-age sensitivity
should be inspected across the plateau with
[`report_smoothing_sensitivity()`](https://beeamerino.github.io/PhyloCactus/reference/report_smoothing_sensitivity.md).

Individual `randomcv` subsamples occasionally suffer numerical spikes at
intermediate smoothing values ($`10^{-1}`$ to $`10^{-7}`$) while
behaving normally at smaller $`\lambda`$, artificially tilting the raw
summed $`\chi^2`$ curve toward the bottom of the grid. In Scheme 1 of
the reference run, subsample 4 added `18` to `31` times the median
subsample increment across $`10^{-2}`$ to $`10^{-7}`$. To prevent single
anomalous subsamples from dominating selection,
[`run_treePL_cv()`](https://beeamerino.github.io/PhyloCactus/reference/run_treePL_cv.md)
excludes any subsample that fails or exceeds `cv_outlier_factor = 5`
times the median increment at $`\lambda \le 0.1`$, logs both raw and
filtered curves to `cv_<label>_selection.csv` and
`cv_<label>_selection.txt`, and allows unfiltered selection via
`cv_outlier_factor = NULL`. Once dating and sensitivity checks complete,
proceed to [Tutorial 3: Visualization and metadata
integration](https://beeamerino.github.io/PhyloCactus/articles/tutorial-3-cactus-phylogeny-visualization.html)
to combine the ML tree and chronogram with IUCN Red List assessments.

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

# `numsites` must be the length of the alignment RAxML-NG actually analysed, not a rounded figure.
# treePL uses it to convert branch lengths into expected substitution counts, so it is read from
# the header of the alignment Module 7 reported as analysed. `paths$analysed_phy` already resolves to
# the reduced PHYLIP when terminals were collapsed and to the supermatrix when they were not.
phy_header <- strsplit(trimws(readLines(paths$analysed_phy, n = 1)), "\\s+")[[1]]
num_sites <- as.integer(phy_header[2])
cat("   Alignment analysed:", paths$analysed_phy, "-", phy_header[1], "taxa x", num_sites, "sites\n")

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
# ancestor to be older than each of its descendants.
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

# Node-identity assertions:
#   1. The rooting clade is monophyletic.
#   2. ACP_root resolves to an internal node that is NOT the root.
#   3. ACP_root is monophyletic.
stopifnot(ape::is.monophyletic(rooted_ml, grep("^(Talinum|Talinella)_", tip_labels, value = TRUE)))
acp_tips <- tips_for("Family", "Cactaceae;Anacampserotaceae;Portulacaceae")
stopifnot(ape::getMRCA(rooted_ml, acp_tips) != root_node)
stopifnot(ape::is.monophyletic(rooted_ml, acp_tips))

# The resolution of the ACPT quartet is estimated by this run, so it is reported and not asserted.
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

# `num_sites` here is the true length of the analysed supermatrix. `automate_treePL()` rescales
# branch lengths and divides this value by the same factor before handing a copy to `treePL`.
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
cat("\nRunning automated `treePL` wrapper script over ML tree and bootstrap replicates...\n")

# Priming, cross-validation and dating follow the protocol of Maurin (2020, arXiv:2008.07054) and
# run through run_treePL_cv(). Priming is repeated with consecutive seeds from the seed of the run
# (0.5.5; up to 0.5.4 every repeat had the same seed and gave the same parameters), and the
# priming parameters are the lowest of the repeats,
# cross-validation uses `randomcv`, and the smoothing grid runs from 1e+03 to 1e-14, one value per
# order of magnitude.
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
  cat("     - Number of terminals:", length(ml_chronogram$tip.label), "\n")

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
cv_file <- file.path(dating_dir, "auto_results", "ML_tree", "cv_ML_tree_selection.csv")
if (file.exists(cv_file)) {
  cv_tab <- read.csv(cv_file)
  print(cv_tab[order(cv_tab$smoothing), ], row.names = FALSE)
}

# 5. Smoothing sensitivity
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

#### Comparing secondary calibration schemes across `ACP_root`

Calling
[`evaluate_calibration_schemes()`](https://beeamerino.github.io/PhyloCactus/reference/evaluate_calibration_schemes.md)
dates any remaining secondary calibration schemes declared in
`calibrations_bounds.csv` (`Zuntini2024_young` at `53.22 Ma`,
`RamirezBarahona2020` at `41.82 Ma` and `Arakaki2011` at `37.0 Ma`) or
reuses existing `BestTree_treePL.tree` and `bsTree_treePL.tree`
chronograms when `overwrite = FALSE`. Across all three folders under
`8_Dating/`, the function extracts maximum-likelihood ages, `2.5` and
`97.5` replicate quantiles, and (when `dated_summary_hpd.tree` from
`TreeAnnotator` is present) mean node heights and `95%` intervals across
the root and the crowns of Cactaceae, Cactoideae without *Blossfeldia*,
Cacteae and Opuntioideae, and writes
`8_Dating/TABLE_ages_calibration_schemes.csv`.

Because penalized likelihood penalizes parent-to-daughter rate jumps
through a non-scale-invariant roughness term, node ages across the three
fixed `ACP_root` anchors are near-proportional rescalings rather than
exact scalar multiples. As an independent paleobotanical check,
tricolpate fossil pollen recovered from `15.6 Ma` evaporites of the
Tehuacán Formation by Ramírez-Arriaga *et al*. (2026) and compared with
*Cephalocereus* and *Mammillaria* implies an exploratory minimum of
`15.6 Ma` on `Cactoideae_without_Blossfeldia_crown` (the most recent
common ancestor uniting Pachycereeae and Cacteae on this topology); all
three schemes return that crown at or above `15.6 Ma` (`21.54`, `17.90`
and `16.42 Ma` on the maximum-likelihood chronograms; `21.12`, `17.13`
and `15.62 Ma` in `TreeAnnotator` replicate means).

``` r

# 6. Compare all three secondary calibration schemes on ACP_root
scheme_ages <- evaluate_calibration_schemes(
  output_dir = output_dir,
  run_prefix = run_prefix,
  supermatrix_file = supermatrix_file,
  dating_dir = "8_Dating",
  scheme_dirs = scheme_dirs,
  treepl_bin = treepl_path,
  num_bs = 100L,
  seed = 79992967L
)
print(scheme_ages)
```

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
- Kubatko & Degnan, 2007. Inconsistency of phylogenetic estimates from
  concatenated data under coalescence. *Systematic Biology*, 56(1),
  17–24. <https://doi.org/10.1080/10635150601146041>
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
