# -------------------------------------------------------------
# PhyloCactus 0.5.10: Tutorial 2 - Stage 2, Modules 7 to 10: Inference and Dating
# -------------------------------------------------------------
# This script covers Modules 7 to 10: substitution models, maximum-likelihood (ML) search,
# bootstrap proportions and treePL dating.
#
# RESUMING AT A LATER MODULE. The modules are long, and a full run spans several sessions. Every
# module below therefore begins by calling resolve_run_paths(), which reconstructs the absolute
# path of every file of the run from output_dir and run_prefix instead of relying on variables
# left in the session. Run this SETUP block, then jump to whichever module you need: nothing
# carries over in memory, so nothing breaks with "object not found" after a restart.
# -------------------------------------------------------------
library(PhyloCactus)

# -------------------------------------------------------------
# SETUP (run this block first, in every session)
# -------------------------------------------------------------
tutorial_dir <- "~/Desktop/PhyloCactus_Tutorial"
setwd(tutorial_dir)

output_dir <- "7_Phylogenetics"
dir.create(output_dir, showWarnings = FALSE)

# Every file of the run carries this prefix, so the run is renamed by changing one value.
run_prefix <- "cactus"

# Where Module 6 left the concatenated supermatrix.
supermatrix_file <- "6_Concatenated/concatenated_alignments/ALIGNMENT_supermatrix.phy"
partition_file   <- "6_Concatenated/concatenated_alignments/PARTITION_raxml_style.txt"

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

# -------------------------------------------------------------
# Rooting terminals, declared once and reused by every step that needs them.
# -------------------------------------------------------------
# Rooting is imposed after the search, not during it. RAxML-NG returns an unrooted topology and
# --outgroup only places the named terminals first in the output; the root is set later by
# automate_treePL() with root_on_clade(). What the choice controls is which edge the root sits on,
# and that governs which groups are monophyletic, which nodes exist, and where each calibration
# lands, since treePL addresses nodes by the MRCA of the terminals declared for them.
#
# Root on the whole outgroup clade. Naming a single terminal places
# the root INSIDE the clade: the remaining terminals of that lineage fall on the ingroup side, the
# lineage is left paraphyletic, and its crown node collapses onto the root. Any calibration
# addressed by the MRCA of that lineage then lands on the root instead of its intended node.
#
# Occupancy of the rooting terminals can be checked:
# a rooting clade whose terminals are all sparsely sampled yields a poorly supported root.
#
#   s <- read.csv("6_Concatenated/final_tables/TABLE_final_species_alignment_summary.csv")
#   s <- s[s$species_class == "outgroup", c("species", "retained_markers", "pct_markers")]
#   head(s[order(-s$retained_markers), ])
#
# Rooting on Portulacaceae with only three families sampled would impose the grouping of Cactaceae
# with Anacampserotaceae: no fourth lineage would allow another resolution. The relationship is
# open in the literature. Ramirez-Barahona et al. (2020) recover Cactaceae with Anacampserotaceae;
# Zuntini et al. (2024) recover Anacampserotaceae with Portulacaceae, with a quartet support of 0.47
# against 0.33 for an alternative; de Vos et al. (2025) describe the region as a zone of gene tree
# conflict. Sampling Talinaceae supplies the fourth lineage, places the root outside the ACP clade,
# and leaves the three resolutions to the likelihood. It also gives ACP_root a parent branch, so that
# its age is identifiable. build_constraint_scaffold() places the four families in a basal polytomy
# for the same reason.
#
# Sensitivity check (optional): re-root on Portulacaceae, repeat the dating, and compare the deep
# topology and the root age against the Talinaceae-rooted result.
#
#   por_tips <- grep("^Portulaca_", tr$tip.label, value = TRUE)
#   tr_alt   <- root_on_clade(tr, por_tips)
#
# Taxon names are read from the first field of each PHYLIP record. Adapt `pattern` to the outgroup
# lineage sampled in your own dataset.
supermatrix_taxa <- sub("\\s.*$", "", readLines(supermatrix_file)[-1])
rooting_outgroup <- resolve_rooting_outgroup(supermatrix_taxa[nzchar(supermatrix_taxa)],
                                             pattern = "^(Talinum|Talinella)_")
cat("Rooting on", length(rooting_outgroup), "terminals:",
    paste(rooting_outgroup, collapse = ", "), "\n")

# -------------------------------------------------------------
# Module 7: preprocess and substitution models
# -------------------------------------------------------------
# Preprocess partitions before substitution checks.
# model_handling = "force_dna" writes the datatype token DNA into the model field. RAxML-NG expands
# a bare DNA token into its own default (GTR+FC+G4m+B) and writes that expansion into the reduced
# partition file; handing that to ModelTest-NG would both pre-empt the model selection ModelTest-NG
# exists to perform and crash its partition parser.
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
# whose concatenated sequences are identical and writes a reduced matrix; those terminals are not
# analysed and will be absent from the tree, so paths$analysed_phy points at the reduced matrix when
# one was written and at the supermatrix when it was not.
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

# Run ModelTest-NG to select substitution models for each partition.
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
setwd(tutorial_dir) # return to original working directory

# -------------------------------------------------------------
# Module 8: constraint trees and maximum likelihood search
# -------------------------------------------------------------
# Module 8 needs the outputs of Module 7. Asking for them by name turns a missing input into an
# error that says which module has not run yet.
paths <- resolve_run_paths(output_dir, run_prefix, supermatrix_file,
                           require = c("analysed_phy", "best_models"))

# Assemble taxonomic classifications into a constraint scaffold
build_constraint_scaffold(
  alignment_path = paths$analysed_phy,
  constraints_csv_path = system.file("extdata", "cactus_constraints.csv", package = "PhyloCactus"),
  output_dir = output_dir,
  prefix = run_prefix
)

# -------------------------------------------------------------
# Execute the constrained maximum-likelihood search
# -------------------------------------------------------------
# RAxML-NG can run the search either on this machine or as a SLURM job on an HPC allocation.
# Set run_local_ml to TRUE to search now, or FALSE to write a batch script to submit on the cluster.
run_local_ml <- FALSE

# Starting trees, declared once so the local run and the cluster script search the same space.
ml_start_trees <- "rand{25},pars{25}"

if (run_local_ml) {
  # n_workers = NULL derives the worker count from threads and the starting tree count. Wall-clock
  # is governed by how many sequential rounds each worker runs, ceiling(n_trees / workers), not by
  # the thread count alone: leaving n_workers at 1 puts each of the 50 starting trees in its own
  # round, which is the single largest avoidable cost in this stage.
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
  cat("When the job finishes, sync results back and re-run from the Module 9 block below.\n")
}

# Re-resolve now that Module 8 has written its outputs. resolve_run_paths() finds the best tree in
# ml_search/ when the search ran on the cluster and in the run root when it ran locally, so the
# steps below are identical either way.
paths <- resolve_run_paths(output_dir, run_prefix, supermatrix_file)

# Calculate Robinson-Foulds distance among maximum-likelihood trees
cat("Calculating distances among maximum-likelihood trees...\n")
rf_dist <- calculate_rf_distances(
  raxml_bin_path = raxml_path,
  ml_trees_file = paths$ml_trees,
  output_dir = output_dir
)

# -------------------------------------------------------------
# Module 9: bootstrap proportions and temporal replicates
# -------------------------------------------------------------
# Resuming here after a restart: run the SETUP block above, then continue from this line.
paths <- resolve_run_paths(output_dir, run_prefix, supermatrix_file,
                           require = c("analysed_phy", "best_models",
                                       "constraint_tree"))

# RAxML-NG supports running Bootstraps either locally or via HPC array chunks.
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

# -------------------------------------------------------------------------
# Collect Bootstrap Replicates
# -------------------------------------------------------------------------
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

# -------------------------------------------------------------------------
# Check Bootstrap Convergence
# -------------------------------------------------------------------------
# autoMRE bootstopping criterion evaluated under FBP (Felsenstein's Bootstrap Proportions),
# the standard metric comparable across the systematic literature of Cactaceae.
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

# -------------------------------------------------------------------------
# Map Bootstrap supports onto Best Tree (FBP Primary, TBE Secondary)
# -------------------------------------------------------------------------
# EDITORIAL & METHODOLOGICAL NOTE:
# 1. Primary metric: Felsenstein's Bootstrap Proportions (FBP). This is the canonical metric
#    reported across published Cactaceae phylogenies (e.g. Hernandez-Hernandez et al. 2014,
#    Arakaki et al. 2011). TBE is higher than FBP on large clades: on the 1171 unconstrained nodes
#    the medians are FBP 45 and TBE 0.7725, and on the 39 clades of 51 to 200 terminals FBP 8 and
#    TBE 0.930 (FBP in percent, as the tree labels it; TBE as a proportion).
# 2. Secondary metric: Transfer Bootstrap Expectation (TBE; Lemoine et al. 2018), retained as a
#    complementary assessment of stability in supermatrices with missing data.
# 3. Constrained nodes warning: The 34 nodes enforced by cactus_constraints.tree exhibit a support of 100
#    by construction. Do not report empirical bootstrap values for constrained nodes.
cat("\n4. Mapping bootstrap supports onto the best tree...\n")

# Primary: FBP support (written to paths$support_tree: cactus_support.raxml.support)
support_tree <- map_branch_supports(
  raxml_bin = raxml_path,
  best_tree = paths$best_tree,
  bootstraps_file = paths$all_bootstraps,
  metric = "fbp",
  output_dir = output_dir,
  prefix = paste0(run_prefix, "_support")
)
cat("   Primary FBP support tree generated at:", support_tree, "\n")

# Secondary: TBE support (written to cactus_support_tbe.raxml.support)
support_tree_tbe <- map_branch_supports(
  raxml_bin = raxml_path,
  best_tree = paths$best_tree,
  bootstraps_file = paths$all_bootstraps,
  metric = "tbe",
  output_dir = output_dir,
  prefix = paste0(run_prefix, "_support_tbe")
)
cat("   Secondary TBE support tree generated at:", support_tree_tbe, "\n")

# -------------------------------------------------------------------------
# Audit Free-Node Support by Clade Size and Genus-Level Monophyly
# -------------------------------------------------------------------------
# Export the free-node FBP and TBE summary stratified by clade size (excluding the 34 nodes
# imposed by cactus_constraints.tree) and the genus-level monophyly audit on the rooted ML tree.
cat("\n5. Auditing free-node bootstrap support and genus-level monophyly...\n")
paths <- resolve_run_paths(output_dir, run_prefix, supermatrix_file)

fbp_audit_tree <- paths$support_tree
if (!file.exists(fbp_audit_tree)) {
  fbp_alt <- file.path(output_dir, paste0(run_prefix, "_support_fbp.raxml.support"))
  fbp_audit_tree <- if (file.exists(fbp_alt)) {
    fbp_alt
  } else {
    system.file("extdata", "phylocactus_ml_tree.tree", package = "PhyloCactus")
  }
}
constraint_audit_tree <- if (file.exists(paths$constraint_tree)) {
  paths$constraint_tree
} else {
  system.file("extdata", "phylocactus_constraint_tree.tree", package = "PhyloCactus")
}
tbe_audit_tree <- if (file.exists(paths$support_tree_tbe)) paths$support_tree_tbe else NULL

free_node_support <- summarise_free_node_support(
  tree            = fbp_audit_tree,
  constraint_tree = constraint_audit_tree,
  tbe_tree        = tbe_audit_tree
)
free_support_csv <- file.path(output_dir, "TABLE_free_node_support_by_clade_size.csv")
utils::write.csv(free_node_support, free_support_csv, row.names = FALSE)
cat("   Free-node support summary written to:", free_support_csv, "\n")
print(free_node_support, row.names = FALSE)

species_summary_csv <- file.path("6_Concatenated", "final_tables", "TABLE_final_species_alignment_summary.csv")
single_locus_sp <- if (file.exists(species_summary_csv)) {
  sp_sum <- utils::read.csv(species_summary_csv, stringsAsFactors = FALSE)
  sp_sum$species[sp_sum$retained_markers == 1L]
} else {
  character(0)
}

nonmono_genera <- audit_nonmonophyletic_genera(
  tree                 = fbp_audit_tree,
  constraint_tree      = constraint_audit_tree,
  single_locus_species = single_locus_sp
)
nonmono_csv <- file.path(output_dir, "TABLE_nonmonophyletic_genera.csv")
utils::write.csv(nonmono_genera, nonmono_csv, row.names = FALSE)
cat("   Non-monophyletic genera audit written to:", nonmono_csv, "(", nrow(nonmono_genera), "genera )\n")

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

# -------------------------------------------------------------
# Module 10: estimating divergence times via penalized likelihood
# -------------------------------------------------------------
cat("\n=======================================================\n")
cat("Module 10: estimating divergence times via penalized likelihood\n")
cat("=======================================================\n")

# Resuming here after a restart: run the SETUP block above, then continue from this line.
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

# The resolution of the ACPT quartet is estimated by this run, so it is reported and not asserted.
# Whether Cactaceae_Anacampserotaceae_stem can be reactivated in calibrations_bounds.csv depends
# on what this prints.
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

# The dated replicates are summarized outside R with TreeAnnotator v2.7.7 of BEAST 2, with the
# settings of Maurin (2020), mean node heights and 0% burn-in, and the maximum clade credibility tree
# as target tree.
# The reference run (scheme 1) used this command, whose output is the distributed summary:
#   treeannotator -burnin 0 -height mean -topology MCC 8_Dating/Zuntini2024_young/bsTree_treePL.tree 8_Dating/Zuntini2024_young/dated_summary_hpd.tree
# If the treeannotator first on the PATH is that of BEAST 1 (v1.10), which rejects -height, call the
# program of BEAST 2 by its full path. In the graphical interface, set the burn-in to 0 (it starts at
# 10) and the heights to mean heights.

# 3. Checks of the dating
cat("\n--- Chronological Dating Results Summary ---\n")
if (file.exists(file.path(dating_dir, "BestTree_treePL.tree"))) {
  ml_chronogram <- ape::read.tree(file.path(dating_dir, "BestTree_treePL.tree"))
  cat("   Best ML Chronogram:\n")
  cat("     - File path:", file.path(dating_dir, "BestTree_treePL.tree"), "\n")
  cat("     - Root age:", max(ape::node.depth.edgelength(ml_chronogram)), "Mya\n")
  cat("     - Number of terminals:", length(ml_chronogram$tip.label), "\n")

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

# 6. Comparing the three secondary calibration schemes on ACP_root
# Dates any scheme folder under 8_Dating/ that does not yet hold BestTree_treePL.tree (when
# overwrite = FALSE) and compiles the 15-row node-age comparison across Zuntini2024_young
# (53.22 Ma), RamirezBarahona2020 (41.82 Ma) and Arakaki2011 (37.0 Ma) into
# 8_Dating/TABLE_ages_calibration_schemes.csv.
cat("\nSummarizing divergence times across all three secondary calibration schemes...\n")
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
