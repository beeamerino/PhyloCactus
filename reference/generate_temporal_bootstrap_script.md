# Generate High-Performance Computing (HPC/SLURM) Batch Script for Temporal Bootstrapping

Writes a self-contained SLURM batch script for running high-throughput
temporal bootstrap replicate inference using MPI-enabled `RAxML-NG`
(`raxml-ng-mpi`) on a compute cluster. Temporal bootstraps constrain the
maximum-likelihood tree topology and re-estimate branch lengths across
bootstrap matrices, generating empirical distributions of branch lengths
for downstream divergence time estimation (`treePL`) without introducing
topological discordance.

## Usage

``` r
generate_temporal_bootstrap_script(
  alignment_file,
  partition_file,
  best_tree_file,
  outgroup = NULL,
  bs_trees = 500,
  base_seed = NULL,
  threads = 40,
  workers = NULL,
  threads_per_worker = 4L,
  preparse = TRUE,
  output_dir = getwd(),
  script_name = "run_temporal_bs.sh",
  cluster_job_name = "cactus_temp_bs",
  cluster_partition = "main",
  cluster_nodes = 1L,
  cluster_mem = "16G",
  cluster_time = "04:00:00",
  cluster_queue = NULL,
  cluster_mail_user = Sys.getenv("MY_EMAIL", ""),
  load_module = c("gcc/14.2.0-nlhpc", "openmpi/5.0.3-o", "raxml-ng/1.1.0-mpi-zen4-n"),
  raxml_exec = "raxml-ng-mpi",
  blopt = "nr_safe"
)
```

## Arguments

- alignment_file:

  Character. Path to input PHYLIP alignment file.

- partition_file:

  Character. Path to partition file specifying substitution models.

- best_tree_file:

  Character. Path to best scoring maximum-likelihood tree topology file
  (used as constraint).

- outgroup:

  Character vector of terminals passed to `RAxML-NG --outgroup`, or
  `NULL` (default); multiple terminals are joined with commas. With
  `--outgroup`, `RAxML-NG` writes its trees rooted on the stem of these
  terminals, with the root at the midpoint of that stem: the best tree,
  the bootstrap replicates and the 500 temporal replicates of the
  reference run were written so (`RAxML-NG` 1.2.2, eight Talinaceae
  terminals against 1200). The root is a choice and not an estimate,
  since under time-reversible substitution models every rooting of a
  topology has the same likelihood.
  [`automate_treePL()`](https://beeamerino.github.io/PhyloCactus/reference/automate_treePL.md)
  dates a rooted tree with its own root and applies its own `outgroup`
  only to trees that arrive unrooted. Declaring the same set at every
  stage roots the maximum-likelihood search, the bootstrap replicates
  and the temporal bootstraps on the same edge. Derive it with
  [`resolve_rooting_outgroup()`](https://beeamerino.github.io/PhyloCactus/reference/resolve_rooting_outgroup.md);
  do not name a terminal by hand.

- bs_trees:

  Integer. Total number of temporal bootstrap trees to generate.
  Defaults to `500`.

- base_seed:

  Integer. Random seed for reproducible initialization. Defaults to
  `NULL` (random).

- threads:

  Integer. Number of CPU cores requested per SLURM task
  (`--cpus-per-task`). Defaults to `40`.

- workers:

  Integer or NULL. Number of RAxML-NG worker processes. If `NULL`
  (default), calculated dynamically as
  `max(1L, as.integer(threads / threads_per_worker))`.

- threads_per_worker:

  Integer. Thread-to-worker ratio used to derive `workers` when
  `workers = NULL`. Defaults to `4L`.

- preparse:

  Logical. Generate compressed binary `.rba` format with
  `raxml-ng --parse` prior to execution to minimize disk I/O contention?
  Defaults to `TRUE`.

- output_dir:

  Character. Destination directory for script and outputs. Defaults to
  [`getwd()`](https://rdrr.io/r/base/getwd.html).

- script_name:

  Character. Name of output Bash script file. Defaults to
  `"run_temporal_bs.sh"`.

- cluster_job_name:

  Character. SLURM job name identifier. Defaults to `"cactus_temp_bs"`.

- cluster_partition:

  Character. SLURM partition name. Defaults to `"main"`, the partition
  of the NLHPC cluster (Leftraru, Chile) on which the reference run ran;
  give the partition of your own cluster.

- cluster_nodes:

  Integer. Number of compute nodes requested (`--nodes`). Defaults to
  `1L`.

- cluster_mem:

  Character. Memory allocation string for SLURM (`--mem`). Defaults to
  `"16G"`.

- cluster_time:

  Character. Time limit allocation string for SLURM (`--time`). Defaults
  to `"04:00:00"`.

- cluster_queue:

  Character. Optional SLURM queue / QoS name. Defaults to `NULL`.

- cluster_mail_user:

  Character. Notification recipient email address for SLURM
  (`--mail-user`). Defaults to `Sys.getenv("MY_EMAIL", "")`.

- load_module:

  Character vector or string. Environment module(s) to load prior to
  execution. Defaults to
  `c("gcc/14.2.0-nlhpc", "openmpi/5.0.3-o", "raxml-ng/1.1.0-mpi-zen4-n")`,
  the modules of the NLHPC cluster (Leftraru, Chile) on which the
  reference run ran; give the modules of your own cluster, or `NULL` to
  load none.

- raxml_exec:

  Character. Executable `RAxML-NG` binary command. Defaults to
  `"raxml-ng-mpi"`.

- blopt:

  Character. Branch length optimization method written as `--blopt`
  (`"nr_safe"` or `"nr_fast"`). Defaults to `"nr_safe"`, the default of
  [`calculate_temporal_bootstraps()`](https://beeamerino.github.io/PhyloCactus/reference/calculate_temporal_bootstraps.md),
  so that the cluster and the local routes optimize branch lengths the
  same way. Until 0.5.4 the script wrote no `--blopt`, and `RAxML-NG`
  used its own default: the temporal replicates of the reference run
  (`RAxML-NG` 1.2.2-master on the cluster) were estimated with
  `NR-FAST`, as their log records; pass `blopt = "nr_fast"` to reproduce
  them.

## Value

Character path to the generated SLURM batch script file, which is made
executable.

## Examples

``` r
generate_temporal_bootstrap_script("supermatrix.phy", "partitions.txt", "best.tree",
                                   base_seed = 87786, output_dir = tempdir(),
                                   cluster_mail_user = "")
#> Generated temporal bootstrap HPC SLURM script: /tmp/RtmpYrsK8r/cactus_temporal_bs/run_temporal_bs.sh
#> [1] "/tmp/RtmpYrsK8r/cactus_temporal_bs/run_temporal_bs.sh"
```
