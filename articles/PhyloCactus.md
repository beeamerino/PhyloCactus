# Get started

## Overview

Multilocus sequence datasets assembled from GenBank inherit the
heterogeneity of decades of deposition: inconsistent locus annotations,
duplicated accessions, unvouchered records, orthographic variants and
nomenclatural synonyms. Researchers who build a phylogenetic supermatrix
from public records must reconcile species names against an accepted
checklist (Korotkova *et al*., 2021) and screen each locus alignment for
sequence and annotation artefacts. Those curation challenges intensify
in plant lineages that diversified recently and rapidly, where low
plastid divergence leaves few parsimony-informative sites per locus.
Incomplete lineage sorting (ILS), hybridization and introgression make
individual gene trees diverge from one another and from the species
tree, a discordance that concatenation does not model. Orthology errors
also enter through paralogous copies and homeologous ribotypes retained
after hybridization or polyploidy, particularly in the nuclear ribosomal
`ITS` region, and both sources of conflict can bias the inferred
topology.

**Cactaceae** form one of the largest succulent radiations of the
Americas (Arakaki *et al*., 2011; Hernández-Hernández *et al*., 2014;
Guerrero *et al*., 2019), combining rapid diversification with uneven
taxonomic and locus coverage in GenBank. Built on this family,
`PhyloCactus` (`0.5.10`) organizes fourteen R modules across five
analytical stages. Those five stages cover GenBank clustering, alignment
quality control, constrained maximum-likelihood (ML) inference and
penalized-likelihood dating, IUCN Red List synthesis, topological
comparison against published trees, and locus-by-locus specimen
identification with `IdTaxa` (Murali *et al*., 2018).

## Design

Each analytical step relies on established R packages and command-line
binaries. Ad hoc shell scripts that chain external binaries by hand make
parameter choices, taxonomic filters and intermediate alignments
difficult to audit. In R, `PhyloCactus` wraps each step in a function
with explicit arguments and numbered folder conventions so the disk
outputs of one module feed directly into the next. Every module logs its
configuration and provenance tables to disk, allowing full traceability
from raw GenBank clusters to the chronogram and clean resumption from
any completed checkpoint.

## Workflow

![\*\*Figure 1.\*\* Modular architecture of \`PhyloCactus\`
(\`0.5.10\`), linking the phylogenetic pipeline (Stages 1 to 4, Modules
1 to 13) and the 15-locus molecular identification library and
classifier (Stage 5, Module 14).](figures/Fig1_PhyloCactus_Workflow.png)

**Figure 1.** Modular architecture of `PhyloCactus` (`0.5.10`), linking
the phylogenetic pipeline (Stages 1 to 4, Modules 1 to 13) and the
15-locus molecular identification library and classifier (Stage 5,
Module 14).

The fourteen modules run sequentially across five independent stages,
each reading the numbered output directories written by the stage before
it. Stage 1 (Modules 1 to 6) retrieves orthologous sequence clusters
from GenBank via `phylotaR` (Bennett *et al*., 2018), aligns each locus
with `MAFFT`, masks ambiguous columns with `DECIPHER` (Wright, 2024) and
screens alignments for substitution saturation. It then reconciles
ingroup binomials strictly against accepted names in the
Caryophyllales.org checklist, realigns ingroup and outgroup taxa
jointly, and concatenates the retained alignments into a partitioned
supermatrix.

Stage 2 (Modules 7 to 10) selects a nucleotide substitution model per
partition in `ModelTest-NG` (Darriba *et al*., 2020) under the corrected
Akaike information criterion (AICc; Hurvich & Tsai, 1989) and estimates
the ML tree in `RAxML-NG` under a multifurcating constraint tree.
Felsenstein bootstrap proportions (FBP) and transfer bootstrap
expectation (TBE) are mapped onto the ML tree before `treePL` estimates
divergence times across the ML tree and temporal bootstrap replicates by
penalized likelihood. Stage 3 (Modules 11 and 12) integrates
species-level IUCN Red List categories retrieved via `rredlist` into
tree, chronogram and conservation graphics; Tutorial 3 displays all
internal nodes by support class, whereas
[`integrate_publication_tree()`](https://beeamerino.github.io/PhyloCactus/reference/integrate_publication_tree.md)
collapses unconstrained nodes with FBP \< 70 (`collapse_cutoff = 0.70`)
into soft polytomies.

Stage 4 (Module 13) evaluates topological congruence between the ML tree
(or chronogram) and published trees using normalized Robinson-Foulds and
information-theoretic distances projected into tree space by classical
multidimensional scaling
([`validate_phylogenies()`](https://beeamerino.github.io/PhyloCactus/reference/validate_phylogenies.md)
and
[`plot_tree_space()`](https://beeamerino.github.io/PhyloCactus/reference/plot_tree_space.md)).
Stage 5 (Module 14) builds and cross-validates a 15-locus reference
library from the Stage 1 `phylotaR` clusters across Sanger and plastome
records. Unknown Sanger amplicons, assembled plastomes, nuclear
assemblies or raw Illumina reads are classified locus by locus with
`IdTaxa` into species assignment, genus assignment or taxonomic
abstention (`no answer`), separated explicitly from loci absent from the
query (`Locus not in query`).

## Installation

### Install `PhyloCactus`

`PhyloCactus` (`0.5.10`) is hosted on GitHub and installs into R with
`remotes::install_github()` once CRAN and Bioconductor dependencies are
present on the machine.

``` r

if (!requireNamespace("remotes", quietly = TRUE))
  install.packages("remotes")

remotes::install_github("beeamerino/PhyloCactus")
```

Once installation finishes, load `PhyloCactus` in R and verify with
`packageVersion("PhyloCactus")` that the active library resolves
`0.5.10`.

``` r

library(PhyloCactus)

packageVersion("PhyloCactus")
```

### Configuring the system PATH

Command-line programs installed via Homebrew, Conda or custom binary
folders may sit outside the default `PATH` inherited by graphical R
front ends such as RStudio. In R, `usethis::edit_r_environ()` opens the
user-level `~/.Renviron` file where additional executable directories
are declared across sessions.

``` r

usethis::edit_r_environ()
```

Add the binary folder to `PATH` inside `~/.Renviron` and restart R so
[`Sys.which()`](https://rdrr.io/r/base/Sys.which.html) locates external
binaries (`MAFFT`, `RAxML-NG`, `ModelTest-NG` and `treePL`) across every
`PhyloCactus` module.

``` bash
PATH="/path/to/your-app/bin:${PATH}"
```

### R package dependencies

`PhyloCactus` draws its R dependencies from GitHub, Bioconductor and
CRAN as summarized in the repository table below.

| Repository | Main packages |
|:---|:---|
| **GitHub** | `phylotaR` |
| **Bioconductor** | `DECIPHER`, `Biostrings`, `ggtree` |
| **CRAN** | `ape`, `phangorn`, `TreeDist`, `ggplot2`, `dplyr`, `tidyr`, `readr`, `stringr`, `purrr`, `rredlist` |

Because `remotes::install_github()` does not query Bioconductor
repositories automatically unless configured, install `DECIPHER`,
`Biostrings` and `ggtree` first through `BiocManager::install()` so
alignment masking and tree plotting compile cleanly.

``` r

if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c("DECIPHER", "Biostrings", "ggtree"))
```

#### `phylotaR`

Module 1 relies on [`phylotaR`](https://github.com/ropensci/phylotaR)
(Bennett *et al*., 2018; Wang *et al*., 2026), which clusters GenBank
sequences by all-by-all `BLAST+` similarity rather than raw GenBank
annotation labels and is maintained on GitHub outside CRAN. Install
`ropensci/phylotaR` with `remotes::install_github()` so R links the
current package release to local `BLAST+` binaries.

``` r

if (!requireNamespace("remotes", quietly = TRUE))
    install.packages("remotes")

remotes::install_github('ropensci/phylotaR')
```

#### `blastula` (optional)

[`blastula`](https://github.com/rstudio/blastula) dispatches optional
completion emails when long local runs finish, such as
`automate_treePL(..., notify_email = TRUE)` or standalone calls to
[`send_run_notification()`](https://beeamerino.github.io/PhyloCactus/reference/send_run_notification.md).
Because `blastula` is listed under `Suggests` rather than `Imports`,
`PhyloCactus` installs and executes normally without it, printing a
console notice instead of sending mail when the package is absent. Users
who want automated email alerts can install `blastula` from CRAN.

``` r

install.packages("blastula")
```

In `R/notifications.R`,
[`send_run_notification()`](https://beeamerino.github.io/PhyloCactus/reference/send_run_notification.md)
reads the recipient address from `MY_EMAIL` in `~/.Renviron` and
forwards the path of the `blastula` credentials file
(`~/.blastula_gmail` by default) to
[`blastula::creds_file()`](https://rstudio.github.io/blastula/reference/credential_helpers.html)
without parsing its contents.

``` r

usethis::edit_r_environ()   # add: MY_EMAIL=you@example.org

blastula::create_smtp_creds_file(
  file = "~/.blastula_gmail",
  user = "you@example.org",
  provider = "gmail"
)
```

For Gmail SMTP servers,
[`blastula::create_smtp_creds_file()`](https://rstudio.github.io/blastula/reference/create_smtp_creds_file.html)
requires a 16-character Google app password rather than the account
login password, and `PHYLOCACTUS_SMTP_CREDS` in `~/.Renviron` overrides
`~/.blastula_gmail` whenever the credentials file sits outside `$HOME`.

## External software

`PhyloCactus` invokes external command-line tools through the system
`PATH` or binary paths declared in `~/.Renviron`. The table below lists
each executable, the build version used in the October 2026 reference
run, the tutorials that call it, and its primary methodological
reference.

| Software | Version of the reference run | Purpose | Needed in | Citation |
|:---|:---|:---|:---|:---|
| [`BLAST+`](https://www.ncbi.nlm.nih.gov/books/NBK279690/) | 2.17.0 | Sequence similarity search for cluster identification | Tutorial 1 | Camacho *et al*. (2009) *BMC Bioinformatics* |
| [`MAFFT`](https://mafft.cbrc.jp/alignment/software/) | 7.526 | Multiple sequence alignment | Tutorials 1 and 5 | Katoh & Standley (2013) *Mol. Biol. Evol.* |
| [`ModelTest-NG`](https://github.com/ddarriba/modeltest) | 0.1.7 | Substitution model selection for partitioned data | Tutorial 2 | Darriba *et al*. (2020) *Mol. Biol. Evol.* |
| [`RAxML-NG`](https://github.com/amkozlov/raxml-ng) | 1.2.2 | Constrained ML inference and FBP | Tutorial 2 | Kozlov *et al*. (2019) *Bioinformatics* |
| [`treePL`](https://github.com/blackrim/treePL) | build 2022.04.06 of brewsci/bio | Penalized likelihood divergence time estimation | Tutorial 2 | Smith & O’Meara (2012) *Bioinformatics* |
| [`TreeAnnotator`](https://www.beast2.org/treeannotator/) | 2.7.7 (`BEAST` 2.7) | Summary of the dated replicates; run outside the package | Tutorial 2 | Bouckaert *et al*. (2019) *PLoS Comput. Biol.* |
| [`fastp`](https://github.com/OpenGene/fastp) | 1.3.7 | Read trimming before organelle assembly (identification from Illumina reads only) | Tutorials 5 and 6 | Chen *et al*. (2018) *Bioinformatics* |
| [`GetOrganelle`](https://github.com/Kinggerm/GetOrganelle) | 1.7.7.1 | Assembly of the plastome and nuclear ribosomal DNA from reads (identification from Illumina reads only) | Tutorials 5 and 6 | Jin *et al*. (2020) *Genome Biol.* |
| [`minimap2`](https://github.com/lh3/minimap2) | 2.31-r1302 | Mapping of the library loci onto an assembly (identification from an assembly only) | Tutorials 5 and 6 | Li (2018) *Bioinformatics* |
| [`samtools`](https://github.com/samtools/samtools) | 1.24 | Extraction of the mapped regions (identification from an assembly only) | Tutorials 5 and 6 | Danecek *et al*. (2021) *GigaScience* |
| `ASTRAL-III`, with Java | not run by the reference run, which used the distributed summary tree | Optional species-tree summary of the published gene trees | Tutorial 4 (optional step) | Zhang *et al*. (2018) *BMC Bioinformatics* |

## Package structure

In `PhyloCactus` (`0.5.10`), each exported wrapper corresponds to one
numbered stage directory (`1_phylotaR_out_Ingroup/` through
`11_barcoding/`) and writes plain-text FASTA, PHYLIP, CSV or Newick
files read by the next module. Scripts can therefore call any module
standalone, check intermediate CSV audit logs between steps, or restart
after a cluster timeout without repeating upstream `phylotaR`, `MAFFT`
or `RAxML-NG` runs.

## Typical output structure

A full run populates numbered subdirectories under `base_dir` with
unaligned and aligned FASTA alignments, CSV provenance registries,
`RAxML-NG` partition files, Newick and NEXUS trees, and standalone HTML
barcoding reports. Upstream folders remain unchanged on disk when later
modules are re-run under new substitution models, secondary calibration
bounds or `IdTaxa` confidence cutoffs.

## Learning pathway

Seven tutorials accompany this introductory guide and follow the five
stages of the `PhyloCactus` (`0.5.10`) workflow from raw sequence
retrieval to molecular specimen identification and function lookup.

| Tutorial | Description |
|:---|:---|
| [**Tutorial 1**](https://beeamerino.github.io/PhyloCactus/articles/tutorial-1-cactus-phylogeny-prep.html) | Data assembly and preparation |
| [**Tutorial 2**](https://beeamerino.github.io/PhyloCactus/articles/tutorial-2-cactus-phylogeny-inference.html) | Phylogenetic inference and divergence time estimation |
| [**Tutorial 3**](https://beeamerino.github.io/PhyloCactus/articles/tutorial-3-cactus-phylogeny-visualization.html) | Visualization and metadata integration |
| [**Tutorial 4**](https://beeamerino.github.io/PhyloCactus/articles/tutorial-4-cactus-phylogeny-validation.html) | Phylogenetic validation and comparative analyses |
| [**Tutorial 5**](https://beeamerino.github.io/PhyloCactus/articles/tutorial-5-cactus-phylogeny-barcoding.html) | Molecular identification (DNA barcoding): the 15-locus reference library and its cross-validation |
| [**Tutorial 6**](https://beeamerino.github.io/PhyloCactus/articles/tutorial-6-cactus-barcoding-identification.html) | Identifying a sample: eight worked input examples, HTML reports and validation rates |
| [**Function Reference**](https://beeamerino.github.io/PhyloCactus/articles/tutorial-7-cactus-phylogeny-functions.html) | Core pipeline functions and methodological dictionary |

## Next steps

With `PhyloCactus` (`0.5.10`) and its external binaries configured,
proceed to [Tutorial 1: Data assembly and
preparation](https://beeamerino.github.io/PhyloCactus/articles/tutorial-1-cactus-phylogeny-prep.html)
to mine, screen and concatenate a curated multilocus supermatrix from
GenBank.

## References

- Arakaki *et al*., 2011. Contemporaneous and recent radiations of the
  world’s major succulent plant lineages. *PNAS*, 108(20), 8379–8384.
  <https://doi.org/10.1073/pnas.1100628108>
- Bennett *et al*., 2018. phylotaR: an automated pipeline for retrieving
  orthologous DNA sequences from GenBank in R. *Life*, 8(2), 20.
  <https://doi.org/10.3390/life8020020>
- Bouckaert *et al*., 2019. BEAST 2.5: an advanced software platform for
  Bayesian evolutionary analysis. *PLoS Computational Biology*, 15(4),
  e1006650. <https://doi.org/10.1371/journal.pcbi.1006650>
- Camacho *et al*., 2009. BLAST+: architecture and applications. *BMC
  Bioinformatics*, 10, 421. <https://doi.org/10.1186/1471-2105-10-421>
- Chen *et al*., 2018. fastp: an ultra-fast all-in-one FASTQ
  preprocessor. *Bioinformatics*, 34(17), i884–i890.
  <https://doi.org/10.1093/bioinformatics/bty560>
- Danecek *et al*., 2021. Twelve years of SAMtools and BCFtools.
  *GigaScience*, 10(2), giab008.
  <https://doi.org/10.1093/gigascience/giab008>
- Darriba *et al*., 2020. ModelTest-NG: a new and scalable tool for the
  selection of DNA and protein evolutionary models. *Molecular Biology
  and Evolution*, 37(1), 291–294.
  <https://doi.org/10.1093/molbev/msz189>
- Guerrero *et al*., 2019. Phylogenetic relationships and evolutionary
  trends in the cactus family. *Journal of Heredity*, 110(1), 4–21.
  <https://doi.org/10.1093/jhered/esy064>
- Hernández-Hernández *et al*., 2014. Beyond aridification: multiple
  explanations for the elevated diversification of cacti in the New
  World Succulent Biome. *New Phytologist*, 202(4), 1382–1397.
  <https://doi.org/10.1111/nph.12752>
- Hurvich & Tsai, 1989. Regression and time series model selection in
  small samples. *Biometrika*, 76(2), 297–307.
  <https://doi.org/10.1093/biomet/76.2.297>
- Jin *et al*., 2020. GetOrganelle: a fast and versatile toolkit for
  accurate de novo assembly of organelle genomes. *Genome Biology*,
  21, 241. <https://doi.org/10.1186/s13059-020-02154-5>
- Katoh & Standley, 2013. MAFFT multiple sequence alignment software
  version 7: improvements in performance and usability. *Molecular
  Biology and Evolution*, 30(4), 772–780.
  <https://doi.org/10.1093/molbev/mst010>
- Korotkova *et al*., 2021. Cactaceae at Caryophyllales.org – a dynamic
  online species-level taxonomic backbone for the family. *Willdenowia*,
  51(2), 251–270. <https://doi.org/10.3372/wi.51.51208>
- Kozlov *et al*., 2019. RAxML-NG: a fast, scalable and user-friendly
  tool for maximum likelihood phylogenetic inference. *Bioinformatics*,
  35(21), 4453–4455. <https://doi.org/10.1093/bioinformatics/btz305>
- Li, 2018. Minimap2: pairwise alignment for nucleotide sequences.
  *Bioinformatics*, 34(18), 3094–3100.
  <https://doi.org/10.1093/bioinformatics/bty191>
- Murali *et al*., 2018. IDTAXA: a novel approach for accurate taxonomic
  classification of microbiome sequences. *Microbiome*, 6, 140.
  <https://doi.org/10.1186/s40168-018-0521-5>
- Smith & O’Meara, 2012. treePL: divergence time estimation using
  penalized likelihood for large phylogenies. *Bioinformatics*, 28(20),
  2689–2690. <https://doi.org/10.1093/bioinformatics/bts492>
- Wang *et al*., 2026. phylotaR: Automated Phylogenetic Sequence Cluster
  Identification from ‘GenBank’. *R package version 1.3.0*.
  <https://docs.ropensci.org/phylotaR/>
- Wright, 2024. Fast and flexible search for homologous biological
  sequences with DECIPHER v3. *The R Journal*, 16(2), 191–200.
  <https://doi.org/10.32614/RJ-2024-022>
- Zhang *et al*., 2018. ASTRAL-III: polynomial time species tree
  reconstruction from partially resolved gene trees. *BMC
  Bioinformatics*, 19(Suppl 6), 153.
  <https://doi.org/10.1186/s12859-018-2129-y>
