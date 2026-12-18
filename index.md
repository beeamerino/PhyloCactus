# PhyloCactus

**Reproducible R workflows for multilocus data assembly, evolutionary
modeling, maximum-likelihood inference, divergence time estimation and
molecular identification in Cactaceae**

## Overview

Multilocus sequence datasets assembled from public repositories such as
GenBank inherit the heterogeneity of decades of deposition: inconsistent
locus annotations, duplicated accessions, unvouchered records,
orthographic variants and nomenclatural synonyms. Researchers who build
a phylogenetic supermatrix from these records must reconcile species
names against an accepted taxonomic checklist and screen each locus
alignment for sequence and annotation errors.

Those curation steps become critical in plant lineages that diversified
recently and rapidly, where low plastid divergence leaves few
parsimony-informative sites per locus. Incomplete lineage sorting (ILS),
hybridization and introgression make individual gene trees diverge from
one another and from the species tree, a discordance that concatenation
does not model. Orthology errors arise separately through paralogous
gene copies and homeologous ribotypes retained after hybridization or
polyploidy, particularly in the nuclear ribosomal `ITS` region, and both
sources of conflict can distort the inferred topology.

**Cactaceae** exemplify both challenges. The family forms one of the
largest succulent radiations of the Americas (Arakaki *et al*., 2011;
Hernández-Hernández *et al*., 2014; Guerrero *et al*., 2019), yet its
public GenBank coverage remains uneven across tribes, genera and
molecular loci.

`PhyloCactus` (`0.5.10`) implements this curation and phylogenetic
pipeline in R through explicit, resumable modules that wrap established
command-line and R tools. Across the first two stages, the package links
similarity-based sequence clustering in `phylotaR` (Bennett *et al*.,
2018), alignment in `MAFFT`, column masking in `DECIPHER` (Wright, 2024)
and saturation screening to partition model selection in `ModelTest-NG`.
Constrained maximum-likelihood (ML) inference and Felsenstein bootstrap
proportions (FBP) run in `RAxML-NG`, penalized-likelihood dating runs in
`treePL`, and downstream stages add IUCN Red List synthesis via
`rredlist` and topological comparison against published trees.

From the same `phylotaR` sequence clusters, `PhyloCactus` also
constructs and cross-validates a curated 15-locus reference library of
Sanger and plastome records for DNA barcoding. Specimen queries supplied
as Sanger amplicons, assembled plastomes, nuclear genome assemblies or
raw Illumina genome-skim reads are classified locus by locus with
calibrated confidence thresholds and diagnostic HTML reports.

## Workflow

![PhyloCactus workflow
architecture](reference/figures/Fig1_PhyloCactus_Workflow.png)

`PhyloCactus` workflow architecture

`PhyloCactus` organizes fourteen analytical modules into five sequential
stages, each reading the documented disk outputs of the preceding stage
so runs can be audited or resumed from any checkpoint. Stage 1 (Modules
1 to 6) retrieves orthologous GenBank clusters by sequence similarity
with `phylotaR` rather than trusting raw gene labels, aligns each locus
with `MAFFT`, masks ambiguous columns with `DECIPHER` and screens loci
for substitution saturation. It then reconciles ingroup names strictly
against accepted species in the Caryophyllales.org checklist (Korotkova
*et al*., 2021), realigns Cactaceae jointly with outgroup genera
(*Portulaca*, *Anacampseros*, *Talinopsis*, *Grahamia*, *Talinum* and
*Talinella*), and concatenates the retained alignments into a
partitioned supermatrix.

Stage 2 (Modules 7 to 10) selects a nucleotide substitution model per
partition with `ModelTest-NG` (Darriba *et al*., 2020) under the
corrected Akaike information criterion (AICc; Hurvich & Tsai, 1989).
Under those partition models, `RAxML-NG` estimates the ML tree on a
multifurcating constraint tree (`cactus_constraints.csv`) that fixes 34
of the 1,205 internal bipartitions. Branch support is quantified with
FBP alongside transfer bootstrap expectation (TBE) as a secondary
summary, after which `treePL` estimates divergence times by penalized
likelihood under an outer-clade secondary calibration on the ACP crown
(`calibrations_bounds.csv`) across temporal bootstrap replicates.

Stage 3 (Modules 11 and 12) integrates species-level IUCN Red List
categories and threat summaries retrieved through `rredlist` with
`ggplot2` and `ggtree` graphics; Tutorial 3 displays all internal nodes
by support class, whereas
[`integrate_publication_tree()`](https://beeamerino.github.io/PhyloCactus/reference/integrate_publication_tree.md)
collapses unconstrained nodes with FBP \< 70 (`collapse_cutoff = 0.70`)
into soft polytomies. Stage 4 (Module 13) compares the ML tree and
chronogram against five published trees (Amaral *et al*., 2022; Zuntini
*et al*., 2024; de Vos *et al*., 2025; Carruthers *et al*., 2026;
Thompson *et al*., 2026). Pairwise normalized Robinson-Foulds and
information-theoretic distances are computed across shared-taxon sets
and projected into tree space by classical multidimensional scaling
([`validate_phylogenies()`](https://beeamerino.github.io/PhyloCactus/reference/validate_phylogenies.md)
and
[`plot_tree_space()`](https://beeamerino.github.io/PhyloCactus/reference/plot_tree_space.md)).
Stage 5 (Module 14) curates a 15-locus reference library from the Stage
1 clusters and evaluates species-level and leave-one-species-out
genus-level cross-validation folds alongside three negative controls.
Unknown queries are then classified locus by locus with `IdTaxa` (Murali
*et al*., 2018) into species assignment, genus assignment or taxonomic
abstention (`no answer`), kept distinct from loci physically absent from
the query (`Locus not in query`).

Within Stage 2,
[`build_constraint_scaffold()`](https://beeamerino.github.io/PhyloCactus/reference/build_constraint_scaffold.md)
imposes 34 internal bipartitions (`26` inside Cactaceae and `8` in the
outgroup) partitioned across four structural levels. At the group level
(`19` bipartitions), the constraint tree enforces the monophyly of 14
Cactaceae lineages (*Leuenbergeria*, *Pereskia*, Cylindropuntieae,
Tephrocacteae, Opuntieae, *Maihuenia*, Cacteae, *Frailea*,
*Calymmanthium*, *Copiapoa*, core Cactoideae I, Rhipsalideae,
Notocacteae and the BCT clade). Five multi-species outgroup genera
(*Portulaca*, *Grahamia*, *Anacampseros*, *Talinum* and *Talinella*) are
likewise collapsed into basal group polytomies, while *Blossfeldia* and
*Talinopsis* enter as singletons. Along the deep nodes of Cactaceae (`6`
bipartitions), the scaffold fixes family monophyly, the pectinate
succession *Leuenbergeria*, *Pereskia*, Opuntioideae, *Maihuenia* and
Cactoideae, and *Blossfeldia* as sister to the remaining Cactoideae.
Within the two major subfamilies (`6` bipartitions), it specifies
`(Cylindropuntieae, (Tephrocacteae, Opuntieae))` inside Opuntioideae and
places Cacteae sister to core Cactoideae, core Cactoideae I sister to
core Cactoideae II, and `(Rhipsalideae, (Notocacteae, BCT))` inside core
Cactoideae II. Across the outgroups (`3` bipartitions), it fixes
`(*Talinopsis*, (*Grahamia*, *Anacampseros*))` in Anacampserotaceae, the
monophyly of Talinaceae (*Talinum* plus *Talinella*), and the root
bipartition separating Talinaceae from the
Anacampserotaceae-Cactaceae-Portulacaceae (ACP) clade.

Sequence alignments alone resolve the remaining 1,171 of the 1,205
internal bipartitions in the ML tree. Those unconstrained nodes include
the branching order inside the ACP trichotomy, the basal four-way
polytomy of core Cactoideae (*Frailea*, *Calymmanthium*, *Copiapoa* and
core Cactoideae I plus II), and every interspecific relationship inside
the 19 collapsed groups. While `cactus_constraints.csv` maps each
accepted species to one of 21 lineage labels in its `Clade` column, step
7 of
[`build_constraint_scaffold()`](https://beeamerino.github.io/PhyloCactus/reference/build_constraint_scaffold.md)
(`R/inference.R`) encodes the inter-group topology synthesized from
published trees (Hernández-Hernández *et al*., 2014; Guerrero *et al*.,
2019; Zuntini *et al*., 2024; de Vos *et al*., 2025). Two imposed
relationships remain contested among published trees. In Opuntioideae,
plastome trees place Opuntieae sister to Cylindropuntieae plus
Tephrocacteae against nuclear transcriptome topologies (Majure *et al*.,
2019, 2023), and inside core Cactoideae II the sister placement of
Rhipsalideae relative to Notocacteae plus BCT differs from Amaral *et
al*. (2022) and Zuntini *et al*. (2024).

## Installation

`PhyloCactus` (`0.5.10`) is distributed on GitHub and can be installed
directly in R using `remotes::install_github()` once CRAN and
Bioconductor prerequisites are available.

``` r

if (!requireNamespace("remotes", quietly = TRUE))
  install.packages("remotes")

remotes::install_github("beeamerino/PhyloCactus")
```

After installation finishes, load the package namespace and confirm that
R resolves version `0.5.10` in the active library path.

``` r

library(PhyloCactus)

packageVersion("PhyloCactus")
```

## R dependencies

| Repository | Main packages |
|:---|:---|
| **GitHub** | `phylotaR` |
| **Bioconductor** | `DECIPHER`, `Biostrings`, `ggtree` |
| **CRAN** | `ape`, `phangorn`, `TreeDist`, `ggplot2`, `dplyr`, `tidyr`, `readr`, `stringr`, `purrr`, `rredlist` |

Because `remotes::install_github()` queries CRAN by default, install
`DECIPHER`, `Biostrings` and `ggtree` beforehand through
`BiocManager::install()` so alignment masking and tree rendering load
without missing-namespace errors.

``` r

if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c("DECIPHER", "Biostrings", "ggtree"))
```

## External software

`PhyloCactus` locates external command-line executables through the
system `PATH` or user-level environment variables set in `~/.Renviron`
(`usethis::edit_r_environ()`). The table below lists the binary versions
executed during the October 2026 reference run; wrapper functions invoke
whichever compatible binary is installed locally rather than locking
execution to a single build number.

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

## Data obtained by the user

The Cactaceae taxonomic checklist maintained at Caryophyllales.org is
permitted for analytical use but not redistributed inside `PhyloCactus`.
Users obtain the Excel workbook from the Caryophyllales.org editorial
team (<https://caryophyllales.org>) and declare its local path in
`~/.Renviron` under `PHYLOCACTUS_CHECKLIST`. At runtime,
[`phylocactus_checklist()`](https://beeamerino.github.io/PhyloCactus/reference/phylocactus_checklist.md)
resolves that path and verifies the workbook MD5 checksum across every
taxonomic module.

Live IUCN Red List queries in Tutorial 3 authenticate with a personal
API token (`IUCN_REDLIST_KEY`), and full topological recalculation in
Tutorial 4 reads the five comparative Newick files from
`PHYLOCACTUS_REFERENCE_TREES`. In compliance with IUCN Red List terms of
use, `inst/extdata` distributes only per-species Red List categories and
aggregated counts by country, threat class and habitat class rather than
full assessment narratives or point occurrences.

## Documentation

| Tutorial | Content |
|:---|:---|
| [**Get started**](https://beeamerino.github.io/PhyloCactus/articles/PhyloCactus.html) | Package overview, design and dependency configuration |
| [**Tutorial 1**](https://beeamerino.github.io/PhyloCactus/articles/tutorial-1-cactus-phylogeny-prep.html) | Stage 1: data assembly, alignment, saturation screen and supermatrix concatenation |
| [**Tutorial 2**](https://beeamerino.github.io/PhyloCactus/articles/tutorial-2-cactus-phylogeny-inference.html) | Stage 2: substitution models, constrained ML search, FBP and `treePL` dating |
| [**Tutorial 3**](https://beeamerino.github.io/PhyloCactus/articles/tutorial-3-cactus-phylogeny-visualization.html) | Stage 3: IUCN Red List data, collapse of weakly supported nodes and figures |
| [**Tutorial 4**](https://beeamerino.github.io/PhyloCactus/articles/tutorial-4-cactus-phylogeny-validation.html) | Stage 4: tree distances, MDS of tree space and the optional `ASTRAL-III` species-tree summary |
| [**Tutorial 5**](https://beeamerino.github.io/PhyloCactus/articles/tutorial-5-cactus-phylogeny-barcoding.html) | Stage 5 (Module 14): the 15-locus reference library and its cross-validation |
| [**Tutorial 6**](https://beeamerino.github.io/PhyloCactus/articles/tutorial-6-cactus-barcoding-identification.html) | Stage 5 (Module 14): identifying a sample across eight worked input examples, HTML reports and validation rates in `0.5.10` |
| [**Function Reference**](https://beeamerino.github.io/PhyloCactus/articles/tutorial-7-cactus-phylogeny-functions.html) | Package functions and the methods they implement |

## Citation

Calling `citation("PhyloCactus")` in R prints the bibliographic
reference and installed version (`0.5.10`) for citing the package in
empirical studies.

``` r

citation("PhyloCactus")
```

## References

- Amaral *et al*., 2022. Spatial patterns of evolutionary diversity in
  Cactaceae show low ecological representation within protected areas.
  *Biological Conservation*, 273, 109677.
  <https://doi.org/10.1016/j.biocon.2022.109677>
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
- Carruthers *et al*., 2026. A large phylogenetic tree for
  euphyllophytes. *Applications in Plant Sciences*, e70092.
  <https://doi.org/10.1002/aps3.70092>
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
- de Vos *et al*., 2025. Phylogenomics and classification of Cactaceae
  based on hundreds of nuclear genes. *Plant Systematics and Evolution*,
  311(5), 28. <https://doi.org/10.1007/s00606-025-01948-z>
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
- Murali *et al*., 2018. IDTAXA: a novel approach for accurate taxonomic
  classification of microbiome sequences. *Microbiome*, 6, 140.
  <https://doi.org/10.1186/s40168-018-0521-5>
- Smith & O’Meara, 2012. treePL: divergence time estimation using
  penalized likelihood for large phylogenies. *Bioinformatics*, 28(20),
  2689–2690. <https://doi.org/10.1093/bioinformatics/bts492>
- Thompson *et al*., 2026. CactEcoDB: trait, spatial, environmental,
  phylogenetic and diversification data for the cactus family.
  *Scientific Data*, 13(1), 623.
  <https://doi.org/10.1038/s41597-026-06936-7>
- Wright, 2024. Fast and flexible search for homologous biological
  sequences with DECIPHER v3. *The R Journal*, 16(2), 191–200.
  <https://doi.org/10.32614/RJ-2024-022>
- Zhang *et al*., 2018. ASTRAL-III: polynomial time species tree
  reconstruction from partially resolved gene trees. *BMC
  Bioinformatics*, 19(Suppl 6), 153.
  <https://doi.org/10.1186/s12859-018-2129-y>
- Zuntini *et al*., 2024. Phylogenomics and the rise of the angiosperms.
  *Nature*, 629(8013), 843–850.
  <https://doi.org/10.1038/s41586-024-07324-0>

## License

`PhyloCactus` source code and bundled derivative summaries are
distributed under the MIT License, while external third-party resources
accessed during execution (the Caryophyllales.org checklist and full
IUCN Red List assessments) remain governed by their respective
data-provider terms.
