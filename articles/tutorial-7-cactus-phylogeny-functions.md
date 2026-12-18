# Tutorial 7: Core pipeline functions and methodological dictionary

## Overview

`PhyloCactus` (`0.5.10`) exposes its fourteen analytical modules as
modular R functions organized across five sequential stages. Stage 1
handles GenBank sequence mining, alignment curation and supermatrix
concatenation, whereas Stage 2 covers partition model selection,
constrained maximum-likelihood (ML) inference and penalized-likelihood
dating. Stages 3 and 4 implement tree rendering, figure styling, IUCN
Red List synthesis and topological comparison against published trees,
and Stage 5 builds and applies the 15-locus molecular identification
library. The tables below map each user-facing function to the operation
it performs and the primary methodological source it implements, while
full argument signatures and return objects are documented in the R
manual pages and `pkgdown` reference index.

## Core functions by analytical stage

### Stage 1: sequence assembly

| Function | Description | Reference |
|:---|:---|:---|
| [`assemble_ingroup_phylotar()`](https://beeamerino.github.io/PhyloCactus/reference/assemble_ingroup_phylotar.md) | Retrieves orthologous sequence clusters for the ingroup (Cactaceae, NCBI Taxonomy ID `3593`) from GenBank with `phylotaR`. Clusters form by all-by-all `BLAST+` similarity rather than raw locus annotations; `genes_map.csv` unifies gene-name synonyms, `min_species` filters sparse clusters, and curated accession exclusions remove known chimeras or misannotations. | Bennett *et al*. (2018); Wang *et al*. (2026) |
| [`assemble_outgroup_phylotar()`](https://beeamerino.github.io/PhyloCactus/reference/assemble_outgroup_phylotar.md) | Extracts orthologous GenBank clusters across the six outgroup genera of Anacampserotaceae, Portulacaceae and Talinaceae restricted to the target loci retained for the ingroup. | Bennett *et al*. (2018); Nyffeler & Eggli (2010) |
| [`fetch_genbank_metadata()`](https://beeamerino.github.io/PhyloCactus/reference/fetch_genbank_metadata.md) | Queries NCBI Entrez in retry-guarded batches via [`ape::read.GenBank()`](https://rdrr.io/pkg/ape/man/read.GenBank.html) to retrieve and cache the organism string and definition line of every candidate GenBank sequence identifier. | Paradis & Schliep (2019) |
| [`phylocactus_checklist()`](https://beeamerino.github.io/PhyloCactus/reference/phylocactus_checklist.md) | Resolves the local file path of the Caryophyllales.org Excel checklist from `path` or `PHYLOCACTUS_CHECKLIST` and verifies its MD5 checksum against the `2026-07-01` reference workbook. | Korotkova *et al*. (2021) |

### Stage 1: alignment, checklist reconciliation and quality control

| Function | Description | Reference |
|:---|:---|:---|
| [`run_alignment_pipeline()`](https://beeamerino.github.io/PhyloCactus/reference/run_alignment_pipeline.md) | Aligns each locus with `MAFFT` and masks ambiguously aligned columns in ingroup alignments with [`DECIPHER::MaskAlignment()`](https://rdrr.io/pkg/DECIPHER/man/MaskAlignment.html). | Katoh & Standley (2013); Wright (2024) |
| [`run_marker_screening()`](https://beeamerino.github.io/PhyloCactus/reference/run_marker_screening.md) | Evaluates each ingroup locus alignment for taxonomic coverage, masked length, sequence outliers and substitution saturation by regressing uncorrected *p*-distance on gamma-corrected `K80` distance (`gamma_shape = 1`). The slope cutoffs (`0.3` to flag, `0.5` to pass without warning) are `PhyloCactus` screening rules built on those distance estimators. | Kimura (1980); Jin & Nei (1990) |
| [`clean_taxonomic_names()`](https://beeamerino.github.io/PhyloCactus/reference/clean_taxonomic_names.md) | Matches organism labels strictly against accepted binomials in the Caryophyllales.org checklist (`on_missing = "drop"` without synonym expansion or fuzzy matching), retains one representative sequence per accepted species, and writes per-locus JSON provenance and dropped-record CSV logs. | This package |
| [`integrate_and_clean_markers()`](https://beeamerino.github.io/PhyloCactus/reference/integrate_and_clean_markers.md) | Links screened ingroup and outgroup alignments to cached GenBank metadata, reconciles ingroup names against the Caryophyllales.org checklist, logs `TABLE_checklist_provenance.json`, and exports decoupled ingroup, outgroup and combined FASTA files. | This package |
| [`run_joint_realignment()`](https://beeamerino.github.io/PhyloCactus/reference/run_joint_realignment.md) | Realigns combined ingroup and outgroup sequences per locus with `MAFFT` and applies joint column masking before concatenation. | Katoh & Standley (2013); Wright (2024) |

### Stage 1: supermatrix concatenation

| Function | Description | Reference |
|:---|:---|:---|
| [`run_concatenation_pipeline()`](https://beeamerino.github.io/PhyloCactus/reference/run_concatenation_pipeline.md) | Concatenates curated locus alignments into a partitioned supermatrix and exports partition tables in `RAxML` format (compatible with `RAxML-NG`, `ModelTest-NG` and `IQ-TREE`) and NEXUS format alongside `PartitionFinder2` and `MrBayes` blocks. | This package |

### Stage 2: model selection and constrained ML inference

| Function | Description | Reference |
|:---|:---|:---|
| [`preprocess_partitions()`](https://beeamerino.github.io/PhyloCactus/reference/preprocess_partitions.md) | Validates supermatrix dimensions, taxon labels and partition coordinates with `RAxML-NG --check` prior to model selection. | Kozlov *et al*. (2019) |
| [`run_modeltest_ng()`](https://beeamerino.github.io/PhyloCactus/reference/run_modeltest_ng.md) | Selects the best-fitting nucleotide substitution model for each supermatrix partition in `ModelTest-NG` under the corrected Akaike information criterion (`AICc`). | Hurvich & Tsai (1989); Darriba *et al*. (2020) |
| [`build_constraint_scaffold()`](https://beeamerino.github.io/PhyloCactus/reference/build_constraint_scaffold.md) | Constructs the multifurcating constraint tree that fixes 21 lineage monophyly groups, deep nodes of Cactaceae, tribal order inside Opuntioideae and Cactoideae, and outgroup family bipartitions synthesized from published trees. Its manual page enumerates every imposed bipartition alongside the intrageneric and basal relationships left unconstrained for the sequence alignments to resolve. | Hernández-Hernández *et al*. (2014); Guerrero *et al*. (2019); Zuntini *et al*. (2024); de Vos *et al*. (2025) |
| [`calculate_ml_tree()`](https://beeamerino.github.io/PhyloCactus/reference/calculate_ml_tree.md) | Infers the ML tree in `RAxML-NG` under partition-specific substitution models and the constraint tree, starting from 25 random and 25 parsimony trees by default. | Kozlov *et al*. (2019) |
| [`map_branch_supports()`](https://beeamerino.github.io/PhyloCactus/reference/map_branch_supports.md) | Projects Felsenstein bootstrap proportions (`FBP`) and transfer bootstrap expectation (`TBE`) from non-parametric bootstrap replicates onto internal nodes of the ML tree. | Felsenstein (1985); Lemoine *et al*. (2018) |

### Stage 2: divergence time estimation

| Function | Description | Reference |
|:---|:---|:---|
| [`rescale_tree()`](https://beeamerino.github.io/PhyloCactus/reference/rescale_tree.md) | Multiplies ML branch lengths by a scalar constant before `treePL` optimization to improve numerical conditioning of rate parameters without altering near-zero branch clamping. | Smith & O’Meara (2012) |
| [`run_treePL_direct()`](https://beeamerino.github.io/PhyloCactus/reference/run_treePL_direct.md) | Verifies outgroup rooting and executes the `treePL` binary on a generated penalized-likelihood configuration file. | Smith & O’Meara (2012) |
| [`run_treePL_cv()`](https://beeamerino.github.io/PhyloCactus/reference/run_treePL_cv.md) | Runs `treePL` random-subsample cross-validation across a grid of smoothing values, classifies the resulting chi-square curve shape, and dates the tree at the selected smoothing penalty. | Sanderson (2002); Maurin (2020) |
| [`automate_treePL()`](https://beeamerino.github.io/PhyloCactus/reference/automate_treePL.md) | Tunes `treePL` priming and cross-validation smoothing on the ML tree, generates the point-estimate chronogram, and dates every temporal bootstrap replicate under the selected parameters. | Smith & O’Meara (2012); Maurin (2020) |
| [`evaluate_calibration_schemes()`](https://beeamerino.github.io/PhyloCactus/reference/evaluate_calibration_schemes.md) | Dates or summarizes the ML tree and temporal bootstrap replicates across the three `ACP_root` secondary calibration schemes in `calibrations_bounds.csv` (`53.22`, `41.82` and `37.0 Ma`), extracts `TreeAnnotator` intervals when present, and writes `TABLE_ages_calibration_schemes.csv`. | Arakaki *et al*. (2011); Ramírez-Barahona *et al*. (2020); Zuntini *et al*. (2024); Ramírez-Arriaga *et al*. (2026) |
| [`send_run_notification()`](https://beeamerino.github.io/PhyloCactus/reference/send_run_notification.md) | Dispatches an optional SMTP completion summary via `blastula` reporting elapsed runtime, exit status and output paths without halting execution if mail delivery fails. | `blastula` R package, <https://github.com/rstudio/blastula> |

### Stage 3: visualization, figure styling and IUCN Red List synthesis

| Function | Description | Reference |
|:---|:---|:---|
| [`integrate_publication_tree()`](https://beeamerino.github.io/PhyloCactus/reference/integrate_publication_tree.md) | Maps `FBP` values and constrained-node status onto the ML tree and chronogram, collapsing unconstrained nodes below `collapse_cutoff = 0.70` into soft polytomies for publication graphics. | Hillis & Bull (1993) |
| [`get_iucn_data()`](https://beeamerino.github.io/PhyloCactus/reference/get_iucn_data.md) | Queries the IUCN Red List API v4 via `rredlist` with local caching to retrieve species categories, criteria, population trends, national occurrences, endemism, habitats and threat classes. | Gearty & Chamberlain (2025); IUCN (2026) |
| [`summarise_iucn_registry()`](https://beeamerino.github.io/PhyloCactus/reference/summarise_iucn_registry.md) | Filters the Module 11 species table down to redistributable IUCN Red List categories and aggregated counts by country endemism, threat class and habitat class in compliance with IUCN terms of use. | IUCN (2026) |
| [`scale_fill_iucn()`](https://beeamerino.github.io/PhyloCactus/reference/scale_fill_iucn.md) | Supplies a `ggplot2` discrete fill scale matching official IUCN Red List category hex colours. | IUCN (2026) |
| [`theme_phylocactus()`](https://beeamerino.github.io/PhyloCactus/reference/theme_phylocactus.md) | Applies the unified `ggplot2` minimal theme (`phylocactus_colours("theme")` light-grey panel, white major/minor grid, italic axis titles, bold strip headers) shared across package vignettes and manuscript figures. | This package |
| [`phylocactus_colours()`](https://beeamerino.github.io/PhyloCactus/reference/phylocactus_colours.md) | Returns colour-vision-validated hex palettes by semantic role (`"categorical"`, `"outcome"`, `"state"`, `"sequential"`, `"support"`, `"neutral"`, `"theme"`, `"iucn"`, `"trees"`). | This package |
| [`phylocactus_panel_tags()`](https://beeamerino.github.io/PhyloCactus/reference/phylocactus_panel_tags.md) | Standardizes multi-panel `patchwork` tag sequences (`A`, `B`, …) controlled globally through `phylocactus.tag_levels`, `phylocactus.tag_prefix` and `phylocactus.tag_suffix`. | This package |

### Stage 4: phylogenetic validation and tree space

| Function | Description | Reference |
|:---|:---|:---|
| [`validate_phylogenies()`](https://beeamerino.github.io/PhyloCactus/reference/validate_phylogenies.md) | Evaluates topological agreement between the ML tree (or chronogram) and published trees across four shared-taxon comparison sets (`A1` to `A4`) using normalized Robinson-Foulds (`RF`, with and without constrained bipartitions) and Different Phylogenetic Information (`DPI`) distances. | Robinson & Foulds (1981); Smith (2020) |
| [`plot_tree_space()`](https://beeamerino.github.io/PhyloCactus/reference/plot_tree_space.md) | Renders the four-panel classical multidimensional scaling (`MDS`) projection of pairwise `RF` or `DPI` distances from `SUPP_tree_space_coordinates.csv` with positive-eigenvalue axis variance percentages, [`coord_fixed()`](https://ggplot2.tidyverse.org/reference/coord_fixed.html) geometry and chronological taxon-count legend labels. | Robinson & Foulds (1981); Smith (2020) |

### Stage 5: reference library assembly and curation

| Function | Description | Reference |
|:---|:---|:---|
| [`assemble_barcoding_dataset()`](https://beeamerino.github.io/PhyloCactus/reference/assemble_barcoding_dataset.md) | Maps Stage 1 `phylotaR` clusters to target loci, trims records exceeding 2,000 bp to canonical amplicon boundaries, reconciles names strictly against the Caryophyllales.org checklist (`on_missing = "drop"`), logs provenance tables, and optionally appends user FASTA records. | Bennett *et al*. (2018); Wang *et al*. (2026) |
| [`curate_barcoding_markers()`](https://beeamerino.github.io/PhyloCactus/reference/curate_barcoding_markers.md) | Aligns candidate reference sequences per locus with `MAFFT`, normalizes strand orientation and masks ambiguous columns with [`DECIPHER::MaskAlignment()`](https://rdrr.io/pkg/DECIPHER/man/MaskAlignment.html). | Katoh & Standley (2013); Wright (2024) |
| [`screen_barcoding_markers()`](https://beeamerino.github.io/PhyloCactus/reference/screen_barcoding_markers.md) | Retains loci meeting minimum multi-sequence species coverage for the reference library while flagging substitution saturation (`K80` gamma slope) and potential paralogy without automatic locus removal. | Kimura (1980); Jin & Nei (1990) |
| [`finalize_barcoding_library()`](https://beeamerino.github.io/PhyloCactus/reference/finalize_barcoding_library.md) | Removes curated outlier accessions, collapses identical intraspecific haplotypes per locus and writes the finalized `LIB_<locus>.fasta` reference alignments. | This package |
| [`extract_barcoding_plastome_loci()`](https://beeamerino.github.io/PhyloCactus/reference/extract_barcoding_plastome_loci.md) | Extracts target plastid loci from annotated GenBank plastomes to supplement underrepresented species without duplicating specimens already present in the Sanger library. | This package |
| [`barcoding_outgroup_taxids()`](https://beeamerino.github.io/PhyloCactus/reference/barcoding_outgroup_taxids.md) | Supplies NCBI Taxonomy IDs for the six sister-family genera in Anacampserotaceae, Portulacaceae and Talinaceae used in negative outgroup specificity controls. | Nyffeler & Eggli (2010) |

### Stage 5: cross-validation and threshold calibration

| Function | Description | Reference |
|:---|:---|:---|
| [`build_barcoding_folds()`](https://beeamerino.github.io/PhyloCactus/reference/build_barcoding_folds.md) | Generates stratified cross-validation folds under scheme `E` (leave-one-sequence-out species query when conspecific sequences remain) and scheme `G` (leave-one-species-out genus query). | Meyer & Paulay (2005); Murali *et al*. (2018) |
| [`analyze_barcode_gap()`](https://beeamerino.github.io/PhyloCactus/reference/analyze_barcode_gap.md) | Computes maximum intraspecific and minimum interspecific nearest-neighbour distances per locus under uncorrected *p*-distance and `K80` to diagnose barcoding gaps without imposing fixed distance cutoffs. | Kimura (1980); Meyer & Paulay (2005) |
| [`classify_barcoding_folds()`](https://beeamerino.github.io/PhyloCactus/reference/classify_barcoding_folds.md) | Evaluates cross-validation folds in parallel using `MAFFT --add` nearest-neighbour distance or `IdTaxa` k-mer classification across three decision states. | Katoh & Frith (2012); Murali *et al*. (2018) |
| [`generate_barcoding_job_scripts()`](https://beeamerino.github.io/PhyloCactus/reference/generate_barcoding_job_scripts.md) | Writes SLURM job-array submission scripts and chunked R worker wrappers for distributed fold classification on high-performance computing clusters. | This package |
| [`merge_barcoding_chunks()`](https://beeamerino.github.io/PhyloCactus/reference/merge_barcoding_chunks.md) | Concatenates distributed SLURM fold outputs into unified prediction tables and verifies that every validation query appears exactly once. | This package |
| [`run_barcoding_controls()`](https://beeamerino.github.io/PhyloCactus/reference/run_barcoding_controls.md) | Executes three negative controls testing label permutation (`"CN1"`), sister-family Portulacineae outgroup rejection (`"CN2"`) and full-library resubstitution bias (`"CN3"`). | Nyffeler & Eggli (2010); Murali *et al*. (2018) |
| [`sweep_barcoding_threshold()`](https://beeamerino.github.io/PhyloCactus/reference/sweep_barcoding_threshold.md) | Sweeps nearest-neighbour distance or `IdTaxa` confidence cutoffs across validation folds to calibrate per-locus operating species thresholds. | Meyer & Paulay (2005); Murali *et al*. (2018) |
| [`summarise_barcoding_metrics()`](https://beeamerino.github.io/PhyloCactus/reference/summarise_barcoding_metrics.md) | Tabulates per-locus and per-scheme counts and precision/recall rates across correct species, correct genus, wrong species, wrong genus and taxonomic abstention (`no answer`). | Murali *et al*. (2018) |
| [`summarise_barcoding_genus_discrimination()`](https://beeamerino.github.io/PhyloCactus/reference/summarise_barcoding_genus_discrimination.md) | Computes genus-specific species discrimination and abstention rates per locus from validation folds for side-by-side display inside specimen identification reports. | Murali *et al*. (2018) |

### Stage 5: specimen identification and reporting

| Function | Description | Reference |
|:---|:---|:---|
| [`identify_barcoding_query()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_query.md) | Classifies Sanger sequences (FASTA, GenBank flat file or named character vector) locus by locus with `IdTaxa` into species assignment, genus assignment or taxonomic abstention (`no answer`), and writes CSV and HTML outputs. | Murali *et al*. (2018) |
| [`identify_barcoding_samples()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_samples.md) | Dispatches a multi-specimen sample sheet automatically across the sequence, genome-assembly and raw-read identification workflows according to each row’s input format. | Murali *et al*. (2018) |
| [`identify_barcoding_assembly()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_assembly.md) | Maps the 15 reference loci onto a genome or plastome assembly with `minimap2`, extracts matched regions via `samtools` and passes them to [`identify_barcoding_query()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_query.md). | Li (2018); Danecek *et al*. (2021) |
| [`identify_barcoding_reads()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_reads.md) | Trims paired-end Illumina reads with `fastp`, assembles plastome and nuclear ribosomal contigs de novo with `GetOrganelle`, and classifies recovered loci with `IdTaxa`. | Chen *et al*. (2018); Jin *et al*. (2020) |
| [`report_barcoding_identification()`](https://beeamerino.github.io/PhyloCactus/reference/report_barcoding_identification.md) | Compiles a self-contained HTML diagnostic report containing per-locus confidence scores, multi-locus consensus or conflict status, congeneric library coverage and run provenance. | This package |
| [`plot_barcoding_identification()`](https://beeamerino.github.io/PhyloCactus/reference/plot_barcoding_identification.md) | Reconstructs the per-locus `IdTaxa` confidence plot (canonical `12` plastid + `3` nuclear locus order, genus open circles and species filled circles, genus dashed line, per-locus species threshold ticks omitting `*rbcL*`) and congeneric library sampling heatmap from saved report CSV tables. | This package |
| [`plot_barcoding_identification_summary()`](https://beeamerino.github.io/PhyloCactus/reference/plot_barcoding_identification_summary.md) | Displays multi-specimen identification outcomes side by side across the canonical `12` plastid + `3` nuclear locus grid, distinguishing species calls, genus calls, taxonomic abstention (`no answer`) on present loci and physical absence (`Locus not in query`). | This package |
| [`evaluate_identification_rates()`](https://beeamerino.github.io/PhyloCactus/reference/evaluate_identification_rates.md) | Benchmarks [`identify_barcoding_query()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_query.md) against two unthresholded baselines (`BLAST+` `megablast` top hit and `MAFFT --add` nearest neighbour) on held-out library records with same-specimen records removed (`specimen_voucher`, `isolate` or accession), and writes `TABLE_rates.csv` and `RESULT_rates.txt`. | Meier *et al*. (2006); Camacho *et al*. (2009); Katoh & Frith (2012); Murali *et al*. (2018) |

## Manual pages and diagnostic helpers

Every exported function in `PhyloCactus` (`0.5.10`) provides an R help
page detailing argument defaults, input directory contracts, output
schemas and literature citations.

``` r

library(PhyloCactus)

?run_alignment_pipeline
?calculate_ml_tree
?automate_treePL
```

Auxiliary diagnostic helpers invoked inside individual tutorials,
including
[`check_calibration_consistency()`](https://beeamerino.github.io/PhyloCactus/reference/check_calibration_consistency.md),
[`report_bound_adherence()`](https://beeamerino.github.io/PhyloCactus/reference/report_bound_adherence.md),
[`classify_constrained_nodes()`](https://beeamerino.github.io/PhyloCactus/reference/classify_constrained_nodes.md),
[`audit_calibration_support()`](https://beeamerino.github.io/PhyloCactus/reference/audit_calibration_support.md),
[`check_bs_convergence()`](https://beeamerino.github.io/PhyloCactus/reference/check_bs_convergence.md)
and
[`report_smoothing_sensitivity()`](https://beeamerino.github.io/PhyloCactus/reference/report_smoothing_sensitivity.md),
are documented in their respective manual pages and demonstrated in
Tutorials 2 through 4.

## References

- Arakaki *et al*., 2011. Contemporaneous and recent radiations of the
  world’s major succulent plant lineages. *Proceedings of the National
  Academy of Sciences of the United States of America*, 108(20),
  8379–8384. <https://doi.org/10.1073/pnas.1100628108>
- Bennett *et al*., 2018. phylotaR: an automated pipeline for retrieving
  orthologous DNA sequences from GenBank in R. *Life*, 8(2), 20.
  <https://doi.org/10.3390/life8020020>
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
- de Vos *et al*., 2025. Phylogenomics and classification of Cactaceae
  based on hundreds of nuclear genes. *Plant Systematics and Evolution*,
  311(5), 28. <https://doi.org/10.1007/s00606-025-01948-z>
- Felsenstein, 1985. Confidence limits on phylogenies: an approach using
  the bootstrap. *Evolution*, 39(4), 783–791.
  <https://doi.org/10.1111/j.1558-5646.1985.tb00420.x>
- Gearty & Chamberlain, 2025. rredlist: ‘IUCN’ Red List Client. *R
  package version 1.1.1*.
  <https://doi.org/10.32614/CRAN.package.rredlist>
- Guerrero *et al*., 2019. Phylogenetic relationships and evolutionary
  trends in the cactus family. *Journal of Heredity*, 110(1), 4–21.
  <https://doi.org/10.1093/jhered/esy064>
- Hernández-Hernández *et al*., 2014. Beyond aridification: multiple
  explanations for the elevated diversification of cacti in the New
  World Succulent Biome. *New Phytologist*, 202(4), 1382–1397.
  <https://doi.org/10.1111/nph.12752>
- Hillis & Bull, 1993. An empirical test of bootstrapping as a method
  for assessing confidence in phylogenetic analysis. *Systematic
  Biology*, 42(2), 182–192. <https://doi.org/10.1093/sysbio/42.2.182>
- Hurvich & Tsai, 1989. Regression and time series model selection in
  small samples. *Biometrika*, 76(2), 297–307.
  <https://doi.org/10.1093/biomet/76.2.297>
- IUCN, 2026. *The IUCN Red List of Threatened Species*. Version 2026-1.
  Accessed 2026-10-15. <https://www.iucnredlist.org>
- Jin & Nei, 1990. Limitations of the evolutionary parsimony method of
  phylogenetic analysis. *Molecular Biology and Evolution*, 7(1),
  82–102. <https://doi.org/10.1093/oxfordjournals.molbev.a040588>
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
- Kozlov *et al*., 2019. RAxML-NG: a fast, scalable and user-friendly
  tool for maximum likelihood phylogenetic inference. *Bioinformatics*,
  35(21), 4453–4455. <https://doi.org/10.1093/bioinformatics/btz305>
- Lemoine *et al*., 2018. Renewing Felsenstein’s phylogenetic bootstrap
  in the era of big data. *Nature*, 556(7702), 452–456.
  <https://doi.org/10.1038/s41586-018-0043-0>
- Li, 2018. Minimap2: pairwise alignment for nucleotide sequences.
  *Bioinformatics*, 34(18), 3094–3100.
  <https://doi.org/10.1093/bioinformatics/bty191>
- Maurin, 2020. An empirical guide for producing a dated phylogeny with
  treePL in a maximum likelihood framework. *arXiv preprint
  arXiv:2008.07054*. <https://doi.org/10.48550/arXiv.2008.07054>
- Meier *et al*., 2006. DNA barcoding and taxonomy in Diptera: a tale of
  high intraspecific variability and low identification success.
  *Systematic Biology*, 55(5), 715–728.
  <https://doi.org/10.1080/10635150600969864>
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
- Paradis & Schliep, 2019. ape 5.0: an environment for modern
  phylogenetics and evolutionary analyses in R. *Bioinformatics*, 35(3),
  526–528. <https://doi.org/10.1093/bioinformatics/bty633>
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
- Smith, 2020. Information theoretic generalized Robinson–Foulds metrics
  for comparing phylogenetic trees. *Bioinformatics*, 36(20), 5007–5013.
  <https://doi.org/10.1093/bioinformatics/btaa614>
- Smith & O’Meara, 2012. treePL: divergence time estimation using
  penalized likelihood for large phylogenies. *Bioinformatics*, 28(20),
  2689–2690. <https://doi.org/10.1093/bioinformatics/bts492>
- Wang *et al*., 2026. phylotaR: Automated Phylogenetic Sequence Cluster
  Identification from ‘GenBank’. *R package version 1.3.0*.
  <https://docs.ropensci.org/phylotaR/>
- Wright, 2024. Fast and flexible search for homologous biological
  sequences with DECIPHER v3. *The R Journal*, 16(2), 191–200.
  <https://doi.org/10.32614/RJ-2024-022>
- Zuntini *et al*., 2024. Phylogenomics and the rise of the angiosperms.
  *Nature*, 629(8013), 843–850.
  <https://doi.org/10.1038/s41586-024-07324-0>
