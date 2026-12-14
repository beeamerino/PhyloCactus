# Tutorial 7: Core pipeline functions and methodological dictionary

## Abstract

This page lists the main functions of the `PhyloCactus` workflow,
grouped by stage, with the method each one implements and its primary
reference. Arguments and return values are documented in the manual
pages and in the `pkgdown` reference index.

## Complete pipeline execution workflow

The functions below are grouped by the stage of the workflow in which
they run.

### Sequence assembly

| Function | Description | Reference |
|:---|:---|:---|
| [`assemble_ingroup_phylotar()`](https://beeamerino.github.io/PhyloCactus/reference/assemble_ingroup_phylotar.md) | Retrieves sequence clusters for the ingroup (Cactaceae, NCBI Taxonomy ID 3593) from GenBank with `phylotaR`. Clusters are formed by sequence similarity, not by GenBank locus annotations; gene-name synonyms are mapped with `genes_map.csv`, clusters with more than `min_species` species are retained, and a curated list of excluded accessions is applied. | Bennett et al. (2018) |
| [`assemble_outgroup_phylotar()`](https://beeamerino.github.io/PhyloCactus/reference/assemble_outgroup_phylotar.md) | Retrieves sequence clusters for the outgroup genera of Anacampserotaceae, Portulacaceae and Talinaceae, for the loci selected in the ingroup. | Bennett et al. (2018) |
| [`fetch_genbank_metadata()`](https://beeamerino.github.io/PhyloCactus/reference/fetch_genbank_metadata.md) | Retrieves the organism name and definition line of each GenBank accession through [`ape::read.GenBank()`](https://rdrr.io/pkg/ape/man/read.GenBank.html), in batches with retries, and caches them. | Paradis & Schliep (2019) |

### Alignment and quality control

| Function | Description | Reference |
|:---|:---|:---|
| [`run_alignment_pipeline()`](https://beeamerino.github.io/PhyloCactus/reference/run_alignment_pipeline.md) | Aligns each locus with `MAFFT` and masks poorly aligned columns with [`DECIPHER::MaskAlignment()`](https://rdrr.io/pkg/DECIPHER/man/MaskAlignment.html). | Katoh & Standley (2013); Wright (2024) |
| [`run_marker_screening()`](https://beeamerino.github.io/PhyloCactus/reference/run_marker_screening.md) | Screens each locus alignment for coverage, length and substitution saturation, by regressing uncorrected p-distance against the gamma-corrected K80 distance, with a gamma shape of 1 (`gamma_shape`). The slope thresholds (0.3 to flag, 0.5 to keep) were set with that shape. The slope threshold below which a locus is rejected is a `PhyloCactus` criterion, not a published saturation test; the references cover the distance model only. | Kimura (1980); Jin & Nei (1990) |
| [`clean_taxonomic_names()`](https://beeamerino.github.io/PhyloCactus/reference/clean_taxonomic_names.md) | Keeps the sequences whose name matches the checklist of Cactaceae, ignoring differences in spaces, hyphens and underscores, renames them to the checklist spelling, retains one sequence per accepted name (`on_missing = "drop"` by default, without synonym or approximate matching), and writes `<marker>_clean_names_provenance.json` and `<marker>_clean_names_dropped_or_flagged.csv`. | Korotkova et al. (2021) |
| [`integrate_and_clean_markers()`](https://beeamerino.github.io/PhyloCactus/reference/integrate_and_clean_markers.md) | Joins filtered ingroup and outgroup alignments to their accession metadata, standardizes ingroup names against the checklist, writes `TABLE_checklist_provenance.json` and the sequence registries, and exports decoupled ingroup, outgroup and joint FASTA alignments. |  |
| [`run_joint_realignment()`](https://beeamerino.github.io/PhyloCactus/reference/run_joint_realignment.md) | Realigns each locus with `MAFFT` after the ingroup and outgroup sequences are combined. | Katoh & Standley (2013) |

### Supermatrix

| Function | Description | Reference |
|:---|:---|:---|
| [`run_concatenation_pipeline()`](https://beeamerino.github.io/PhyloCactus/reference/run_concatenation_pipeline.md) | Concatenates the locus alignments into a supermatrix and writes partition maps in RAxML format (read by `RAxML-NG`, `ModelTest-NG` and `IQ-TREE`) and NEXUS format, with configuration files for `PartitionFinder2` and `MrBayes`. | Not applicable |

### Model selection and maximum-likelihood inference

| Function | Description | Reference |
|:---|:---|:---|
| [`preprocess_partitions()`](https://beeamerino.github.io/PhyloCactus/reference/preprocess_partitions.md) | Checks the supermatrix and partition map with `RAxML-NG` before model selection. | Kozlov et al. (2019) |
| [`run_modeltest_ng()`](https://beeamerino.github.io/PhyloCactus/reference/run_modeltest_ng.md) | Selects a substitution model for each partition with `ModelTest-NG` under the AICc. | Darriba et al. (2020) |
| [`build_constraint_scaffold()`](https://beeamerino.github.io/PhyloCactus/reference/build_constraint_scaffold.md) | Builds the multifurcating constraint tree of the maximum-likelihood search: the monophyly of 21 groups, the backbone of Cactaceae, the arrangement within Opuntioideae and Cactoideae and the outgroup families, taken from published phylogenies; its help page lists each imposed relationship and those left to the data. | Hernández-Hernández et al. (2014); Guerrero et al. (2019); Zuntini et al. (2024); de Vos et al. (2025) |
| [`calculate_ml_tree()`](https://beeamerino.github.io/PhyloCactus/reference/calculate_ml_tree.md) | Estimates the maximum-likelihood tree with `RAxML-NG` under the partition models and the constraint tree, from 25 random and 25 parsimony starting trees by default. | Kozlov et al. (2019) |
| [`map_branch_supports()`](https://beeamerino.github.io/PhyloCactus/reference/map_branch_supports.md) | Maps Felsenstein bootstrap proportions (FBP) or transfer bootstrap expectation (TBE) from the bootstrap replicates onto the maximum-likelihood tree. | Felsenstein (1985); Lemoine et al. (2018) |

### Divergence time estimation

| Function | Description | Reference |
|:---|:---|:---|
| [`rescale_tree()`](https://beeamerino.github.io/PhyloCactus/reference/rescale_tree.md) | Multiplies all branch lengths by a constant before dating with `treePL`. The factor changes the scale of the rate parameters and the numerical conditioning of the optimization; it does not change which branches `treePL` treats as too short. | Smith & O’Meara (2012) |
| [`run_treePL_direct()`](https://beeamerino.github.io/PhyloCactus/reference/run_treePL_direct.md) | Runs the `treePL` binary on a configuration file, after checking that the tree is rooted. | Smith & O’Meara (2012) |
| [`run_treePL_cv()`](https://beeamerino.github.io/PhyloCactus/reference/run_treePL_cv.md) | Selects the rate-smoothing parameter by cross-validation, classifies the shape of the cross-validation curve, and dates the tree. | Sanderson (2002); Maurin (2020) |
| [`automate_treePL()`](https://beeamerino.github.io/PhyloCactus/reference/automate_treePL.md) | Selects the optimization parameters and the smoothing value by cross-validation on the maximum-likelihood tree, dates it, and applies them to every temporal bootstrap replicate. | Smith & O’Meara (2012); Maurin (2020) |
| [`send_run_notification()`](https://beeamerino.github.io/PhyloCactus/reference/send_run_notification.md) | Sends an email when a long analysis ends, reporting status, timings and output paths. A failure to send does not stop the analysis. | `blastula` R package, <https://github.com/rstudio/blastula> |

### Comparison, figures and IUCN data

| Function | Description | Reference |
|:---|:---|:---|
| [`validate_phylogenies()`](https://beeamerino.github.io/PhyloCactus/reference/validate_phylogenies.md) | Compares the focal tree with published trees using the Robinson-Foulds and Different Phylogenetic Information distances, and projects the distances into tree space by multidimensional scaling. | Robinson & Foulds (1981); Smith (2020) |
| [`integrate_publication_tree()`](https://beeamerino.github.io/PhyloCactus/reference/integrate_publication_tree.md) | Maps support values onto the chronogram and the maximum-likelihood tree and collapses nodes with FBP below 70 (`collapse_cutoff = 0.70`) into polytomies for the publication figures. | Hillis & Bull (1993) |
| [`get_iucn_data()`](https://beeamerino.github.io/PhyloCactus/reference/get_iucn_data.md) | Retrieves the IUCN Red List assessment of a species through `rredlist`: category, criteria, population trend, countries of occurrence, endemism, habitats and threats. | IUCN (2026) |
| [`scale_fill_iucn()`](https://beeamerino.github.io/PhyloCactus/reference/scale_fill_iucn.md) | `ggplot2` fill scale with the standard IUCN Red List category colors. | IUCN (2026) |

### Molecular identification: the library (Tutorial 5, steps 1 to 4)

| Function | Description | Reference |
|:---|:---|:---|
| [`assemble_barcoding_dataset()`](https://beeamerino.github.io/PhyloCactus/reference/assemble_barcoding_dataset.md) | Names the clusters of the `phylotaR` mining of the phylogeny by locus, cuts records over 2000 bases to the extent of the shorter records of their locus, reconciles every name against the checklist (`on_missing = "drop"` by default), writes `TABLE_barcoding_checklist_provenance.json` and `TABLE_barcoding_dropped_or_flagged.csv`, and optionally adds the user’s own sequences. | Bennett et al. (2018) |
| [`curate_barcoding_markers()`](https://beeamerino.github.io/PhyloCactus/reference/curate_barcoding_markers.md) | Aligns each locus with `MAFFT`, puts every sequence on one strand and masks poorly aligned columns, with the parameters of the phylogeny’s ingroup. | Katoh & Standley (2013); Wright (2024) |
| [`screen_barcoding_markers()`](https://beeamerino.github.io/PhyloCactus/reference/screen_barcoding_markers.md) | Decides which loci enter the library by the number of species with two or more sequences, and flags saturation and possible paralogy without excluding. |  |
| [`finalize_barcoding_library()`](https://beeamerino.github.io/PhyloCactus/reference/finalize_barcoding_library.md) | Excludes and declares non-homologous sequences, collapses identical sequences of one species and writes the library, one alignment per locus. |  |
| [`extract_barcoding_plastome_loci()`](https://beeamerino.github.io/PhyloCactus/reference/extract_barcoding_plastome_loci.md) | Crops the library loci from GenBank plastomes as extra records; a plastome does not add a locus that a library record of the same specimen already holds. |  |
| [`barcoding_outgroup_taxids()`](https://beeamerino.github.io/PhyloCactus/reference/barcoding_outgroup_taxids.md) | The NCBI Taxonomy IDs of the six genera of Anacampserotaceae, Portulacaceae and Talinaceae that the outgroup control asks the library about. |  |

### Molecular identification: validation (Tutorial 5, steps 5 to 10)

| Function | Description | Reference |
|:---|:---|:---|
| [`build_barcoding_folds()`](https://beeamerino.github.io/PhyloCactus/reference/build_barcoding_folds.md) | Builds the validation folds: scheme E leaves one sequence out and asks for its species, scheme G leaves a whole species out and asks for its genus. |  |
| [`analyze_barcode_gap()`](https://beeamerino.github.io/PhyloCactus/reference/analyze_barcode_gap.md) | Intraspecific distances and the distance to the nearest neighbour of another species, per locus, uncorrected and K80, with a candidate threshold reported, never imposed. | Meyer & Paulay (2005); Kimura (1980) |
| [`classify_barcoding_folds()`](https://beeamerino.github.io/PhyloCactus/reference/classify_barcoding_folds.md) | Classifies the folds by nearest neighbour (each query added to the training alignment with `MAFFT --add`) or by `IdTaxa`, in three states, in parallel processes of one machine. | Katoh & Frith (2012); Murali et al. (2018) |
| [`generate_barcoding_job_scripts()`](https://beeamerino.github.io/PhyloCactus/reference/generate_barcoding_job_scripts.md) | Writes the SLURM job array and the R script that classify the folds in chunks on a computing cluster. |  |
| [`merge_barcoding_chunks()`](https://beeamerino.github.io/PhyloCactus/reference/merge_barcoding_chunks.md) | Merges the chunks of a cluster run into the tables one process would write, and checks that every query appears once. |  |
| [`run_barcoding_controls()`](https://beeamerino.github.io/PhyloCactus/reference/run_barcoding_controls.md) | Negative controls: label permutation (`"CN1"`, a check that the classifier reaches a label only through its training labels), outgroup queries from the sister lineages (`"CN2"`) and resubstitution bias (`"CN3"`). |  |
| [`sweep_barcoding_threshold()`](https://beeamerino.github.io/PhyloCactus/reference/sweep_barcoding_threshold.md) | Sweeps the threshold of remoteness of the nearest neighbour, or the confidence of `IdTaxa`, and writes the species threshold of each locus used by the identification. |  |
| [`summarise_barcoding_metrics()`](https://beeamerino.github.io/PhyloCactus/reference/summarise_barcoding_metrics.md) | Per locus and scheme: species correct, genus correct, wrong species, wrong genus and unassigned, and precision and recall per class. |  |
| [`summarise_barcoding_genus_discrimination()`](https://beeamerino.github.io/PhyloCactus/reference/summarise_barcoding_genus_discrimination.md) | How well each locus tells apart the species of each genus in the folds, shown in the identification report beside the answer. |  |

### Molecular identification: identifying a sample (Tutorial 5, step 11)

| Function | Description | Reference |
|:---|:---|:---|
| [`identify_barcoding_query()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_query.md) | Identifies sequences (FASTA, GenBank flat file or character vector) against the library, locus by locus, with `IdTaxa`, in three states, and writes the report. | Murali et al. (2018) |
| [`identify_barcoding_samples()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_samples.md) | Identifies every sample of a sample sheet through the route its input type requires. |  |
| [`identify_barcoding_assembly()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_assembly.md) | Maps the library loci onto an assembly with `minimap2`, extracts them with `samtools` and identifies them. | Li (2018); Danecek et al. (2021) |
| [`identify_barcoding_reads()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_reads.md) | Assembles the plastome and the nuclear ribosomal DNA from paired Illumina reads with `fastp` and `GetOrganelle`, then identifies them. | Chen et al. (2018); Jin et al. (2020) |
| [`report_barcoding_identification()`](https://beeamerino.github.io/PhyloCactus/reference/report_barcoding_identification.md) | Writes the self-contained HTML report of a run: answer per locus, agreement between loci, alternatives, sampling of the genus and provenance. |  |
| [`plot_barcoding_identification()`](https://beeamerino.github.io/PhyloCactus/reference/plot_barcoding_identification.md) | Draws the answer per locus of an identification, and the sampling of the named genera, from the tables of its report. |  |
| [`plot_barcoding_identification_summary()`](https://beeamerino.github.io/PhyloCactus/reference/plot_barcoding_identification_summary.md) | Draws the answers of several identifications side by side, one row per identification and one column per locus. |  |

## Conclusion

Each function has a manual page with its arguments, defaults, return
value and references:

``` r

library(PhyloCactus)

?run_alignment_pipeline
?calculate_ml_tree
?automate_treePL
```

The functions used for checks within the tutorials, such as
[`check_calibration_consistency()`](https://beeamerino.github.io/PhyloCactus/reference/check_calibration_consistency.md),
[`report_bound_adherence()`](https://beeamerino.github.io/PhyloCactus/reference/report_bound_adherence.md),
[`classify_constrained_nodes()`](https://beeamerino.github.io/PhyloCactus/reference/classify_constrained_nodes.md),
[`audit_calibration_support()`](https://beeamerino.github.io/PhyloCactus/reference/audit_calibration_support.md)
and
[`report_smoothing_sensitivity()`](https://beeamerino.github.io/PhyloCactus/reference/report_smoothing_sensitivity.md),
are documented in their manual pages and in the tutorials where they are
used.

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
- Meyer & Paulay, 2005. DNA barcoding: error rates based on
  comprehensive sampling. *PLoS Biology*, 3(12), e422.
  <https://doi.org/10.1371/journal.pbio.0030422>
- Murali *et al*., 2018. IDTAXA: a novel approach for accurate taxonomic
  classification of microbiome sequences. *Microbiome*, 6, 140.
  <https://doi.org/10.1186/s40168-018-0521-5>
- Paradis & Schliep, 2019. ape 5.0: an environment for modern
  phylogenetics and evolutionary analyses in R. *Bioinformatics*, 35(3),
  526–528. <https://doi.org/10.1093/bioinformatics/bty633>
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
- Wright, 2024. Fast and flexible search for homologous biological
  sequences with DECIPHER v3. *The R Journal*, 16(2), 191–200.
  <https://doi.org/10.32614/RJ-2024-022>
- Zuntini *et al*., 2024. Phylogenomics and the rise of the angiosperms.
  *Nature*, 629(8013), 843–850.
  <https://doi.org/10.1038/s41586-024-07324-0>
