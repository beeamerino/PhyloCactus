# Final Marker Integration, Taxonomic Cleaning, and Ingroup-Outgroup Partitioning

Integrates independently curated ingroup and outgroup sequence datasets,
standardizes species binomials against the accepted checklist (Korotkova
*et al*. 2021), writes per-run checklist provenance metadata to
`tables/TABLE_checklist_provenance.json`, and exports decoupled FASTA
sequence directories (`cleaned_markers_ingroup/`,
`cleaned_markers_outgroup/`, `cleaned_markers_joint/`). Computes
isolated molecular informativeness metrics (tips, length, variable
sites, parsimony informative sites, GC content, and missingness) for the
focal ingroup radiation to avoid outgroup-driven inflation artifacts.

## Usage

``` r
integrate_and_clean_markers(
  ingroup_dir,
  outgroup_dir,
  output_dir,
  accepted_list_file,
  metadata_in_file,
  metadata_out_file,
  marker_aliases = NULL,
  readmit_markers = NULL,
  readmit_dir = NULL,
  drop_report = TRUE,
  homology_check = TRUE,
  homology_k20_min = 0.05,
  homology_k10_min = 0.15
)
```

## Arguments

- ingroup_dir:

  Character. Path to directory containing filtered ingroup FASTA
  alignments.

- outgroup_dir:

  Character. Path to directory containing filtered outgroup FASTA
  alignments.

- output_dir:

  Character. Root destination directory for cleaned FASTA outputs and
  diagnostic tables.

- accepted_list_file:

  Character. Path to accepted botanical checklist CSV or Excel file
  (e.g., `CactaceaeFullList_2026_07_01_Beatriz_Merino.xlsx`).

- metadata_in_file:

  Character. Path to ingroup accession occupancy metadata CSV file.

- metadata_out_file:

  Character. Path to outgroup accession occupancy metadata CSV file.

- marker_aliases:

  Named character vector or `NULL`. Renames outgroup markers onto their
  ingroup counterpart before the two sets are joined, as
  `c(trnL = "trnL_trnF")`. Names and values are normalized the same way
  the filenames are, so either spelling works.

  The two `phylotaR` runs cluster independently, so the same region can
  be named differently in each: the outgroup carries two `trnL`
  accessions of the trnL intron, which is the first half of the ingroup
  `trnL-trnF` amplicon, and they share 63% of their 20-mers with it.
  Aliasing is a homology claim and has to be evidenced, not assumed from
  the name: outgroup `ndhF` shares no 20-mer with ingroup `ndhF-rpl32`
  despite the obvious resemblance, because the two datasets cover
  different parts of the gene. Defaults to `NULL`.

- readmit_markers:

  Character vector or `NULL`. Markers that
  [`run_marker_screening()`](https://beeamerino.github.io/PhyloCactus/reference/run_marker_screening.md)
  rejected and that are brought back into the joint dataset because they
  connect the outgroup to the ingroup, read from `readmit_dir`. This is
  a different question from the one Module 3 answers. A marker brought
  back for this reason must be homologous on both sides; check
  `TABLE_marker_homology_check.csv` (`homology_check = TRUE`) before
  readmitting it. Defaults to `NULL`.

- readmit_dir:

  Character or `NULL`. Directory holding the pre-screening ingroup
  alignments, normally `2_MAFFT_Cactaceae/alignments`. Required when
  `readmit_markers` is supplied. Defaults to `NULL`.

- drop_report:

  Logical. Write `tables/TABLE_outgroup_markers_dropped.csv` listing the
  outgroup markers that have no ingroup counterpart, with their sequence
  counts, and warn about them. The joint marker set is the ingroup's, so
  those markers leave the analysis at this point; a run takes hours and
  a console warning alone scrolls away. Defaults to `TRUE`.

- homology_check:

  Logical. For every marker present on both sides, measure the fraction
  of outgroup k-mers that occur in the ingroup sequences of the same
  name, write `tables/TABLE_marker_homology_check.csv`, and warn about
  the markers that share almost none. The measure is alignment-free, so
  it distinguishes sequences that are hard to align from sequences that
  are not the same region. Reported, never blocking. Defaults to `TRUE`.

- homology_k20_min, homology_k10_min:

  Numeric. A marker is flagged `no_detectable_homology` when it falls
  below **both**, at `k = 20` and `k = 10` respectively. In the
  reference dataset the markers that pass (`rpL16`, `trnL_trnF`, `matK`
  and `rbcL`) return 0.26 to 0.58 at `k = 20`; the lowest, `trnS_trnG`,
  returns 0.013 at `k = 20` and 0.22 at `k = 10`, so it is not flagged.
  Default to `0.05` and `0.15`.

## Value

A data frame with the marker summary, with separate ingroup and joint
metrics.

## Accessions

Module 1 writes each record as `Genus_species|accession` (from 0.5.6),
and each record is joined to its own row of `metadata_in_file` or
`metadata_out_file` on that accession and the marker. The accession
reported in `TABLE_species_marker_sid_matrix.csv`,
`TABLE_duplicate_resolution_species_marker.csv` (`sid_selected`) and,
through the column `exported` of
`TABLE_sequence_registry_with_acceptance.csv`, in the tables of
[`run_concatenation_pipeline()`](https://beeamerino.github.io/PhyloCactus/reference/run_concatenation_pipeline.md)
is the accession of the record written to the cleaned FASTA files. Those
files keep the species alone as header, as before 0.5.6, so that the
later stages and the terminal labels do not change.
`TABLE_duplicate_resolution_species_marker.csv` lists the species and
markers with more than one GenBank accession in the metadata
(`n_accessions`, of which Module 1 kept one; `sid_candidates`) or more
than one FASTA record at this stage (`n_fasta_records`). A header
without an accession (FASTA files written before 0.5.6) is joined on
species and marker, as up to 0.5.5, and a warning says that the
accession reported for such a record is not tied to its sequence when
the species has more than one accession of the marker.

## Alias collisions

`marker_aliases` can point two source files at the same `marker_key`.
When both carry a record for the same species, that species appears
twice in the exported marker (up to 0.5.5 under one FASTA header), and
the downstream matrix assembly resolves the duplication by file order,
silently and in favor of whichever record sorts first, which is not
necessarily the more informative one. The duplicates are therefore
resolved here by an explicit rule: the record with the greatest number
of non-gap sites is retained, ties are broken on the source file name so
that the outcome does not depend on the order in which the directory was
listed, every competing record is written to
`tables/TABLE_alias_collisions_resolved.csv` with its source file, its
length and whether it was retained, and a warning names the affected
species. The records are compared on the species part of the header,
before `|`.

## References

Korotkova, N., Aquino, D., Arias, S., Eggli, U., Franck, A.,
Gómez-Hinostrosa, C., Guerrero, P. C., Hernández, H. M., Kohlbecker, A.,
Köhler, M., Luther, K., Majure, L. C., Müller, A., Metzing, D.,
Nyffeler, R., Sánchez, D., Schlumpberger, B. O., & Berendsohn, W. G.
(2021). Cactaceae at Caryophyllales.org – a dynamic online species-level
taxonomic backbone for the family. *Willdenowia*, 51(2), 251–270.
[doi:10.3372/wi.51.51208](https://doi.org/10.3372/wi.51.51208)

## Examples

``` r
# Needs the folders of a run
if (FALSE) { # \dontrun{
integrate_and_clean_markers("3_Saturation/filtered_markers",
                            "3_Saturation_Outgroup/filtered_markers",
                            output_dir = "4_Cleaned")
} # }
```
