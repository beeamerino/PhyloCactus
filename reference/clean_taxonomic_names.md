# Reconcile and Validate Taxonomic Nomenclature

Reconciles sequence names with an accepted checklist (for example the
Caryophyllales.org checklist; Korotkova *et al*. 2021). Keeps the
sequences whose name matches a name in the checklist, ignoring
differences in spaces, hyphens and underscores, renames them to the
spelling of the checklist, and retains the first sequence in input order
per accepted name. Synonyms and approximate matches are not resolved. By
default (`on_missing = "drop"`), sequences whose name is not in the
checklist are dropped; with `on_missing = "flag"`, unmatched sequences
are retained under their original name field and flagged in the
accession report.

## Usage

``` r
clean_taxonomic_names(
  raw_input_fasta,
  checklist_path,
  output_clean_dir,
  force_process = FALSE,
  on_missing = c("drop", "flag")
)
```

## Arguments

- raw_input_fasta:

  Character. Path to input FASTA file containing raw GenBank sequence
  accessions.

- checklist_path:

  Character. Path to accepted taxonomic checklist CSV or Excel file.

- output_clean_dir:

  Character. Directory path where standardized FASTA sequence output and
  audit files will be saved.

- force_process:

  Logical. Force reprocessing if output cached files exist? Defaults to
  `FALSE`.

- on_missing:

  Character. Action for records whose name is absent from the checklist:
  `"drop"` (default) excludes them and records `"dropped"`, whereas
  `"flag"` retains them under their original name field and records
  `"flagged"`.

## Value

Character string path to the generated FASTA file with standardized
species binomials.

## Details

Alongside `<marker>_clean_names.fasta`, every run writes two audit files
in `output_clean_dir`: `<marker>_clean_names_provenance.json` (checklist
file name, export date, `checklist_md5`, number of checklist names read,
`PhyloCactus` version, ISO-8601 run timestamp, `input_fasta_md5` and
`on_missing`, checked on repeat calls when `force_process = FALSE`) and
`<marker>_clean_names_dropped_or_flagged.csv` (`accession`,
`original_name`, `reason`, `locus`, `action` and `selection_criterion`),
classifying each unmatched or deduplicated record as
`"provisional_name"` (open nomenclature such as `sp.`, `spp.`, `aff.`,
`cf.`, `hybr.`, hybrid formulas or alphanumeric isolate codes),
`"not_in_checklist"` (binomials or trinomials absent from the accepted
checklist) or `"duplicate_name"` (subsequent records of an already
represented name, with the selection criterion recorded). When no record
is dropped or flagged, an empty CSV with the same header is written.

## References

Korotkova, N., Aquino, D., Arias, S., Eggli, U., Franck, A.,
Gómez-Hinostrosa, C., Guerrero, P. C., Hernández, H. M., Kohlbecker, A.,
Köhler, M., Luther, K., Majure, L. C., Müller, A., Metzing, D.,
Nyffeler, R., Sánchez, D., Schlumpberger, B. O., & Berendsohn, W. G.
(2021). Cactaceae at Caryophyllales.org – a dynamic online species-level
taxonomic backbone for the family. *Willdenowia*, 51(2), 251-270.
[doi:10.3372/wi.51.51208](https://doi.org/10.3372/wi.51.51208)

## Examples

``` r
if (FALSE) { # \dontrun{
clean_taxonomic_names(
  raw_input_fasta = "marker_rbcl.fasta",
  checklist_path = phylocactus_checklist(),
  output_clean_dir = "cleaned_names"
)
} # }
```
