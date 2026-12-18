# Draw the answers of several identifications side by side

Displays one row per identification across the complete canonical locus
grid (`12` plastid loci alphabetical followed by `3` nuclear loci
alphabetical, separated by a dotted compartment rule), distinguishing
present loci (`Species`, `Genus`, `No answer`) from `Locus not in query`
(bordered white tile when a locus had no overlap in the query or is
absent from the query table). A cross marks a locus named at genus rank
only by rule (reason `genus_only_locus`, argument `genus_only_loci` of
[`identify_barcoding_query()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_query.md)).
The summary reading of each identification (one species, one genus, a
conflict or no answer) is written next to its name. When a locus was
found in more than one region of a query, the cell shows its most
informative row.

## Usage

``` r
plot_barcoding_identification_summary(answers)
```

## Arguments

- answers:

  Named list. Each element is the answer table of one identification
  (`REPORT_<run_name>_answer.csv` or its path, as in
  [`plot_barcoding_identification()`](https://beeamerino.github.io/PhyloCactus/reference/plot_barcoding_identification.md));
  the names label the rows.

## Value

A `ggplot` object; its data hold one row per identification and locus in
the grid, with the columns `example`, `locus`, `state` (`"1"`, `"2"`,
`"3"` or `"not_in_query"`), `genus_only` and `answer`. Nothing is
written.

## See also

[`plot_barcoding_identification()`](https://beeamerino.github.io/PhyloCactus/reference/plot_barcoding_identification.md).

## Examples

``` r
if (FALSE) { # \dontrun{
plot_barcoding_identification_summary(list(
  "MN517611.1" = "11_barcoding/10_identify/REPORT_MN517611.1_answer.csv",
  "LT745702.1" = "11_barcoding/10_identify/REPORT_LT745702.1_answer.csv"))
} # }
```
