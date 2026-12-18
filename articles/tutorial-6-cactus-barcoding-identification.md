# Tutorial 6: Identifying a sample

## Abstract

Unknown cactus specimens reach molecular systematics and conservation
laboratories in heterogeneous formats ranging from single Sanger
amplicons and multi-locus voucher submissions to complete plastomes,
nuclear genome assemblies and raw Illumina genome-skim reads. Accurate
extraction of homologous target regions from each format is essential
before any specimen label is trusted, and workflows must keep physically
unsequenced loci distinct from low-confidence taxonomic abstentions.

Using the 15-locus reference library and calibrated per-locus thresholds
constructed in [Tutorial
5](https://beeamerino.github.io/PhyloCactus/articles/tutorial-5-cactus-phylogeny-barcoding.html),
Tutorial 6 (`PhyloCactus` `0.5.10`) walks through eight standalone
public queries and one multi-specimen sample sheet, none of which
belongs to the training library. Each worked example fetches its raw
record from GenBank, NCBI Assembly or the European Nucleotide Archive
(`ENA`) into `examples/`, runs the appropriate Module 14 identification
wrapper, reconstructs its per-locus confidence profile and congeneric
library coverage via
[`plot_barcoding_identification()`](https://beeamerino.github.io/PhyloCactus/reference/plot_barcoding_identification.md),
and links to its self-contained HTML diagnostic report. The complete
executable script is distributed in
`inst/scripts/tutorial-6-cactus-barcoding-identification.R`.

``` r

file.edit(system.file("scripts", "tutorial-6-cactus-barcoding-identification.R", package = "PhyloCactus"))
```

## Worked specimen identifications across input formats

### Before you start

Live execution of the identification calls on a local workstation
requires the finalized Tutorial 5 directories inside the shared
workspace (`11_barcoding/4_library/` from Step 4,
`11_barcoding/9_threshold/` from Step 9 and `11_barcoding/11_metrics/`
from Step 10) together with `rentrez` (Winter, 2017) for programmatic
NCBI downloads. Whole-genome queries in
[`identify_barcoding_assembly()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_assembly.md)
invoke `minimap2` (Li, 2018) and `samtools` (Danecek *et al*., 2021) to
map and slice target loci from FASTA assemblies. Raw Illumina queries in
[`identify_barcoding_reads()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_reads.md)
invoke `fastp` (Chen *et al*., 2018) and `GetOrganelle` (Jin *et al*.,
2020, configured with seed databases `embplant_pt` and `embplant_nr`),
so activate the corresponding Conda environment before launching R
whenever those binaries reside outside the default `PATH`.

### Reading an answer

Every query is evaluated independently across all 15 reference loci
(`12` plastid loci followed by nuclear `ITS`, *pepC-like* and *phyC*)
without concatenating sequences across regions. A recovered locus
receives state 1 (`Species`) only when `IdTaxa` (Murali *et al*., 2018)
reaches a species confidence at or above that locus’s calibrated Scheme
`G` species threshold. State 2 (`Genus`) applies when genus confidence
reaches `60` while species confidence remains below the species cutoff
(`below_species_threshold`, listed strictly as an unaccepted
alternative). State 2 also applies permanently to `*rbcL*`
(`genus_only_locus`), because empirical benchmarks across public Sanger
records and plastomes yielded only `11` correct species calls out of
`34`. State 3 records non-assignment alongside its machine-readable
`reason`, separating taxonomic abstention on a recovered locus
(`no answer` due to `low_confidence` or `short_overlap`) from physical
absence of the locus in the query (`Locus not in query`,
`reason == "no_overlap"`).

Locus verdicts are never averaged into a forced composite taxon. When
multiple loci return assignments, the report records whether they
converge on one genus or species or disagree as an explicit taxonomic
conflict, while exact sequence matches against training accessions are
listed in `identical_to_library` so voucher provenance behind
high-confidence calls can be audited directly.

### Example 1. One Sanger record

GenBank accession `LT745702.1` is a *matK* Sanger sequence deposited as
*Pseudorhipsalis amazonica* subsp. *panamensis*, which Stage 1 excluded
from training because infraspecific trinomials are dropped during strict
binomial filtering even though accepted *P. amazonica* is present in the
library.

``` r

# Download (GenBank, 1 record)
writeLines(rentrez::entrez_fetch("nuccore", id = "LT745702.1", rettype = "gb", retmode = "text"),
           "examples/LT745702.1.gb")
```

``` r

identify_barcoding_query("examples/LT745702.1.gb", run_name = "LT745702.1")
```

![\*\*Figure 1.\*\* Identification profile of Sanger accession
\`LT745702.1\`. (\*\*A\*\*) Per-locus \`IdTaxa\` genus (open circles)
and species (filled circles) confidence across 12 plastid and three
nuclear loci (dotted divider), shaded by state (\`Species\`, \`Genus\`,
\`No answer\`). Dashed line at \`60\` shows the genus cutoff, ticks show
per-locus species cutoffs (omitted on genus-only \*rbcL\*), and
(\*\*B\*\*) shows library sequence counts inside the named
genus.](tutorial-6-cactus-barcoding-identification_files/figure-html/unnamed-chunk-5-1.png)

**Figure 1.** Identification profile of Sanger accession `LT745702.1`.
(**A**) Per-locus `IdTaxa` genus (open circles) and species (filled
circles) confidence across 12 plastid and three nuclear loci (dotted
divider), shaded by state (`Species`, `Genus`, `No answer`). Dashed line
at `60` shows the genus cutoff, ticks show per-locus species cutoffs
(omitted on genus-only *rbcL*), and (**B**) shows library sequence
counts inside the named genus.

Here *matK* assigns the genus *Pseudorhipsalis* (state 2). Although
`IdTaxa` reaches the matching binomial *P. amazonica* at `61.6` species
confidence, that score falls below the calibrated *matK* species
threshold (`66.9`), so *P. amazonica* is reported only as a
sub-threshold alternative (`below_species_threshold`), while flanking
*trnQ-rps16* fails minimum overlap (`short_overlap`). [Full
report](https://beeamerino.github.io/PhyloCactus/reports/LT745702.1.html).

### Example 2. A specimen of unknown species

GenBank accession `PZ714536.1` is an undetermined *matK* voucher
deposited as *Opuntia* sp. after the Stage 1 `phylotaR` snapshot was
mined.

``` r

writeLines(rentrez::entrez_fetch("nuccore", id = "PZ714536.1", rettype = "gb", retmode = "text"),
           "examples/PZ714536.1.gb")
identify_barcoding_query("examples/PZ714536.1.gb", run_name = "PZ714536.1")
```

![\*\*Figure 2.\*\* Identification profile of undetermined Sanger
accession \`PZ714536.1\` (\*Opuntia\* sp.), plotted with the visual
encoding of Figure 1 (\*\*A\*\* per-locus \`IdTaxa\` genus open circles,
species filled circles and threshold ticks; \*\*B\*\* \*Opuntia\*
library
sampling).](tutorial-6-cactus-barcoding-identification_files/figure-html/unnamed-chunk-7-1.png)

**Figure 2.** Identification profile of undetermined Sanger accession
`PZ714536.1` (*Opuntia* sp.), plotted with the visual encoding of Figure
1 (**A** per-locus `IdTaxa` genus open circles, species filled circles
and threshold ticks; **B** *Opuntia* library sampling).

`IdTaxa` assigns *Opuntia* at genus rank (`79.2` genus confidence) and
abstains at species rank because the recovered *matK* haplotype is
identical (`identical_to_library`) to `17` reference records spanning
multiple *Opuntia* species. [Full
report](https://beeamerino.github.io/PhyloCactus/reports/PZ714536.1.html).

### Example 3. One specimen, four loci

Four GenBank accessions (`OK340410.1`, `OK340349.1`, `OK340287.1` and
`OK340224.1`) originate from a single herbarium voucher of *Coryphantha
elephantidens* subsp. *bumamma* (Vázquez 2628); passing `sample =`
groups all four amplicons into one specimen-level evaluation and report.

``` r

writeLines(rentrez::entrez_fetch("nuccore", id = c("OK340410.1", "OK340349.1", "OK340287.1", "OK340224.1"),
                                 rettype = "gb", retmode = "text"), "examples/OK340410.1_specimen.gb")
identify_barcoding_query("examples/OK340410.1_specimen.gb", sample = "Coryphantha_elephantidens_bumamma",
                         run_name = "OK340410.1")
```

![\*\*Figure 3.\*\* Identification profile of the four-locus voucher of
\*Coryphantha elephantidens\* subsp. \*bumamma\* (\`OK340410.1\` and
three paired accessions), plotted as in Figure 1 across all 15 library
loci (\*\*A\*\*) and \*Coryphantha\* library coverage
(\*\*B\*\*).](tutorial-6-cactus-barcoding-identification_files/figure-html/unnamed-chunk-9-1.png)

**Figure 3.** Identification profile of the four-locus voucher of
*Coryphantha elephantidens* subsp. *bumamma* (`OK340410.1` and three
paired accessions), plotted as in Figure 1 across all 15 library loci
(**A**) and *Coryphantha* library coverage (**B**).

Both *matK* and genus-restricted *rbcL* independently assign
*Coryphantha* (state 2), whereas *rpL16* and *psbA-trnH* return
`no answer` (`low_confidence`) and the remaining 11 loci are absent from
the four-amplicon query (`no_overlap`). Convergent genus calls across
two plastid regions yield an agreed genus-level identification. [Full
report](https://beeamerino.github.io/PhyloCactus/reports/OK340410.1.html).

### Example 4. One specimen, four loci, and a wrong species

Four Sanger accessions deposited for one voucher of *Xiquexique
gounellei* (`OP189074.1`, `OP188885.1`, `OP188764.1` and `OP187233.1`)
illustrate how a borderline single-locus species call behaves when
companion loci abstain.

``` r

writeLines(rentrez::entrez_fetch("nuccore", id = c("OP189074.1", "OP188885.1", "OP188764.1", "OP187233.1"),
                                 rettype = "gb", retmode = "text"), "examples/OP189074.1_specimen.gb")
identify_barcoding_query("examples/OP189074.1_specimen.gb", sample = "Xiquexique_gounellei", run_name = "OP189074.1")
```

![\*\*Figure 4.\*\* Identification profile of the four-locus specimen of
\*Xiquexique gounellei\* (\`OP189074.1\` and three paired accessions),
plotted as in Figure 1 across the 15-locus grid (\*\*A\*\*) and
\*Xiquexique\* library coverage
(\*\*B\*\*).](tutorial-6-cactus-barcoding-identification_files/figure-html/unnamed-chunk-11-1.png)

**Figure 4.** Identification profile of the four-locus specimen of
*Xiquexique gounellei* (`OP189074.1` and three paired accessions),
plotted as in Figure 1 across the 15-locus grid (**A**) and *Xiquexique*
library coverage (**B**).

Nuclear ITS assigns the congener *Xiquexique frewenii* at `62.5` species
confidence, barely clearing the ITS species threshold (`60.9`), while
the three accompanying loci return `no answer`. In version `0.5.10`,
false-positive species assignments typically show this signature (a
single locus clearing its species cutoff by `1` to `2` points without
corroboration from any other recovered locus) and warrant conservative
genus-level interpretation until corroborated. [Full
report](https://beeamerino.github.io/PhyloCactus/reports/OP189074.1.html).

### Example 5. A GenBank plastome named to species

Complete chloroplast genome `MN517611.1` (`107` kb, deposited for
*Mammillaria zephyranthoides*) is read directly as a GenBank flat file
from which
[`identify_barcoding_query()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_query.md)
locates and crops every matching plastid reference locus by 20-mer
overlap.

``` r

writeLines(rentrez::entrez_fetch("nuccore", id = "MN517611.1", rettype = "gb", retmode = "text"),
           "examples/MN517611.1.gb")
identify_barcoding_query("examples/MN517611.1.gb", run_name = "MN517611.1")
```

![\*\*Figure 5.\*\* Identification profile of complete plastome
\`MN517611.1\` (\*Mammillaria zephyranthoides\*), plotted as in Figure 1
(\*\*A\*\* per-locus confidence scores and status annotations; \*\*B\*\*
\*Mammillaria\* library coverage condensed above \`max_species =
40\`).](tutorial-6-cactus-barcoding-identification_files/figure-html/unnamed-chunk-13-1.png)

**Figure 5.** Identification profile of complete plastome `MN517611.1`
(*Mammillaria zephyranthoides*), plotted as in Figure 1 (**A** per-locus
confidence scores and status annotations; **B** *Mammillaria* library
coverage condensed above `max_species = 40`).

Cropped *matK* assigns *Mammillaria zephyranthoides* (`82.8` confidence
against its `66.9` species threshold), the remaining 11 plastid loci
return `no answer` (`low_confidence` or `short_overlap`), and the three
nuclear loci (ITS, *pepC-like* and *phyC*) are physically absent from
the plastome (`no_overlap`). [Full
report](https://beeamerino.github.io/PhyloCactus/reports/MN517611.1.html).

### Example 6. A GenBank plastome named as another species

Complete plastome `MT387452.1` (`120` kb, deposited in GenBank under
*Rhipsalis teres*) demonstrates how `identical_to_library` exposes
database misidentifications or trans-generic haplotype sharing.

``` r

writeLines(rentrez::entrez_fetch("nuccore", id = "MT387452.1", rettype = "gb", retmode = "text"),
           "examples/MT387452.1.gb")
identify_barcoding_query("examples/MT387452.1.gb", run_name = "MT387452.1")
```

![\*\*Figure 6.\*\* Identification profile of plastome \`MT387452.1\`
(deposited as \*Rhipsalis teres\*, assigned to \*Lepismium
lumbricoides\*), plotted as in Figure 1 across all 15 loci (\*\*A\*\*)
and \*Lepismium\* library coverage
(\*\*B\*\*).](tutorial-6-cactus-barcoding-identification_files/figure-html/unnamed-chunk-15-1.png)

**Figure 6.** Identification profile of plastome `MT387452.1` (deposited
as *Rhipsalis teres*, assigned to *Lepismium lumbricoides*), plotted as
in Figure 1 across all 15 loci (**A**) and *Lepismium* library coverage
(**B**).

Here *matK* assigns *Lepismium lumbricoides* with high confidence
(`81.2` versus `66.9`) because the plastome’s *matK* sequence is `100%`
identical to reference accession `FN669720.1` deposited under *L.
lumbricoides* (`identical_to_library`). Whenever an exact sequence match
exists under a different taxon label (due either to a misidentified
voucher or a shared plastid haplotype),
[`report_barcoding_identification()`](https://beeamerino.github.io/PhyloCactus/reference/report_barcoding_identification.md)
surfaces the matching GenBank accession directly for taxonomic
verification. [Full
report](https://beeamerino.github.io/PhyloCactus/reports/MT387452.1.html).

### Example 7. Several samples at once

Multi-specimen batches pass a CSV sample sheet to
[`identify_barcoding_samples()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_samples.md)
with `sample_id`, `input_type` (validated against
`barcoding_accepted_inputs.csv`) and `file_1`, plus optional `file_2`,
`declared_species` and `voucher` columns. Each row routes automatically
to its format-specific identifier and generates both an individual HTML
report and one master summary table.

``` r

sheet <- data.frame(sample_id = c("LT745702.1", "PZ714536.1", "MN517611.1"),
                    input_type = "genbank",
                    file_1 = c("examples/LT745702.1.gb", "examples/PZ714536.1.gb", "examples/MN517611.1.gb"),
                    declared_species = c("Pseudorhipsalis amazonica", "", "Mammillaria zephyranthoides"))
utils::write.csv(sheet, "examples/samples.csv", row.names = FALSE)
identify_barcoding_samples("examples/samples.csv")
```

The resulting batch index
(`11_barcoding/10_identify/samples/TABLE_barcoding_samples_index.csv`)
benchmarks each specimen’s inferred taxon against `declared_species`,
classifying agreement into `species agrees`, `genus agrees`,
`disagrees`, `no answer` (recorded as `not assigned` in the CSV column)
or `not declared`.

| Sample | Loci found | State 1 | State 2 | State 3 | Genera named | Species named | Declared species | Answer vs declared |
|:---|---:|---:|---:|---:|:---|:---|:---|:---|
| LT745702.1 | 2 | 0 | 1 | 1 | Pseudorhipsalis |  | Pseudorhipsalis amazonica | genus agrees |
| PZ714536.1 | 1 | 0 | 1 | 0 | Opuntia |  |  | not declared |
| MN517611.1 | 12 | 1 | 0 | 11 | Mammillaria | Mammillaria zephyranthoides | Mammillaria zephyranthoides | species agrees |

Table 1. Batch sample-sheet index for Example 7: recovered loci, state
counts, inferred genus and species, and comparison against declared
taxonomy. {.table}

Across the three batch rows (reusing Examples 1, 2 and 5), `MN517611.1`
shows exact binomial confirmation (`species agrees` on *Mammillaria
zephyranthoides*), while `LT745702.1` shows conservative rank retention
(`genus agrees` on *Pseudorhipsalis* below the species cutoff). Row
three (`PZ714536.1`) shows open-nomenclature handling (`not declared`
for *Opuntia* sp.). Because the demonstration sheet omits `voucher`
identifiers, `voucher_missing` evaluates to `TRUE` on all three rows,
alerting the analyst that specimen-level duplicate leakage cannot be
audited automatically.

### Example 8. A genome assembly

NCBI whole-genome assembly `GCA_024363205.1` (`~0.9 Gbp` of nuclear and
organelle contigs for *Cereus fernambucensis*) is queried with
[`identify_barcoding_assembly()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_assembly.md),
which maps the 15 reference library alignments onto the compressed
assembly via `minimap2` and extracts aligned intervals with `samtools`.

``` r

s <- rentrez::entrez_summary("assembly", rentrez::entrez_search("assembly", "GCA_024363205.1[Assembly Accession]")$ids[1])
ftp <- sub("^ftp://", "https://", s$ftppath_genbank)   # https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/024/363/205/...
asm <- file.path("examples", paste0(basename(ftp), "_genomic.fna.gz"))
utils::download.file(paste0(ftp, "/", basename(ftp), "_genomic.fna.gz"), asm, mode = "wb")
identify_barcoding_assembly(asm, run_name = "GCA_024363205.1")
```

![\*\*Figure 7.\*\* Identification profile of whole-genome assembly
\`GCA_024363205.1\` (\*Cereus fernambucensis\*), plotted as in Figure 1
across all 15 plastid and nuclear loci (\*\*A\*\*) and \*Cereus\*
library coverage
(\*\*B\*\*).](tutorial-6-cactus-barcoding-identification_files/figure-html/unnamed-chunk-19-1.png)

**Figure 7.** Identification profile of whole-genome assembly
`GCA_024363205.1` (*Cereus fernambucensis*), plotted as in Figure 1
across all 15 plastid and nuclear loci (**A**) and *Cereus* library
coverage (**B**).

Nuclear *pepC-like* (whose top species candidate *C. fernambucensis*
scores `60.1`, below the strict *pepC-like* species cutoff of `78.8`)
and nuclear *phyC* both assign *Cereus* at genus rank, whereas 12 other
recovered loci return `no answer` and *psbE-petL* is unrecovered
(`no_overlap`). Secondary low-MAPQ scaffold hits on *rpl32-trnL* are
logged in the report while retaining the primary alignment. [Full
report](https://beeamerino.github.io/PhyloCactus/reports/GCA_024363205.1.html).

### Example 9. Paired Illumina reads

ENA run `SRR26398994` comprises `~0.56 GB` of paired-end Illumina
genome-skim FASTQ reads for *Opuntia comonduensis*, an accepted species
absent from the `1,205`-species reference library. In R,
[`identify_barcoding_reads()`](https://beeamerino.github.io/PhyloCactus/reference/identify_barcoding_reads.md)
trims adapters in `fastp`, assembles plastome and nuclear ribosomal
contigs in `GetOrganelle`, and classifies every recovered locus.

``` r

ena <- utils::read.delim(paste0("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRR26398994",
                                "&result=read_run&fields=fastq_ftp,fastq_md5&format=tsv"), colClasses = "character")
urls <- paste0("https://", strsplit(ena$fastq_ftp, ";")[[1]])
fq <- file.path("examples", basename(urls))
for (k in 1:2) utils::download.file(urls[k], fq[k], mode = "wb")
stopifnot(unname(tools::md5sum(fq)) == strsplit(ena$fastq_md5, ";")[[1]])
identify_barcoding_reads(fq[1], fq[2], run_name = "SRR26398994", threads = 4)
```

![\*\*Figure 8.\*\* Identification profile of paired-end Illumina
genome-skim run \`SRR26398994\` (\*Opuntia comonduensis\*), plotted as
in Figure 1 across all 15 loci (\*\*A\*\*) and \*Opuntia\* library
coverage
(\*\*B\*\*).](tutorial-6-cactus-barcoding-identification_files/figure-html/unnamed-chunk-21-1.png)

**Figure 8.** Identification profile of paired-end Illumina genome-skim
run `SRR26398994` (*Opuntia comonduensis*), plotted as in Figure 1
across all 15 loci (**A**) and *Opuntia* library coverage (**B**).

Assembled *ndhF-rpl32* assigns *Opuntia* at genus rank, the other ten
assembled loci return `no answer`, and four unrecovered loci show
`no_overlap`; because *O. comonduensis* is unsampled in the training
library, genus-level assignment without a false-positive congeneric
binomial is the exact desired outcome. [Full
report](https://beeamerino.github.io/PhyloCactus/reports/SRR26398994.html).

### Side-by-side comparison across all eight examples

![\*\*Figure 9.\*\* Summary grid of the eight worked identifications
(\`8\` rows across all \`15\` canonical loci, with \`12\` alphabetical
plastid columns left of the dotted rule and \`3\` nuclear columns ITS,
\*pepC-like\* and \*phyC\* on the right, \`120\` bordered tiles total).
Tile fills distinguish \`Species\` (\`3\` dark-blue tiles), \`Genus\`
(\`7\` light-blue tiles), \`No answer\` (\`50\` grey tiles where the
locus was present in the query) and \`Locus not in query\` (\`60\` white
bordered tiles where \`reason == "no_overlap"\`). A cross symbol denotes
a locus restricted to genus rank by rule (\`genus_only_locus\`, \*rbcL\*
on \*Coryphantha
elephantidens\*).](tutorial-6-cactus-barcoding-identification_files/figure-html/unnamed-chunk-22-1.png)

**Figure 9.** Summary grid of the eight worked identifications (`8` rows
across all `15` canonical loci, with `12` alphabetical plastid columns
left of the dotted rule and `3` nuclear columns ITS, *pepC-like* and
*phyC* on the right, `120` bordered tiles total). Tile fills distinguish
`Species` (`3` dark-blue tiles), `Genus` (`7` light-blue tiles),
`No answer` (`50` grey tiles where the locus was present in the query)
and `Locus not in query` (`60` white bordered tiles where
`reason == "no_overlap"`). A cross symbol denotes a locus restricted to
genus rank by rule (`genus_only_locus`, *rbcL* on *Coryphantha
elephantidens*).

Figure 9 separates `Locus not in query` (`60` white tiles, such as
unsequenced Sanger amplicons or nuclear `ITS`, *pepC-like* and *phyC*
inside plastomes `MN517611.1` and `MT387452.1`) from `No answer` (`50`
grey tiles on recovered loci). That distinction clarifies why
genome-scale inputs still rely on one or two informative regions (`3`
species tiles and `7` genus tiles across `60` present locus-by-query
evaluations). Low plastid sequence divergence across congeneric cacti
causes `IdTaxa` to abstain on most conserved regions even when a
plastome or nuclear assembly recovers `11` to `14` loci physically.

## Empirical identification rates and limitations in version `0.5.10`

### Validation rates across input formats and unthresholded baselines

The empirical rates below characterize the GenBank-only 15-locus
reference library of `PhyloCactus` (`0.5.10`, frozen `2026-10-13`),
evaluated under the Step 9 per-locus species thresholds and the
genus-only restriction on *rbcL*. Row 1 of the first table and the
entire baseline comparison table are computed by
[`evaluate_identification_rates()`](https://beeamerino.github.io/PhyloCactus/reference/evaluate_identification_rates.md),
which runs the specimen-holdout benchmark across
`11_barcoding/4_library/` and `11_barcoding/9_threshold/` and writes
`11_barcoding/12_identification_rates/TABLE_rates.csv` and
`RESULT_rates.txt`, while the multi-record specimen, plastome,
genome-skim and external Sanger evaluations summarize held-out public
benchmarks.

``` r

rates_benchmark <- evaluate_identification_rates(
  library_dir = file.path("11_barcoding", "4_library"),
  threshold_dir = file.path("11_barcoding", "9_threshold"),
  output_dir = file.path("11_barcoding", "12_identification_rates")
)
print(rates_benchmark$rates)
```

Out-of-library GenBank submissions that played zero role in threshold
calibration provide the most realistic expectation for newly sequenced
specimens. Across `94` held-out single Sanger records excluded from
Stage 1 mining (subspecies, varieties or undetermined species), zero
queries were assigned to species, `48` reached the correct genus, and
`46` returned `no answer` (`5` with `no_overlap`). Wherever `IdTaxa`
favoured the true species among those `94` records, its score remained
below the species cutoff (`below_species_threshold`, as in Example 1).
Across `23` multi-locus specimens assembled from those held-out records,
`17` returned the correct genus, `5` returned `no answer`, and `1`
returned a borderline wrong congener (Example 4).

In the four-input benchmark table below, outcomes are reported in fixed
order as
`species correct / genus correct / no answer / conflict / wrong species / wrong genus (total queries)`,
where a species counts as `Species present` whenever at least one
conspecific reference sequence remains in the library after excluding
all records from the query’s own specimen. Row 1 evaluates library
accessions (with same-specimen records removed) against the `0.95`
Scheme `G` species cutoffs and the *rbcL* genus-only rule (`11` of `34`
species calls correct overall, `11` of `27` in Row 1). Because both
rules were calibrated on the same library, Row 1 slightly favours
calibrated `IdTaxa`. Evaluated per issued species call across the
combined Row 1 mix (`2,304` species-present plus `2,507` species-absent
queries), `59` of `207` species calls (`28.5%`) are wrong (`14` of `162`
when the true species is present versus `45` of `45` when absent).

| Input | Unit | Species present | Species absent |
|----|----|----|----|
| One Sanger record of the library, own specimen set aside | locus | 148 / 402 / 1738 / n.a. / 14 / 2 (2304) | 0 / 252 / 2173 / n.a. / 45 / 37 (2507) |
| Sanger records of one GenBank specimen | specimen | 6 / 52 / 99 / 0 / 1 / 0 (158) | 0 / 22 / 19 / 0 / 1 / 0 (42) |
| GenBank plastome | plastome | 3 / 51 / 26 / 1 / 1 / 11 (93) | 0 / 2 / 0 / 1 / 0 / 1 (4) |
| Illumina reads (genome skims) | run | 1 / 2 / 1 / 0 / 0 / 0 (4) | 0 / 1 / 2 / 0 / 0 / 0 (3) |

A direct comparison of Row 1 against two unthresholded forced-assignment
baselines on the identical `4,811` held-out queries demonstrates why
calibrated abstention is indispensable in Cactaceae. Those two baselines
are the top `BLAST+` hit (`blastn` `megablast` best match against each
group’s training records; Meier *et al*., 2006; Camacho *et al*., 2009)
and unthresholded `MAFFT --add` nearest neighbour (Katoh & Frith, 2012;
Step 7 without the Step 9 remoteness cutoff), each assigning a species
unless top hits tie across congeners.

| Answer | Species present | Species absent |
|----|----|----|
| `IdTaxa` with thresholds (first row above) | 148 / 402 / 1738 / n.a. / 14 / 2 (2304) | 0 / 252 / 2173 / n.a. / 45 / 37 (2507) |
| `BLAST+` top hit (`blastn`) | 1091 / 345 / 88 / n.a. / 749 / 31 (2304) | 0 / 299 / 78 / n.a. / 1988 / 142 (2507) |
| Nearest neighbour without threshold | 999 / 424 / 151 / n.a. / 659 / 71 (2304) | 0 / 356 / 144 / n.a. / 1833 / 174 (2507) |

When the query’s true species is present in the library (`2,304`
queries), per-locus `IdTaxa` thresholds and the *rbcL* rule cut
false-positive species calls from `749` (`BLAST+`) and `659`
(unthresholded nearest neighbour) down to `14`. Species-call precision
rises accordingly from `0.593` (`1,091 / 1,840` in `BLAST+`) and `0.603`
(`999 / 1,658` in nearest neighbour) to `0.914` (`148 / 162`). That
precision gain trades off directly against species recall (`148` correct
species calls under calibrated `IdTaxa` versus `1,091` under `BLAST+`),
while genus-rank precision across issued calls reaches `0.996` in
`IdTaxa` (`564` right-genus answers) versus `0.870` in `BLAST+` (`1,929`
right-genus answers). When the query’s true species is absent from the
library (`2,507` queries), every species call is necessarily wrong, and
calibrated `IdTaxa` suppresses false species assignments from `1,988`
(`BLAST+`) and `1,833` (nearest neighbour) down to `45`.

### Operational scope and cautions

Across public Cactaceae data in version `0.5.10`, genus-level assignment
is the reliable routine outcome, taxonomic abstention (`no answer`) is
the modal single-locus response, and species-level calls emerge
primarily from *matK* or complete plastomes. Because the library covers
`1,205` of the `1,965` accepted species in the Caryophyllales.org
checklist (Korotkova *et al*., 2021) unevenly across loci, queries
belonging to unsampled species can at best be assigned to their genus.
Shared plastid haplotypes or mislabelled GenBank vouchers can still
produce high-confidence wrong species calls that must be audited through
`identical_to_library` (Example 6), whereas single-locus species calls
barely clearing threshold without multi-locus corroboration warrant
genus-level caution (Example 4). For a complete stage-by-stage
dictionary of exported R functions and primary methodological references
across `PhyloCactus` (`0.5.10`), continue to [Tutorial 7: Core pipeline
functions and methodological
dictionary](https://beeamerino.github.io/PhyloCactus/articles/tutorial-7-cactus-phylogeny-functions.html).

## References

- Camacho *et al*., 2009. BLAST+: architecture and applications. *BMC
  Bioinformatics*, 10, 421. <https://doi.org/10.1186/1471-2105-10-421>
- Chen *et al*., 2018. fastp: an ultra-fast all-in-one FASTQ
  preprocessor. *Bioinformatics*, 34(17), i884–i890.
  <https://doi.org/10.1093/bioinformatics/bty560>
- Danecek *et al*., 2021. Twelve years of SAMtools and BCFtools.
  *GigaScience*, 10(2), giab008.
  <https://doi.org/10.1093/gigascience/giab008>
- Jin *et al*., 2020. GetOrganelle: a fast and versatile toolkit for
  accurate de novo assembly of organelle genomes. *Genome Biology*,
  21, 241. <https://doi.org/10.1186/s13059-020-02154-5>
- Katoh & Frith, 2012. Adding unaligned sequences into an existing
  alignment using MAFFT and LAST. *Bioinformatics*, 28(23), 3144–3146.
  <https://doi.org/10.1093/bioinformatics/bts578>
- Korotkova *et al*., 2021. Cactaceae at Caryophyllales.org – a dynamic
  online species-level taxonomic backbone for the family. *Willdenowia*,
  51(2), 251–270. <https://doi.org/10.3372/wi.51.51208>
- Li, 2018. Minimap2: pairwise alignment for nucleotide sequences.
  *Bioinformatics*, 34(18), 3094–3100.
  <https://doi.org/10.1093/bioinformatics/bty191>
- Meier *et al*., 2006. DNA barcoding and taxonomy in Diptera: a tale of
  high intraspecific variability and low identification success.
  *Systematic Biology*, 55(5), 715–728.
  <https://doi.org/10.1080/10635150600969864>
- Murali *et al*., 2018. IDTAXA: a novel approach for accurate taxonomic
  classification of microbiome sequences. *Microbiome*, 6, 140.
  <https://doi.org/10.1186/s40168-018-0521-5>
- Winter, 2017. rentrez: an R package for the NCBI eUtils API. *The R
  Journal*, 9(2), 520–526.
