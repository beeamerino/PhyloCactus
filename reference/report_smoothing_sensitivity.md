# Age of Every Calibrated Node Across a Range of Rate-Smoothing Values

Penalized likelihood requires a rate-smoothing parameter, and treePL
selects one by cross-validation. When the cross-validation curve has no
interior minimum, because the minimum falls on the edge of the grid or
on a plateau where several values fit about equally well, the selected
value is not an optimum, and the reported ages may depend on that
choice. This function tests that dependence: it dates the same tree,
under the same calibrations, at each smoothing value given, and reports
the age of every calibrated node in each run.

## Usage

``` r
report_smoothing_sensitivity(
  cfg_file,
  out_csv = NULL,
  smoothing_values = c(1e-04, 0.01, 1, 10, 100),
  treepl_bin = "treePL",
  timeout = 1800,
  work_dir = NULL,
  nodes = NULL
)
```

## Arguments

- cfg_file:

  Character. A treePL configuration carrying the tree, `numsites`, the
  optimization parameters and the calibrations. The configuration
  written for the maximum-likelihood chronogram is the natural input.

- out_csv:

  Character or `NULL`. Where to write the table. Defaults to
  `TABLE_smoothing_sensitivity.csv` beside `cfg_file`.

- smoothing_values:

  Numeric vector of smoothing values to test. Defaults to five values
  spanning six orders of magnitude, which is wide enough that stability
  across them is informative.

- treepl_bin:

  Character. The treePL executable. Defaults to `"treePL"`.

- timeout:

  Numeric. Seconds allowed per run before it is abandoned and recorded
  as unconverged. Defaults to 1800.

- work_dir:

  Character or `NULL`. Directory for the intermediate configurations,
  logs and chronograms. Defaults to a `smoothing_sensitivity` directory
  beside `cfg_file`, so the evidence behind the table survives alongside
  it.

- nodes:

  Named list of character vectors, or `NULL` (the default). Each element
  is a set of terminal labels, and the age of their most recent common
  ancestor is reported under its name, after the calibrated nodes. Names
  must differ from the labels of the `mrca` lines. A set with fewer than
  two terminals in the chronogram gets no age, with a warning. With
  `nodes`, a configuration without `mrca` lines is accepted.

## Value

Invisibly, a data frame with one row per smoothing value and node
(calibrated, then those of `nodes`): `smoothing`, `smoothing_used` (read
from the treePL log; `NA` when the log has no smoothing line), `node`,
`age_ma` (`NA` unless `verified`), `seconds`, `converged` (a chronogram
was written, read and found ultrametric), `verified` (`converged` and
`smoothing_used` equal to `smoothing`) and `note` (why a row is not
verified, and any warning of treePL or of the gradient check; empty
otherwise).

## Details

The calibrated nodes come from the `mrca` lines of the configuration
itself, so the table covers exactly the nodes the analysis constrains
and cannot drift out of step with them. Under a single fixed-age
calibration (`min` equal to `max`) that is one node whose age cannot
move, and the table says nothing about the ages the chronogram
estimates. `nodes` adds those nodes: each is a set of terminals, and its
age is that of their most recent common ancestor in each chronogram. A
set holding every terminal gives the root.

Each run is checked as the chronograms of
[`automate_treePL()`](https://beeamerino.github.io/PhyloCactus/reference/automate_treePL.md)
are: the chronogram must exist, be read as a tree and be ultrametric
(`.validate_treepl_output()`), the gradient stage is read from the log
(`.check_treepl_convergence()`), and the smoothing treePL reports in its
log must be the smoothing requested. A run that fails any of these is
kept in the table as a row with `verified = FALSE`, no age (`age_ma` is
`NA`) and the reason in `note`, and a warning names it (from 0.5.6; up
to 0.5.5 a smoothing that differed from the request only warned and its
ages were tabulated, a log without a smoothing line was tabulated
without a word, and an error or a timeout of treePL was dropped).

## Examples

``` r
if (FALSE) { # \dontrun{
report_smoothing_sensitivity(
  cfg_file = "8_Dating/auto_results/ML_tree/configure_smooth_ML_tree"
)
# Under one fixed-age calibration, the ages of uncalibrated crowns
constraints <- read.csv(system.file("extdata", "cactus_constraints.csv", package = "PhyloCactus"))
tips <- ape::read.tree("ml_tree.tree")$tip.label  # the maximum-likelihood tree that was dated
report_smoothing_sensitivity(
  cfg_file = "8_Dating/auto_results/ML_tree/configure_smooth_ML_tree",
  nodes = list(Cactaceae_crown = calibration_tips(constraints, "Family", "Cactaceae", tips),
               root = tips)
)
} # }
```
