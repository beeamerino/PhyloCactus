# Root a Tree on a Clade of Terminals, Tolerating a Basal Polytomy

Roots a tree that arrives unrooted. The trees of the reference run did
not: `RAxML-NG`, called with `--outgroup`, wrote them rooted at the
midpoint of the outgroup stem, and
[`automate_treePL()`](https://beeamerino.github.io/PhyloCactus/reference/automate_treePL.md)
dates a rooted tree with its own root. This function is what
[`automate_treePL()`](https://beeamerino.github.io/PhyloCactus/reference/automate_treePL.md)
uses for a tree written without `--outgroup`, or by another program.

## Usage

``` r
root_on_clade(phy, outgroup)
```

## Arguments

- phy:

  An object of class `phylo`.

- outgroup:

  Character vector of rooting terminals, typically from
  [`resolve_rooting_outgroup()`](https://beeamerino.github.io/PhyloCactus/reference/resolve_rooting_outgroup.md).

## Value

The rooted `phylo`, with the outgroup stem split equally between the two
edges at the root, or `phy` unchanged when it is already rooted on the
outgroup. Errors, via
[`ape::root()`](https://rdrr.io/pkg/ape/man/root.html), when the
terminals are not a clade of the unrooted topology.

## Details

[`ape::root()`](https://rdrr.io/pkg/ape/man/root.html) decides monophyly
against the tree's *current* root. `RAxML-NG` without `--outgroup`
writes unrooted Newick with a basal trifurcation, and the terminals of
the rooting clade routinely fall on more than one branch of that
trifurcation, so [`ape::root()`](https://rdrr.io/pkg/ape/man/root.html)
does not see them as a clade and does not place the root where it was
asked to. For example, `{outgroup | ingroup}` is a valid bipartition of
the unrooted topology, yet several outgroup terminals may sit outside
the largest basal branch.

Rooting first on an ingroup terminal moves the current root into the
ingroup, which makes the outgroup a clade in the rooted sense whenever
`{outgroup | ingroup}` is a bipartition of the unrooted topology. The
second call then places the root on the intended stem edge.

The first step is unconditional.
[`ape::is.monophyletic()`](https://rdrr.io/pkg/ape/man/is.monophyletic.html)
cannot guard it, because on an unrooted tree it answers in the
bipartition sense and reports the terminals as monophyletic while
[`ape::root()`](https://rdrr.io/pkg/ape/man/root.html), which looks for
them as a clade of the tree as currently rooted, does not find them;
[`ape::root()`](https://rdrr.io/pkg/ape/man/root.html) then falls back
to their MRCA, which is the existing root, and the call silently does
nothing. That silent no-op is the failure this function exists to
remove.

The outgroup stem is split at its midpoint (from 0.5.6).
`ape::root(resolve.root = TRUE)` places the new root at the outgroup end
of the stem: the outgroup side gets length 0 and the ingroup side the
whole stem, so a penalized-likelihood dating of the result places the
outgroup crown at the age of the root (on a simulated 30-tip tree with a
true root of 50 and an outgroup crown of 20, `treePL` returned a root of
71.5 and an outgroup crown of 70.9). Both edges at the root of the
returned tree have half the length of the stem, the convention of the
trees `RAxML-NG` writes rooted. A position other than the midpoint is
set by editing those two edge lengths.

A tree already rooted on the outgroup, whose root separates exactly the
rooting terminals present from all the others, is returned unchanged,
with the lengths of its two root edges as they are (from 0.5.7). The
trees `RAxML-NG` writes with `--outgroup` arrive this way, so the split
applies only to a root this function places.

The search cannot place the root. Under time-reversible substitution
models the likelihood is identical for every rooting of the same
unrooted topology (Felsenstein 1981), so the data carry no information
about its position: `--outgroup` of `RAxML-NG` and this function both
apply an outgroup decision to a topology the search has already chosen.

## Examples

``` r
tr <- ape::read.tree(text = "((A:1,B:1):1,Portulaca_fulgens:1,Portulaca_oleracea:1);")
rooted <- root_on_clade(tr, c("Portulaca_fulgens", "Portulaca_oleracea"))
ape::is.monophyletic(rooted, c("Portulaca_fulgens", "Portulaca_oleracea"))
#> [1] TRUE
```
