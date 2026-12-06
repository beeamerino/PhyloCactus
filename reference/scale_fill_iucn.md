# Standardized IUCN Category Color Scale for ggplot2

Applies the conventional colours of the IUCN Red List categories (EX,
EW, CR, EN, VU, NT, LC, DD, NE) onto `ggplot2` comparative phylogenetic
graphics.

## Usage

``` r
scale_fill_iucn(...)
```

## Arguments

- ...:

  Additional arguments passed directly to
  [`ggplot2::scale_fill_manual`](https://ggplot2.tidyverse.org/reference/scale_manual.html).

## Value

A `ggplot2` manual scale fill layer object.

## Examples

``` r
if (FALSE) { # \dontrun{
library(ggplot2)
ggplot(df, aes(x = species, fill = iucn_category)) +
  geom_bar() +
  scale_fill_iucn()
} # }
```
