# Plot Category Use by Rater

Stacked bars of how each rater (or element of another facet) used the
response categories, for all items together or by item. Shows, for
example, raters who mostly use the middle categories or never use the
highest one.

## Usage

``` r
plot_facet_categories(
  data,
  facet_var,
  response_var,
  item_var = item,
  person_var = id,
  by_item = FALSE,
  percent = TRUE,
  category_labels = NULL,
  min_label = NULL,
  text_size = 3,
  ncol = NULL,
  viridis_option = "D",
  viridis_end = 0.99
)
```

## Arguments

- data:

  A data frame in long format, with one row per rating. Rows with a
  missing response are left out.

- facet_var:

  Unquoted name of the facet variable, for example `rater`. Its levels
  are called facet elements below.

- response_var:

  Unquoted name of the response variable, for example `rating`. Whole
  numbers or an ordered factor. The levels of an ordered factor are
  numbered from 1. For whole numbers, the categories run from the lowest
  to the highest rating in the data. If the lowest or highest category
  of the scale was never used, give an ordered factor with all
  categories as levels, so that it is included.

- item_var:

  Unquoted name of the item variable. Default `item`.

- person_var:

  Unquoted name of the person variable. Default `id`.

- by_item:

  Logical. If `TRUE`, one panel per item. Default `FALSE`.

- percent:

  Logical. If `TRUE` (default), bars show the percent of the ratings of
  each facet element. If `FALSE`, the number of ratings.

- category_labels:

  Optional labels for the response categories, one per category from the
  lowest to the highest.

- min_label:

  Bar segments that take up a smaller share of the x axis than this have
  no label. Default 0.06, or 0.15 with `by_item = TRUE`. Use 1.01 for no
  labels.

- text_size:

  Size of the labels.

- ncol:

  Number of columns of panels with `by_item = TRUE`.

- viridis_option, viridis_end:

  Viridis palette, as in
  [`plot_stackedbars`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_stackedbars.md).

## Value

A [`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html)
object.

## Details

When raters did not rate the same persons on the same items, a
difference in category use can come from the raters, the persons or the
items. The caption says so. With `by_item = TRUE`, raters are compared
within items, and only the persons can differ.

## See also

[`facet_descriptives`](https://pgmj.github.io/easyRaschBayes/dev/reference/facet_descriptives.md),
and
[`plot_stackedbars`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_stackedbars.md)
for data in wide format.

## Examples

``` r
set.seed(1)
d <- expand.grid(id = 1:40, item = c("i1", "i2"),
                 rater = c("R1", "R2", "R3"))
d$rating <- 1 + rbinom(nrow(d), 3, 0.5)

plot_facet_categories(d, facet_var = rater, response_var = rating)
plot_facet_categories(d, facet_var = rater, response_var = rating,
                      by_item = TRUE)
```
