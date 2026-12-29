# Plot Item Profiles by Rater

Shows for each rater (or element of another facet) which items got
higher or lower ratings than that rater's other items, compared with the
average of all raters. A rater whose line departs from the average line
at one item rated that item differently from the other raters.

## Usage

``` r
plot_facet_profile(
  data,
  facet_var,
  response_var,
  item_var = item,
  person_var = id,
  ncol = NULL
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

- ncol:

  Number of columns of panels.

## Value

A [`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html)
object. Its `data` has one row per item and facet element, with the mean
rating (`mean`), the number of ratings (`n`), the mean minus the
element's own mean over its items (`deviation`), and the same for the
average of all elements (`average`). Items that an element did not rate
have `n = 0` and `NA`.

## Details

The mean over the rater's items is subtracted, which removes the rater's
overall level: both the severity of the rater and the locations of the
persons the rater rated. The profile can therefore also be used in
nested designs, where each person has one rater. The removal is
approximate, since differences between items are smaller when many
ratings are in the lowest or highest category.

The comparison requires that a rater rated the same persons on all of
the rater's items. Otherwise differences between items can be
differences between persons, and a message says so. When a rater did not
rate all items, the average line in that panel covers the rater's items
only. It is based on the item effects of an additive item + rater model
for the item means, with equal weight for each mean. The lines have gaps
at items the rater did not rate.

An item that only one rater rated cannot be compared with other raters,
and neither can the items of a rater who has at most one item in common
with the others. The average is then left out (`NA`), and a message and
the caption say so.

With few ratings per item and rater, the lines differ by chance. Use
[`interaction_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/interaction_statistic.md)
to test for rater x item bias.

## See also

[`facet_descriptives`](https://pgmj.github.io/easyRaschBayes/dev/reference/facet_descriptives.md),
[`interaction_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/interaction_statistic.md)

## Examples

``` r
# Each rater rates 20 persons of their own. R2 is severe on i3
set.seed(1)
d <- expand.grid(id = 1:60, item = c("i1", "i2", "i3", "i4"))
d$rater <- paste0("R", (d$id - 1) %/% 20 + 1)
theta <- rnorm(60)
bias <- ifelse(d$rater == "R2" & d$item == "i3", 1.5, 0)
d$rating <- 1 + rbinom(nrow(d), 3, plogis(theta[d$id] - bias))

plot_facet_profile(d, facet_var = rater, response_var = rating)
```
