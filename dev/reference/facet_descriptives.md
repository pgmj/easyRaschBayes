# Descriptives for Many-Facet Data

Tables that describe ratings from several raters (or another facet)
before a model is fitted: the rating design, the ratings of each rater,
and the agreement of each pair of raters who rated the same persons.

## Usage

``` r
facet_descriptives(
  data,
  facet_var,
  response_var,
  item_var = item,
  person_var = id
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

## Value

A list with three elements:

- `design`:

  Tibble with columns `statistic` and `value` (text): the type of rating
  design, the number of persons, facet elements, items and ratings, and
  how the facet elements are linked.

- `facets`:

  Tibble with one row per facet element: the element (named after
  `facet_var`), `n_persons`, `n_ratings`, `pct_shared` (percent of its
  persons who were also rated by another element), `mean`, `sd`,
  `pct_lowest` and `pct_highest` (percent of ratings in the lowest and
  highest category) and `unused` (categories the element never used).

- `pairs`:

  Tibble with one row per pair of facet elements that rated the same
  persons on the same items: the two elements (for example `rater_1` and
  `rater_2`), `n_persons`, `n_ratings` (the number of person x item
  combinations rated by both), `mean_diff` (first minus second),
  `pct_exact` (percent identical ratings) and, with more than two
  categories, `pct_within1` (percent that differ by at most one
  category). `NULL`, with a message, if there are no such pairs.

## Details

**Design.** The type is one of: fully crossed (every person is rated by
every facet element on every item), partly crossed and connected, nested
(one facet element per person), disconnected (groups of facet elements
that share no persons), or not connected because some items and facet
elements are only observed together. The severity of raters can be
compared through the persons they share, directly or through other
raters. "Missing links" is 0 when the design separates the facet and
item effects from the person locations.

**Facet elements.** A rater with a low mean may be severe, or may have
rated persons with lower locations. The `facets` table does not separate
the two, unless all raters rated the same persons or persons were
assigned to raters at random.

**Pairs.** Both ratings are of the same person on the same item, so
differences between persons do not affect `mean_diff`. It can differ
from 0 because of severity, but also because two raters use the rating
scale differently, see
[`plot_facet_categories`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_facet_categories.md).
Agreement depends on how the ratings are distributed over the
categories, so there is no general value that is high enough.

## See also

[`plot_facet_design`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_facet_design.md),
[`plot_facet_categories`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_facet_categories.md),
[`plot_facet_profile`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_facet_profile.md),
and
[`facet_parameters`](https://pgmj.github.io/easyRaschBayes/dev/reference/facet_parameters.md)
for severity estimated by a model.

## Examples

``` r
# Simulated ratings: 60 persons, 3 items, 4 raters, two raters per person
set.seed(1)
d <- do.call(rbind, lapply(1:60, function(p) {
  expand.grid(id = p, item = c("i1", "i2", "i3"),
              rater = paste0("R", c((p - 1) %% 4 + 1, p %% 4 + 1)),
              stringsAsFactors = FALSE)
}))
severity <- c(R1 = -0.5, R2 = 0, R3 = 0.2, R4 = 0.6)
theta <- rnorm(60)
d$rating <- 1 + rbinom(nrow(d), 3, plogis(theta[d$id] - severity[d$rater]))

facet_descriptives(d, facet_var = rater, response_var = rating)
```
