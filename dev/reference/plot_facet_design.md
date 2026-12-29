# Plot the Rating Design of Many-Facet Data

Shows how raters (or the elements of another facet) are linked by the
persons they rated: the number of persons shared by each pair of raters,
or a map of who rated whom.

## Usage

``` r
plot_facet_design(
  data,
  facet_var,
  response_var,
  item_var = item,
  person_var = id,
  type = c("auto", "shared", "map"),
  text_size = 3.5,
  viridis_option = "G"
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

- type:

  `"shared"` shows the number of persons rated by both elements of each
  pair, `"map"` shows which persons each element rated. `"auto"`
  (default) uses `"map"` for nested designs, where no persons are
  shared, and `"shared"` otherwise.

- text_size:

  Size of the numbers in the `"shared"` plot.

- viridis_option:

  Viridis palette of the `"shared"` plot.

## Value

A [`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html)
object.

## Details

The severity of two raters can be compared if they rated some of the
same persons, or if other raters link them. The raters must also have
items in common: if some items were only rated by some of the raters,
severity may not be separable from the item locations. The caption says
so when this is the case. In the map, a person with marks in two rows
links those raters. Persons are sorted by the combination of raters they
had.

## See also

[`facet_descriptives`](https://pgmj.github.io/easyRaschBayes/dev/reference/facet_descriptives.md)

## Examples

``` r
d <- expand.grid(id = 1:40, item = c("i1", "i2"),
                 rater = c("R1", "R2", "R3"))
d$rating <- rep(1:4, length.out = nrow(d))

# R1 and R2 share 10 persons, R2 and R3 share 5
linked <- subset(d, (rater == "R1" & id <= 20) |
                    (rater == "R2" & id > 10 & id <= 30) |
                    (rater == "R3" & id > 25))
plot_facet_design(linked, facet_var = rater, response_var = rating)
plot_facet_design(linked, facet_var = rater, response_var = rating,
                  type = "map")
```
