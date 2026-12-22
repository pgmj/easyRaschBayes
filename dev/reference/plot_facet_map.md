# Facet Map (Wright Map) for a Many-Facet Rasch Model

Shows persons, the elements of a facet (for example raters), items and
the rating scale on one logit scale, the many-facet version of a Wright
map. Higher values mean more able persons, more severe raters and more
difficult items, so a person meets a severe rater and a difficult item
further to the right.

## Usage

``` r
plot_facet_map(
  model,
  facet_var,
  item_var = item,
  person_var = id,
  prob = 0.95,
  sort_elements = c("location", "data"),
  xlim = c(-4, 4),
  bins,
  category_labels = NULL,
  person_fill = "#0072B2",
  viridis_option = "G",
  viridis_begin = 0.9,
  viridis_end = 0.2,
  height_ratios = NULL,
  output = c("patchwork", "list")
)
```

## Arguments

- model:

  A fitted
  [`brmsfit`](https://paulbuerkner.com/brms/reference/brmsfit-class.html)
  many-facet Rasch model with family `acat` (logit link) or `bernoulli`,
  and the facet as a random intercept, a fixed effect or a threshold
  group, as in
  [`facet_parameters`](https://pgmj.github.io/easyRaschBayes/dev/reference/facet_parameters.md).

- facet_var:

  Unquoted name of the facet variable, for example `rater`.

- item_var:

  Unquoted name of the item variable. Default `item`.

- person_var:

  Unquoted name of the person variable. Default `id`.

- prob:

  Width of the equal-tailed credible intervals of the facet elements,
  items and thresholds. Default 0.95. `NULL` hides them.

- sort_elements:

  `"location"` (default) sorts the facet elements and items by location
  within each panel, `"data"` keeps the order of the factor levels.

- xlim:

  Numeric vector of length 2. Range of the logit axis, widened to fit
  all estimates. Default `c(-4, 4)`.

- bins:

  Number of bins of the person histogram. Default as in
  [`plot_targeting`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_targeting.md).

- category_labels:

  Optional labels for the response categories, one per category.
  Default: the category values in the data.

- person_fill:

  Fill colour of the person histogram.

- viridis_option, viridis_begin, viridis_end:

  Palette of the category bands, as in
  [`plot_targeting`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_targeting.md).

- height_ratios:

  Optional relative heights of the panels shown (persons, facet
  elements, items unless they are in the rating scale panel, and the
  rating scale for ordinal models). Default chosen from the number of
  rows.

- output:

  `"patchwork"` (default) returns the combined plot, `"list"` the panels
  and the tables behind them.

## Value

With `output = "patchwork"`, a `patchwork` object. With
`output = "list"`, a list with `p1` (persons), `p2` (facet elements),
`p3` (items, or `NULL` when the rating scale panel has one row per
item), `p4` (rating scale, or `NULL` for dichotomous models), `persons`
(person locations), `elements` (one row per facet element and item:
`facet`, `element`, `location`, `lower`, `upper`) and `scale` (one row
per scale row and threshold).

## Details

**Scale.** The model is read as \\\theta_v - \delta_i - \lambda_j -
\tau_k\\, with person location \\\theta_v\\, item location \\\delta_i\\,
facet element location \\\lambda_j\\ and the thresholds \\\tau_k\\
relative to them. In each posterior draw the item locations and the
facet locations are centred on their means, and the persons are shifted
by the same amount, so the relations between persons, items and raters
are those of the model. The facet locations are those of
[`facet_parameters`](https://pgmj.github.io/easyRaschBayes/dev/reference/facet_parameters.md).

**Persons** are the posterior means of the person random effects (EAP),
on this scale. Person x facet (halo) effects are not included.

**Rating scale.** The bottom panel shows where each response category is
the most likely rating, as in
[`plot_targeting`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_targeting.md).
With one set of thresholds (rating scale model) or thresholds by item
(`thres(gr = item)`) there is one row per item, at the item's own
thresholds for an average facet element, as in
[`plot_targeting`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_targeting.md).
These rows take the place of the item panel. With thresholds by facet
element (`thres(gr = rater)`) there is one row per element, for an
average item, and the item panel is kept. Points and intervals under the
bars are the thresholds with their credible intervals. Dichotomous
models have no rating scale panel.

## References

Linacre, J. M. (1989). *Many-facet Rasch measurement*. MESA Press.

Wright, B. D. & Stone, M. H. (1979). *Best Test Design*. MESA Press.

## See also

[`facet_parameters`](https://pgmj.github.io/easyRaschBayes/dev/reference/facet_parameters.md),
[`plot_targeting`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_targeting.md),
[`interaction_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/interaction_statistic.md)

## Examples

``` r
# \donttest{
library(brms)
# Simulated ratings: 60 persons, 3 items, 4 raters, two raters per
# person, 4 categories
set.seed(1)
d <- do.call(rbind, lapply(1:60, function(p) {
  expand.grid(id = p, item = c("i1", "i2", "i3"),
              rater = paste0("R", c((p - 1) %% 4 + 1, p %% 4 + 1)),
              stringsAsFactors = FALSE)
}))
theta <- rnorm(60)
sev <- c(R1 = -0.5, R2 = 0, R3 = 0.2, R4 = 0.6)
eta <- theta[d$id] - sev[d$rater]
d$rating <- 1 + rbinom(nrow(d), 3, plogis(eta))

fit <- brm(rating ~ 1 + item + (1 | rater) + (1 | id), data = d,
           family = acat, chains = 2, iter = 1000)
plot_facet_map(fit, facet_var = rater)
# }
```
