# Item Residuals Along a Continuous Covariate

Plots the observed minus the expected item score, smoothed over a
numeric person variable such as age, with one panel per item. A curve
that departs from 0 shows where along the variable persons score higher
or lower on the item than the model expects. Use it to look for
differential item functioning (DIF) without cutting the variable into
groups, and to check whether the linear DIF model of
[`dif_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_statistic.md)
with `covariate_var` is enough.

## Usage

``` r
plot_residual_covariate(
  model,
  covariate_var,
  data = NULL,
  item_var = item,
  person_var = id,
  items = NULL,
  span = 0.6,
  loo = TRUE,
  prob = 0.95,
  B = 1000,
  ndraws_use = NULL,
  ncol = NULL,
  output = c("ggplot", "data")
)
```

## Arguments

- model:

  A fitted
  [`brmsfit`](https://paulbuerkner.com/brms/reference/brmsfit-class.html)
  object with `family = acat`,
  [`bernoulli()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
  or
  [`hurdle_acat`](https://pgmj.github.io/easyRaschBayes/dev/reference/hurdle_acat.md):
  the model without DIF, or the `dif_model` of a
  [`dif_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_statistic.md)
  result.

- covariate_var:

  An unquoted name of a numeric person variable, for example `age`.

- data:

  An optional data frame with the person variable and `covariate_var`,
  in long format or with one row per person. Needed when the covariate
  is not in the model, since brms then drops it from the model data.
  Persons are matched by `person_var`.

- item_var:

  An unquoted variable name identifying the item grouping variable in
  the model data. Default is `item`.

- person_var:

  An unquoted variable name identifying the person grouping variable in
  the model data. Default is `id`.

- items:

  An optional character vector of item names to include. If `NULL` (the
  default), all items are included.

- span:

  Numeric in \\(0, 1\]\\. Share of the item's responses, those nearest
  in the covariate, that each point of the curve is based on. Smaller
  values show more local detail and more noise. Default is 0.6.

- loo:

  Logical. If `TRUE` (the default), the expected scores are
  leave-one-out (LOO) predictions, computed with the loo package. If
  `FALSE`, they are in-sample, and each response is then used in its own
  prediction.

- prob:

  Numeric in \\(0, 1)\\. Share of the simulated curves of an item that
  lie entirely within its band. Default is 0.95.

- B:

  Integer. Number of replicated datasets for the band. Default is 1000.

- ndraws_use:

  Optional positive integer, the number of posterior draws used. If
  `NULL` (the default), up to 1000 are used.

- ncol:

  Integer. Number of columns of panels.

- output:

  `"ggplot"` (the default) returns the plot. `"data"` returns the
  plotted data.

## Value

With `output = "ggplot"`, a
[`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html) object.
With `output = "data"`, a tibble with 40 rows per item: the item and the
covariate value (named after `item_var` and `covariate_var`), `residual`
(the smoothed observed minus expected score), `lower`, `upper` (the
band) and `outside` (whether the residual is outside the band). These
four are `NA` at covariate values outside the range of the item's
responses.

## Details

The residuals are in score points and are smoothed with a local linear
regression (tricube weights). The curve runs from the 2nd to the 98th
percentile of the covariate over persons. For an item answered only in
part of that range, it stops at the lowest and highest covariate value
among the item's responses.

The band shows where the curves fall for responses simulated from the
model's predictions. The model has been fitted to the observed
responses, so each item's residuals are already close to 0 on average,
and with the linear DIF model for the same covariate they also have
almost no linear trend. The simulated curves are corrected for this:
what the model would have fitted to the simulated responses, the item's
location and, for that DIF model, its linear change with the covariate,
is removed from them.

The band is simultaneous over the covariate: with `prob = 0.95`, 95% of
an item's simulated curves lie within it at all covariate values. It
covers one item at a time, so with several items the chance that some
curve leaves its band without DIF is higher than 5%. Read the shape and
size of a departure as well.

In a simulation with 400 persons, 8 items with 4 categories and no DIF,
the linear DIF model gave a curve outside the band for about 5% of the
items, and for at least one item in about one dataset of three. When one
item had DIF that rose and then fell along the covariate, by 0.8 logits,
its curve left the band in 82% of the datasets. About 7% of the items
without DIF then did so, and also when there was no DIF but the latent
mean was not linear in the covariate. The simulation study is reported
at <https://pgmj.github.io/rasch_book/chapters/bayes-dif.html>.

A difference in the latent variable along the covariate is not DIF. The
expected scores follow each person's responses to the other items, so
such a difference has little effect on the curves. DIF in one item can
affect the curves of the others, and DIF in the same direction in most
items cannot be told apart from a latent difference.

With the `dif_model` of
[`dif_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_statistic.md),
the curves should be close to 0. A remaining bend in an item's curve
means that its DIF is not linear in the covariate, so the DIF estimate,
the difference between two values, does not describe it well.

For the hurdle partial credit model, the score combines the two
submodels. If persons have several responses to the same item (raters or
time points), all are used, and the covariate must have one value per
person.

The band relies on random numbers. Use
[`set.seed`](https://rdrr.io/r/base/Random.html) for reproducible
results.

## See also

[`dif_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_statistic.md),
[`plot_calibration`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_calibration.md)

## Examples

``` r
# \donttest{
library(brms)
library(dplyr)
library(tidyr)
library(tibble)

df_age <- na.omit(phq9[, c(paste0("q", 1:9), "age")])[1:200, ] %>%
  mutate(across(q1:q9, ~ .x + 1)) %>%
  rownames_to_column("id") %>%
  pivot_longer(!c(id, age), names_to = "item", values_to = "response")

fit_pcm <- brm(
  response | thres(gr = item) ~ 1 + (1 | id),
  data   = df_age,
  family = acat,
  chains = 4,
  cores  = 1, # use more cores if you have
  iter   = 500 # use at least 2000
)

set.seed(1)
plot_residual_covariate(fit_pcm, age, data = df_age)

# The same plot for the model with linear DIF by age
dif_age <- dif_statistic(fit_pcm, covariate_var = age, data = df_age)
plot_residual_covariate(dif_age$dif_model, age, data = df_age)
# }
```
