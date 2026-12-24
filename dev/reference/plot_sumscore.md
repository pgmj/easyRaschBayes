# Sum Score Predictive Check

Compares the observed distribution of sum scores with the distribution
the model predicts for new persons, drawn from the estimated person
distribution. Item fit statistics are conditional on the person or on
the total score, so they say little about whether the normal
distribution of person locations fits. This plot does, and it can be
used to compare a partial credit model with a hurdle partial credit
model.

## Usage

``` r
plot_sumscore(
  model,
  item_var = item,
  person_var = id,
  score = c("sum", "count"),
  prob = 0.95,
  ndraws_use = NULL,
  output = c("ggplot", "data")
)
```

## Arguments

- model:

  A fitted
  [`brmsfit`](https://paulbuerkner.com/brms/reference/brmsfit-class.html)
  object with `family = acat` (partial credit or rating scale model),
  `family = bernoulli()` (dichotomous Rasch model) or the
  [`hurdle_acat`](https://pgmj.github.io/easyRaschBayes/dev/reference/hurdle_acat.md)
  custom family (hurdle partial credit model). The model type is read
  from the fit.

- item_var:

  An unquoted variable name identifying the item grouping variable in
  the model data. Default is `item`.

- person_var:

  An unquoted variable name identifying the person grouping variable in
  the model data. Default is `id`.

- score:

  `"sum"` (the default) uses the sum score, with the lowest category of
  each item scored 0. `"count"` uses the number of items answered above
  the lowest category. In a hurdle partial credit model the count
  depends on the hurdle part only. For dichotomous items the two are the
  same.

- prob:

  Width of the pointwise intervals. Default is 0.95.

- ndraws_use:

  Optional positive integer. Number of posterior draws to use. If `NULL`
  (the default), up to 1000 draws are used.

- output:

  `"ggplot"` (the default) returns the plot. `"data"` returns the
  plotted data.

## Value

With `output = "ggplot"`, a
[`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html) object.
With `output = "data"`, a tibble with one row per possible score:

- score:

  The score.

- observed:

  Number of persons with the score.

- predicted:

  Posterior predictive median of that number.

- lower, upper:

  Limits of the `prob` interval.

- outside:

  `TRUE` when `observed` is outside the interval.

## Details

For each posterior draw, new persons are drawn from the person
distribution estimated in that draw, as many as in the data. They
respond to the same items, and the number of persons at each score is
counted. When the model has several person effects, as in the hurdle
partial credit model, they are drawn jointly with their estimated
correlation. Predictions for the persons in the data are not used, since
their locations are estimated from the same responses, which weakens the
check.

The plot is a discrete rootogram (Säilynoja et al., 2025; Kleiber &
Zeileis, 2016). The vertical axis has a square root scale, so that small
counts can be read, and shows the actual counts.

**Reading the plot.** The item thresholds and the standard deviation of
the person distribution are estimated from the same responses, so the
mean and spread of the scores will usually agree with the model. Look at
the shape: too many persons with the lowest or highest score, skewness,
or two groups. The intervals are pointwise, so a few scores can be
outside them under a correct model. Look for neighbouring scores that
depart in the same direction.

A departure does not show that the person distribution is the cause.
Local dependence and items that discriminate differently also change the
distribution of sum scores, so check item fit and local dependence
first.

**Missing responses.** Sum scores can only be compared between persons
who answered the same items. Persons who did not answer all items are
left out, with a message. Designs in which a person has several
responses to the same item, such as ratings by several raters, are not
supported.

The predictions rely on random numbers. Use
[`set.seed`](https://rdrr.io/r/base/Random.html) for reproducible
results.

## References

Kleiber, C., & Zeileis, A. (2016). Visualizing count data regressions
using rootograms. *The American Statistician, 70*(3), 296-303.
[doi:10.1080/00031305.2016.1173590](https://doi.org/10.1080/00031305.2016.1173590)

Säilynoja, T., Johnson, A. R., Martin, O. A., & Vehtari, A. (2025).
Recommendations for visual predictive checks in Bayesian workflow.
*arXiv*.
[doi:10.48550/arXiv.2503.01509](https://doi.org/10.48550/arXiv.2503.01509)

## See also

[`plot_calibration`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_calibration.md),
[`plot_targeting`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_targeting.md),
[`hurdle_acat`](https://pgmj.github.io/easyRaschBayes/dev/reference/hurdle_acat.md).

## Examples

``` r
# \donttest{
library(brms)
library(dplyr)
library(tidyr)
library(tibble)

df_pcm <- phq9[1:200, 1:9] %>%
  mutate(across(everything(), ~ .x + 1)) %>%
  rownames_to_column("id") %>%
  pivot_longer(!id, names_to = "item", values_to = "response")

fit_pcm <- brm(
  response | thres(gr = item) ~ 1 + (1 | id),
  data   = df_pcm,
  family = acat,
  chains = 4,
  cores  = 1, # use more cores if you have
  iter   = 500 # use at least 2000
)

plot_sumscore(fit_pcm)

# Number of symptoms reported at all
plot_sumscore(fit_pcm, score = "count")
# }
```
