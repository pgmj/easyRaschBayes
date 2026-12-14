# PAV-Adjusted Calibration Plot for the Hurdle Partial Credit Model

The calibration check of
[`plot_calibration`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_calibration.md)
for a model fitted with the
[`hurdle_acat`](https://pgmj.github.io/easyRaschBayes/dev/reference/hurdle_acat.md)
custom family. For each item, the events are a response of 1 or higher
(the hurdle, symptom present), 2 or higher, and so on up to the highest
category. The predicted probability of each event combines both
submodels: \\P(y \ge k) = (1 - hu) P\_{sev}(y \ge k \mid y \> 0)\\.

## Usage

``` r
plot_calibration_hpcm(
  model,
  item_var = item,
  person_var = id,
  by = c("item", "pooled"),
  items = NULL,
  loo = TRUE,
  psis_object = NULL,
  band = c("joint", "independent"),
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
  object using the
  [`hurdle_acat`](https://pgmj.github.io/easyRaschBayes/dev/reference/hurdle_acat.md)
  custom family.

- item_var:

  An unquoted variable name identifying the item grouping variable in
  the model data. Default is `item`.

- person_var:

  An unquoted variable name identifying the person grouping variable in
  the model data. Default is `id`.

- by:

  `"item"` (the default) gives one panel per item and event. `"pooled"`
  gives one panel per event, with all selected items together.

- items:

  An optional character vector of item names to include. If `NULL` (the
  default), all items are included. For long scales, plot the items a
  few at a time. With `by = "facet"`, only responses to these items
  enter the facet panels.

- loo:

  Logical. If `TRUE` (the default), the predictions are leave-one-out
  (LOO) predictions from Pareto smoothed importance sampling (PSIS),
  computed with the loo package. If `FALSE`, the predictions are
  in-sample. In-sample predictions use each response in its own
  prediction, and each person's location is estimated from only a few
  responses, so the curves are steeper than the diagonal even when the
  model is correct. See Details.

- psis_object:

  An optional `psis` object for `loo = TRUE`, for example
  `loo::loo(model, save_psis = TRUE)$psis_object`. It must be computed
  from all draws (`ndraws_use = NULL`). If `NULL`, the PSIS weights are
  computed from
  [`log_lik`](https://mc-stan.org/rstantools/reference/log_lik.html).

- band:

  How the replicated data are simulated with `loo = FALSE`. `"joint"`
  (the default) simulates each replicate from one posterior draw, so the
  band includes posterior uncertainty. `"independent"` simulates from
  the mean predicted probabilities. With `loo = TRUE`, the replicates
  are simulated from the LOO predictions and `band` is ignored, since
  each response has its own LOO posterior.

- prob:

  Numeric in \\(0, 1)\\. Width of the band. Default is `0.95`.

- B:

  Integer. Number of replicated datasets for the band. Default is
  `1000`.

- ndraws_use:

  Optional positive integer. If specified, a random subset of posterior
  draws of this size is used. The predictions are held in memory as a
  draws x responses x categories array, so for large data a few hundred
  draws keep the memory use down. With `loo = TRUE`, fewer than 100
  draws give a warning, since the LOO weights are then unreliable.

- ncol:

  Integer. Number of columns when the panels are wrapped
  (`by = "pooled"`, or dichotomous items). Ignored for the item by event
  grid.

- output:

  `"ggplot"` (the default) returns the plot. `"data"` returns the
  plotted data.

## Value

As
[`plot_calibration`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_calibration.md).
Events are labelled with the response scores of the model data, starting
from 0, for example `"response ≥ 1"`.

## Details

The first event checks the hurdle submodel. The higher events check the
two submodels together, since a severity event can only occur when the
hurdle is crossed. Use it, for example, to compare a hurdle model with a
partial credit model fitted to the same data: both give predictions of
the same events.

See
[`plot_calibration`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_calibration.md)
for how the curve and the band are computed and how to read them. With
`loo = TRUE`, the log-likelihood comes from
[`log_lik_hurdle_acat`](https://pgmj.github.io/easyRaschBayes/dev/reference/log_lik_hurdle_acat.md),
which brms finds when easyRaschBayes is loaded.

## References

Säilynoja, T., Johnson, A. R., Martin, O. A., & Vehtari, A. (2025).
Recommendations for visual predictive checks in Bayesian workflow.
*arXiv*.
[doi:10.48550/arXiv.2503.01509](https://doi.org/10.48550/arXiv.2503.01509)

## See also

[`plot_calibration`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_calibration.md),
[`plot_icc_hpcm`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_icc_hpcm.md),
[`infit_statistic_hpcm`](https://pgmj.github.io/easyRaschBayes/dev/reference/infit_statistic_hpcm.md).

## Examples

``` r
if (FALSE) { # \dontrun{
# Fit a hurdle PCM with the hurdle_acat() family
fit <- brms::brm(
  brms::bf(
    response | brms::thres(gr = item) ~ 1 + (1 |g| id),
    hu ~ 0 + factor(item) + (1 |g| id)
  ),
  data     = dat,
  family   = hurdle_acat(),
  stanvars = hurdle_acat_stanvars()
)

set.seed(1)
plot_calibration_hpcm(fit, ndraws_use = 200)

# In-sample predictions, for comparison
plot_calibration_hpcm(fit, loo = FALSE, ndraws_use = 200)
} # }
```
