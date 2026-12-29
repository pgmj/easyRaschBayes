# PAV-Adjusted Calibration Plot of Response Category Events

Checks whether the model's predicted probabilities agree with the
observed responses, for each event "response in category \\k\\ or
higher". For each event, the observed 0/1 outcomes are smoothed against
the predicted probabilities with isotonic regression
(pool-adjacent-violators, PAV), which gives the conditional event
probability (CEP) at each prediction. A calibrated model gives a CEP
curve close to the diagonal. The grey band shows where CEP curves of
data simulated from the model fall. This follows the recommendation of
Säilynoja et al. (2025) for ordinal models, based on the CORP
reliability diagrams of Dimitriadis et al. (2021).

## Usage

``` r
plot_calibration(
  model,
  item_var = item,
  person_var = id,
  facet_var = NULL,
  by = c("item", "pooled", "facet"),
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
  object with `family = acat` (partial credit or rating scale model) or
  `family = bernoulli()` (dichotomous Rasch model). For the hurdle
  partial credit model, see
  [`plot_calibration_hpcm`](https://pgmj.github.io/easyRaschBayes/reference/plot_calibration_hpcm.md).

- item_var:

  An unquoted variable name identifying the item grouping variable in
  the model data. Default is `item`.

- person_var:

  An unquoted variable name identifying the person grouping variable in
  the model data. Default is `id`.

- facet_var:

  Optional unquoted variable name of a third facet in a many-facet Rasch
  model, for example `rater`. If `NULL` (the default), the model is a
  standard person x item model. See the section on many-facet models.

- by:

  `"item"` (the default) gives one panel per item and event, a check of
  each item's calibration. `"pooled"` gives one panel per event, with
  all selected items together, as in Säilynoja et al. (2025). `"facet"`
  (only with `facet_var`) gives one panel per facet element (for example
  per rater) and event, over the selected items.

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

With `output = "ggplot"`, a
[`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html) object.
With `output = "data"`, a tibble with one row per response and event:

- item:

  The item, named after `item_var`.

- facet:

  (Only with `facet_var`) The facet element, named after `facet_var`.

- event:

  The event as text: the name of the response variable, a "greater than
  or equal to" sign and the category. For example, the event for
  category 3 is a response of 3 or higher.

- .row:

  Row of the response in `model$data`.

- p:

  Predicted probability of the event (posterior mean, or LOO).

- cep:

  Conditional event probability, the PAV fit.

- lower, upper:

  Limits of the band at `p`.

- outside:

  `TRUE` when `cep` is outside the band.

- pareto_k:

  Pareto \\k\\ of the response's PSIS weights (`NA` when `loo = FALSE`).

## Details

An item with \\K\\ response categories has \\K - 1\\ events: a response
in the second category or higher, and so on up to a response in the
highest category. The predicted probability of each event is the sum of
the predicted category probabilities from that category up. The event
labels use the response values of the model data (brms codes `acat`
categories from 1). Items with fewer categories have fewer events. A
dichotomous item has one event, a response of 1.

The CEP is computed once, from the observed responses ordered by the
posterior mean (or LOO) prediction. Each replicate simulates new
responses at the same predictions and runs PAV in the same order. The
band is pointwise. Even under a correct model, some points of the curve
fall outside it, so the share outside is a description, not a test. Read
the shape of the curve. A curve flatter than the diagonal means the
model's predictions are too extreme for that event (the item
discriminates less than the model assumes). A curve steeper than the
diagonal means the item discriminates more. Misfit is relative: one item
with low discrimination makes the others look steeper. A curve entirely
above or below the diagonal means the event is under- or overpredicted.

The bars below 0 show how the predicted probabilities are distributed,
scaled to the tallest bar of each panel. Where the bars are low or
missing, the curve rests on few responses.

LOO predictions are the default because in-sample predictions mislead
this check. In a simulation of partial credit models (9 items, 4
categories, 300 and 1000 persons, 100 datasets each), data generated
from the fitted model gave in-sample curves with a slope of about 1.3
against the diagonal, and 12-18% of the responses at n = 1000 had a CEP
outside the band. With LOO the slope was 1.02-1.06 and 3-4% were
outside. When one item had half the discrimination of the others, it
looked best in-sample (slope about 1, fewest outside) and the items that
fitted looked worst. With LOO it had the largest share outside in
98-100% of the datasets. Use `loo = FALSE` only to compare with the
in-sample view. The simulation study is reported at
<https://pgmj.github.io/rasch_book/chapters/bayes-pav-calibration.html>.

With `loo = TRUE`, responses with a high Pareto \\k\\ have unreliable
LOO predictions. A message gives their number, and the values are in the
`pareto_k` column of `output = "data"`.

With `by = "pooled"`, each response is in the panel of its event, and
the item column shows which item it belongs to.

The band relies on random numbers. Use
[`set.seed`](https://rdrr.io/r/base/Random.html) for reproducible
results.

## Many-facet models

With `facet_var`, for example `facet_var = rater` in
`rating ~ 1 + item + (1 | rater) + (1 | id)`, the predictions include
the facet effects, so each response's predicted probability is for its
own item and rater. `by = "item"` pools the raters within each item, and
`by = "facet"` pools the items within each rater. Compare the raters
with each other. The model has one discrimination for all raters, so an
inconsistent rater lowers it, and the curves of the other raters then
become steeper than the diagonal. A rater who avoids the outer
categories (central tendency) shows a curve above the diagonal for the
lowest event and below it for the highest.

With few ratings per person, in-sample predictions can hide an
inconsistent rater, because each person's location is estimated from the
same ratings. In the simulated data of the many-facet vignette (one
rater with discrimination 0.4, 12 ratings per person), that rater stood
out with `loo = TRUE` and not in-sample. Thresholds by rater
(`thres(gr = rater)`) give each rater their own events when the raters
use different numbers of categories. If the model has a person x facet
term such as `(1 | rater:id)` (a halo effect), the predictions include
it, and a message says so.

## References

Säilynoja, T., Johnson, A. R., Martin, O. A., & Vehtari, A. (2025).
Recommendations for visual predictive checks in Bayesian workflow.
*arXiv*.
[doi:10.48550/arXiv.2503.01509](https://doi.org/10.48550/arXiv.2503.01509)

Dimitriadis, T., Gneiting, T., & Jordan, A. I. (2021). Stable
reliability diagrams for probabilistic classifiers. *Proceedings of the
National Academy of Sciences, 118*(8), e2016191118.
[doi:10.1073/pnas.2016191118](https://doi.org/10.1073/pnas.2016191118)

## See also

[`plot_icc`](https://pgmj.github.io/easyRaschBayes/reference/plot_icc.md),
[`infit_statistic`](https://pgmj.github.io/easyRaschBayes/reference/infit_statistic.md),
[`item_restscore_statistic`](https://pgmj.github.io/easyRaschBayes/reference/item_restscore_statistic.md).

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

set.seed(1)
plot_calibration(fit_pcm, ndraws_use = 200, B = 200) # use B = 1000

# All items together, one panel per event
plot_calibration(fit_pcm, by = "pooled", ndraws_use = 200, B = 200)

# In-sample predictions, for comparison
plot_calibration(fit_pcm, loo = FALSE, ndraws_use = 200, B = 200)
# }
```
