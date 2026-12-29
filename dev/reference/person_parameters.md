# Extract Person Parameters from a Bayesian Rasch Model

Extracts person ability estimates from a fitted Bayesian Rasch model.
Returns both Bayesian EAP (expected a posteriori) estimates with
posterior SDs and frequentist WLE (Warm's weighted likelihood) estimates
with standard errors, plus a lookup table mapping ordinal sum scores to
both scales.

## Usage

``` r
person_parameters(
  model,
  item_var = item,
  person_var = id,
  draws = FALSE,
  center = TRUE,
  theta_range = c(-7, 7)
)
```

## Arguments

- model:

  A fitted
  [`brmsfit`](https://paulbuerkner.com/brms/reference/brmsfit-class.html)
  object. Supported parameterisations:

  Polytomous ordinal (PCM)

  :   e.g., `family = acat` with `thres(gr = item)`, producing
      item-specific thresholds.

  Dichotomous Rasch (random items)

  :   e.g., `response ~ 1 + (1 | item) + (1 | id)` with
      `family = bernoulli()`.

  Dichotomous 1PL (fixed items)

  :   e.g., `response ~ 0 + item + (1 | id)` with
      `family = bernoulli()`.

  Rating scale model

  :   `family = acat` with common thresholds and item effects, e.g.,
      `response ~ 1 + (1 | item) + (1 | id)`.

- item_var:

  An unquoted variable name identifying the item grouping variable in
  the model data. Default is `item`.

- person_var:

  An unquoted variable name identifying the person grouping variable in
  the model data. Default is `id`.

- draws:

  Logical. If `TRUE`, a matrix of full posterior draws (persons x draws)
  is included in the output. Default is `FALSE`.

- center:

  Logical. If `TRUE` (the default), person parameters and item
  difficulties are recentered so that the mean item difficulty is zero,
  matching the convention in frequentist CML Rasch estimation. If
  `FALSE`, raw brms parameterisation is used.

- theta_range:

  A numeric vector of length 2 specifying the search range for the WLE.
  A WLE outside it is set to the nearer bound with an `NA` standard
  error. Default is `c(-7, 7)`.

## Value

A list with the following elements:

- person_estimates:

  A [`tibble`](https://tibble.tidyverse.org/reference/tibble.html) with
  one row per person containing: the person ID, `n_items` (number of
  items answered), `sum_score` (sum of the item scores, each scored from
  0), `eap` (posterior mean of person random effect), `eap_se`
  (posterior SD), `wle` (Warm's weighted likelihood estimate), and
  `wle_se` (asymptotic SE of the WLE). `wle` and `wle_se` are `NA` for
  models other than `bernoulli` and `acat` with the logit link, and when
  persons have several responses to the same item (see Details). Rows
  are ordered to match the original person order in the model data
  (i.e., the order of first appearance of each person ID).

- score_table:

  A [`tibble`](https://tibble.tidyverse.org/reference/tibble.html)
  mapping each sum score observed among persons who answered every item
  to the number of such persons, their mean EAP and mean EAP SE, and the
  WLE and WLE SE for that score on the complete item set. `NULL` for
  models other than `bernoulli` and `acat` with the logit link and equal
  discrimination, and when persons have several responses to the same
  item.

- draws_matrix:

  (Only if `draws = TRUE`) A numeric matrix with rows = persons and
  columns = posterior draws. Row names are person IDs. Rows are ordered
  to match the original person order in the model data. Can be passed
  directly to
  [`RMUreliability`](https://pgmj.github.io/easyRaschBayes/dev/reference/RMUreliability.md).

## Details

**EAP estimates** are extracted as the posterior means of the person
random effects (`r_id[j, Intercept]`) from
[`as_draws_df`](https://mc-stan.org/posterior/reference/draws_df.html),
with the posterior SD serving as the standard error. These are the
standard Bayesian point estimates and reflect shrinkage toward the
population mean.

**WLE estimates** (Warm, 1989) are computed from the posterior mean item
parameters by solving the Warm-corrected score equation \$\$r -
E(\theta) + J(\theta) / (2 I(\theta)) = 0\$\$ with
[`uniroot`](https://rdrr.io/r/stats/uniroot.html), where \\r\\ is the
sum score, \\E(\theta)\\ the expected sum score, \\I(\theta)\\ the test
information and \\J(\theta) = \sum_i \sum_c (c - E_i)^3 P\_{ic}\\ the
sum of third central moments. The correction reduces the finite-sample
bias of the MLE and keeps the estimate finite at the minimum and maximum
scores. The standard error is \\1 / \sqrt{I(\theta)}\\.

A sum score only has a WLE relative to the items that make it up.
Persons with missing responses therefore get the WLE for their sum score
on the items they answered, computed separately for each set of answered
items.

The sum score is sufficient for the person location only in `bernoulli`
and `acat` models with the logit link and equal discrimination. For
other links, such as cloglog or cauchit, for the `cumulative`, `sratio`
and `cratio` families, and for models with a discrimination parameter
(`disc`), the WLE and its standard error are therefore `NA` and
`score_table` is `NULL`, with a message. Persons with the same sum score
can then have different EAP estimates, so no table can convert sum
scores to locations. The EAP estimates come from the fitted model and
are returned for all of these models.

The WLE is also `NA`, and `score_table` `NULL`, when a person has more
than one response to the same item, as in many-facet models where
several raters rate each person. The sum score is then a sum over
raters, and its WLE would depend on which raters rated the person. Use
the EAP estimates, which take the rater effects in the model into
account. When each person was rated by a single rater, the WLE is
returned, but it ignores the severity of that rater, so use the EAP
estimates here too. In models with a person x rater (halo) term the sum
score is not sufficient, and only the EAP can be used (Robitzsch &
Steinfeld, 2018).

When `center = TRUE` (the default), item difficulty parameters are
shifted so their mean is zero, and EAP person parameters are shifted by
the same constant. WLE is computed from the centered item parameters.
This matches the convention in frequentist CML Rasch estimation.

**Row ordering:** Both `person_estimates` and `draws_matrix` preserve
the original person order from the model data (order of first appearance
of each person ID). This allows direct row-binding with the source data
without re-matching.

## References

Warm, T. A. (1989). Weighted likelihood estimation of ability in item
response theory. *Psychometrika*, *54*(3), 427–450.
[doi:10.1007/BF02294627](https://doi.org/10.1007/BF02294627)

Bürkner, P.-C. (2021). Bayesian Item Response Modeling in R with brms
and Stan. *Journal of Statistical Software*, *100*, 1–54.
[doi:10.18637/jss.v100.i05](https://doi.org/10.18637/jss.v100.i05)

Christensen, K. B., Kreiner, S. & Mesbah, M. (Eds.) (2013). *Rasch
Models in Health*. Iste and Wiley, pp. 63–70.

Robitzsch, A. & Steinfeld, J. (2018). Item response models for human
ratings: Overview, estimation methods, and implementation in R.
*Psychological Test and Assessment Modeling*, *60*(1), 101–139.

## See also

[`RMUreliability`](https://pgmj.github.io/easyRaschBayes/dev/reference/RMUreliability.md),
[`plot_targeting`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_targeting.md),
[`ranef`](https://rdrr.io/pkg/nlme/man/random.effects.html),
[`as_draws_df`](https://mc-stan.org/posterior/reference/draws_df.html).

## Examples

``` r
# \donttest{
library(brms)
library(dplyr)
library(tidyr)
library(tibble)

# --- Dichotomous Rasch Model (random items) ---

# PHQ-9 items dichotomised (any symptom vs none), for illustration only
df_rm <- phq9[1:200, 1:9] %>%
  mutate(across(everything(), ~ as.integer(.x > 0))) %>%
  rownames_to_column("id") %>%
  pivot_longer(!id, names_to = "item", values_to = "response")

fit_rm <- brm(
  response ~ 1 + (1 | item) + (1 | id),
  data   = df_rm,
  family = bernoulli(),
  chains = 4, cores = 2, iter = 1000 # use more iter and cores
)

# Basic usage — rows match original person order
pp <- person_parameters(fit_rm)
pp$person_estimates
pp$score_table

# With full posterior draws (e.g., for RMUreliability)
pp_draws <- person_parameters(fit_rm, draws = TRUE)
RMUreliability(pp_draws$draws_matrix)

# --- Polytomous PCM (acat) ---

df_pcm <- phq9[1:200, 1:9] %>%
  mutate(across(everything(), ~ .x + 1)) %>%
  rownames_to_column("id") %>%
  pivot_longer(!id, names_to = "item", values_to = "response")

fit_pcm <- brm(
  response | thres(gr = item) ~ 1 + (1 | id),
  data   = df_pcm,
  family = acat,
  chains = 4, cores = 2, iter = 1000 # use more iter and cores
)

pp_pcm <- person_parameters(fit_pcm)
pp_pcm$score_table
# }
```
