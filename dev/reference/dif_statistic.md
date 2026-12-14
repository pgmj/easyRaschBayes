# Differential Item Functioning (DIF) Analysis for Bayesian IRT Models

Tests for differential item functioning (DIF) in Bayesian Rasch-family
models fitted with brms by comparing item parameters across subgroups
defined by an exogenous variable. The function fits a DIF model that
includes group-by-item interactions and summarizes the posterior
distribution of the DIF effects.

## Usage

``` r
dif_statistic(
  model,
  group_var,
  item_var = item,
  person_var = id,
  data = NULL,
  dif_type = c("uniform", "non-uniform"),
  anchor_items = NULL,
  prob = 0.95,
  rope = 0.5,
  refit = TRUE,
  ...
)
```

## Arguments

- model:

  A fitted
  [`brmsfit`](https://paulbuerkner.com/brms/reference/brmsfit-class.html)
  object from the baseline (no-DIF) model.

- group_var:

  An unquoted variable name identifying the grouping variable for DIF
  testing (e.g., `gender`). Must be a factor or character variable with
  exactly 2 levels in the current implementation. The second level (in
  factor level order) is the focal group, the first the reference group.

- item_var:

  An unquoted variable name identifying the item grouping variable.
  Default is `item`.

- person_var:

  An unquoted variable name identifying the person grouping variable.
  Default is `id`.

- data:

  An optional data frame containing all variables needed for the DIF
  model, including the group variable. If `NULL` (the default), the
  function attempts to use `model$data`. Since the baseline model
  formula typically does not include the group variable, brms will have
  dropped it from the stored model data. In that case, you must supply
  the original data frame here.

- dif_type:

  Character. For polytomous ordinal models only. `"uniform"` (the
  default) tests for a uniform location shift per item via item-specific
  random slopes of the group indicator. `"non-uniform"` fits
  group-specific thresholds per item and computes per-threshold DIF
  effects as the difference between groups. Ignored for dichotomous
  models.

- anchor_items:

  Optional character vector of item names whose DIF is set to average
  zero. `NULL` (the default) defines DIF relative to the average item,
  through the model's random-effect distribution in the dichotomous and
  uniform models and exactly in the non-uniform model. Naming all items
  therefore differs from `NULL` in the dichotomous and uniform models:
  it sets their sample mean DIF to exactly zero. The anchor is applied
  to the posterior draws after fitting, so it does not change the fitted
  model. See Identification in Details.

- prob:

  Numeric in \\(0, 1)\\. Width of the credible intervals. Default is
  0.95.

- rope:

  Numeric. Half-width of the Region of Practical Equivalence (ROPE)
  around zero for DIF effects, on the logit scale. Default is 0.5,
  corresponding to a practically negligible DIF effect. Set to 0 to skip
  ROPE analysis.

- refit:

  Logical. If `TRUE` (the default), the DIF model is fitted
  automatically by updating the baseline model via
  [`update`](https://rdrr.io/r/stats/update.html), which reuses the
  compiled Stan code for faster sampling. If `FALSE`, only the DIF model
  formula is returned (useful for manual fitting with custom settings).

- ...:

  Additional arguments passed to
  [`update.brmsfit`](https://paulbuerkner.com/brms/reference/update.brmsfit.html)
  when refitting the DIF model (e.g., `cores`, `control`).

## Value

A list with the following elements:

- summary:

  A [`tibble`](https://tibble.tidyverse.org/reference/tibble.html) with
  one row per item (for uniform DIF) or per item × threshold (for
  non-uniform DIF) containing: `item`, optionally `threshold`,
  `dif_estimate` (posterior mean), `dif_lower`, `dif_upper` (credible
  interval), `dif_sd` (posterior SD), `pd` (probability of direction),
  `rope_percentage` (proportion inside ROPE), `flag` (classification)
  and `anchor` (whether the item is in `anchor_items`). Positive DIF
  means the item (or threshold) is easier for the focal group than the
  model implies given the impact. A single anchor item with uniform or
  dichotomous DIF has DIF zero by definition and the flag `"Anchor"`.

- impact:

  A one-row
  [`tibble`](https://tibble.tidyverse.org/reference/tibble.html) with
  the posterior mean, SD and credible interval of the difference in
  latent means, focal minus reference group, in logits.

- spacing:

  For `dif_type = "non-uniform"`, a
  [`tibble`](https://tibble.tidyverse.org/reference/tibble.html) with
  one row per pair of adjacent thresholds of each item: `item`,
  `thresholds` (e.g. `"1-2"`), `estimate`, `sd`, `lower`, `upper`, `pd`,
  `rope_percentage` and `flag`. The estimate is the distance between the
  two thresholds in the focal group minus the same distance in the
  reference group, so positive means the focal group's thresholds are
  further apart. It does not depend on the anchor. Items with one
  threshold, and items whose groups do not use the same response
  categories, have no rows. `NULL` for the other DIF types or when no
  item has rows.

- dif_draws:

  A matrix of posterior draws for the DIF effects (draws × effects), for
  further analysis.

- spacing_draws:

  The posterior draws behind `spacing`, or `NULL`.

- anchor_items:

  The anchor items used, or `NULL` for the mean of all items.

- dif_model:

  The fitted DIF `brmsfit` object (if `refit = TRUE`), or `NULL`.

- dif_formula:

  The `brmsformula` used for the DIF model.

- baseline_model:

  The original baseline model.

- plot:

  A [`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html)
  forest plot of DIF effects with credible intervals and ROPE.

## Details

For polytomous models, two types of DIF can be tested:

- Uniform DIF (`dif_type = "uniform"`, default):

  A single location shift per item across groups, modelled as an
  item-specific random slope of the group indicator. This tests whether
  the average item difficulty differs between groups.

- Non-uniform / threshold-level DIF (`dif_type = "non-uniform"`):

  Each item receives group-specific thresholds. DIF effects are the
  differences in each threshold between groups, revealing whether DIF
  affects specific response categories.

In all cases a difference between the groups' latent means (impact) is
estimated separately from DIF, and DIF is defined relative to the
average item. See Details.

The function constructs a DIF model from the baseline model. In the
formulas below, `g` is a 0/1 indicator of the focal group that the
function adds to the data:

- **Dichotomous models** (`family = bernoulli()`): The baseline
  `response ~ 1 + (1 | item) + (1 | id)` becomes
  `response ~ 1 + group + (1 + group | item) + (1 | id)`. The fixed
  group effect is the impact and the group slope varying by item is the
  item-specific DIF.

- **Polytomous uniform DIF** (`dif_type = "uniform"`): The baseline
  `response | thres(gr = item) ~ 1 + (1 | id)` becomes
  `response | thres(gr = item) ~ 1 + (1 | id) + g + (0 + g | item)`. The
  fixed effect of `g` is the impact and the slope varying by item is the
  DIF.

- **Polytomous non-uniform DIF** (`dif_type = "non-uniform"`): The
  baseline becomes `response | thres(gr = item_group) ~ 1 + (1 | id)`,
  where `item_group` identifies each item × group combination, which
  gets its own thresholds. The person distribution has mean 0 in both
  groups, so a difference in latent means moves all thresholds of the
  focal group by the same amount. For each posterior draw, the threshold
  differences between groups are centred on their mean across items
  (each item weighted equally). The mean is the impact and the centred
  differences, with sign reversed, are the DIF.

**Identification.** DIF and a difference in latent means cannot be told
apart without a constraint, since shifting every item for one group is
the same as shifting that group's persons. The data identify only impact
plus DIF for each item. By default DIF is defined relative to the
average item: it is zero on average across items, by the random-effect
distribution in the dichotomous and uniform models and exactly in the
non-uniform model. The mean DIF of all items then becomes part of the
impact. When several items have DIF in the same direction, this moves
the DIF-free items in the other direction by that mean, and they can be
flagged. With large samples the credible intervals are narrow enough for
this to happen even when the shift is smaller than the ROPE, which gives
the flag `"DIF likely"`. The same problem with the mean of all items as
anchor is documented for frequentist DIF tests (Wang, 2004).

`anchor_items` defines DIF relative to the named items instead. In each
posterior draw, the mean DIF of the anchor items (for threshold-level
DIF, the mean over each item's thresholds) is subtracted from every DIF
effect and added to the impact. This is valid when the anchor items are
free of DIF, which the data cannot show. Anchor items can come from
substantive knowledge or from an anchor selection on the same data, for
example `easyRasch2::RMdifAnchor()`. With two or more anchor items,
their own DIF estimates show how much they disagree with each other.
Interpret DIF as relative to the anchor, not as absolute.

**Spacing.** For `dif_type = "non-uniform"`, the element `spacing`
compares the distances between adjacent thresholds across groups. A
common shift of all of an item's thresholds cancels in these
differences, so they need no anchor and are not affected by impact. A
spacing difference means that the groups use the response categories of
the item differently.

**Sign.** For every DIF type, positive DIF means the item or threshold
is easier for the focal group (the second factor level) than for the
reference group at the same latent level, and positive impact means the
focal group has the higher latent mean.

DIF effects are summarized using:

- Probability of Direction (pd):

  The proportion of the posterior on the dominant side of zero. Values
  \> 0.975 indicate strong directional evidence.

- ROPE:

  The Region of Practical Equivalence (Kruschke, 2018). If \> 95% of the
  posterior falls inside the ROPE, the DIF effect is practically
  negligible. If \> 95% falls outside, the effect is practically
  significant.

- Credible Interval:

  If the CI excludes zero, there is evidence of DIF at the specified
  credibility level.

## References

Kruschke, J. K. (2018). Rejecting or accepting parameter values in
Bayesian estimation. *Advances in Methods and Practices in Psychological
Science*, *1*(2), 270–280.

Bürkner, P.-C. (2021). Bayesian Item Response Modeling in R with brms
and Stan. *Journal of Statistical Software*, *100*, 1–54.
[doi:10.18637/jss.v100.i05](https://doi.org/10.18637/jss.v100.i05)

Wang, W.-C. (2004). Effects of anchor item methods on the detection of
differential item functioning within the family of Rasch models. *The
Journal of Experimental Education*, *72*(3), 221–261.
[doi:10.3200/JEXE.72.3.221-261](https://doi.org/10.3200/JEXE.72.3.221-261)

## See also

[`infit_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/infit_statistic.md)
for item fit,
[`q3_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/q3_statistic.md)
for local dependence,
[`brm`](https://paulbuerkner.com/brms/reference/brm.html),
[`hypothesis`](https://paulbuerkner.com/brms/reference/hypothesis.brmsfit.html).

## Examples

``` r
# \donttest{
library(brms)
library(dplyr)
library(tidyr)
library(tibble)

# --- Dichotomous Rasch with DIF testing ---

set.seed(123)
df <- expand.grid(item = paste0("I", 1:10), id = 1:200) %>%
  mutate(
    gender = rep(sample(c("M", "F"), 200, TRUE), each = 10),
    theta  = rep(rnorm(200), each = 10),
    delta  = rep(seq(-2, 2, length.out = 10), 200),
    dif    = ifelse(item == "I3" & gender == "F", 1.0,
             ifelse(item == "I7" & gender == "F", -0.8, 0)),
    p      = plogis(theta - delta - dif),
    response = rbinom(n(), 1, p)
  )

fit_base <- brm(
  response ~ 1 + (1 | item) + (1 | id),
  data   = df,
  family = bernoulli(),
  chains = 4, 
  cores  = 2, # use more cores if you have
  iter   = 1000 # use at least 2000 
)
#> Compiling Stan program...
#> Error in .fun(model_code = .x1): Boost not found; call install.packages('BH')

dif_result <- dif_statistic(
  model     = fit_base,
  group_var = gender,
  data      = df
)
#> Error: object 'fit_base' not found

dif_result$summary
#> Error: object 'dif_result' not found
dif_result$plot
#> Error: object 'dif_result' not found

# --- Partial Credit Model: uniform DIF ---

# The first 200 persons with gender recorded
df_pcm <- na.omit(phq9[, 1:10])[1:200, ] %>%
  mutate(across(q1:q9, ~ .x + 1)) %>%
  rownames_to_column("id") %>%
  pivot_longer(!c(id, gender),
               names_to = "item", values_to = "response")

fit_pcm <- brm(
  response | thres(gr = item) ~ 1 + (1 | id),
  data   = df_pcm,
  family = acat,
  chains = 4, 
  cores  = 2, # use more cores if you have
  iter   = 1000 # use at least 2000 
)
#> Compiling Stan program...
#> Error in .fun(model_code = .x1): Boost not found; call install.packages('BH')

# Uniform DIF (default): one shift per item
dif_uni <- dif_statistic(fit_pcm, group_var = gender, data = df_pcm)
#> Error: object 'fit_pcm' not found
dif_uni$plot
#> Error: object 'dif_uni' not found

# Non-uniform DIF: threshold-level effects
dif_nu <- dif_statistic(fit_pcm, group_var = gender, data = df_pcm,
                         dif_type = "non-uniform")
#> Error: object 'fit_pcm' not found
dif_nu$summary
#> Error: object 'dif_nu' not found
dif_nu$plot
#> Error: object 'dif_nu' not found
# }
```
