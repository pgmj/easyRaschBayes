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
  anchor = c("gini", "mean"),
  anchor_items = NULL,
  prob = 0.95,
  rope = 0.5,
  refit = TRUE,
  covariate_var,
  covariate_values = NULL,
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
  Give either `group_var` or `covariate_var`.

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
  default) tests for a uniform location shift per item via item × group
  effects. `"non-uniform"` fits group-specific thresholds per item and
  computes per-threshold DIF effects as the difference between groups.
  Ignored for dichotomous models.

- anchor:

  How DIF is anchored when `anchor_items` is `NULL`. `"gini"` (the
  default) uses the single item chosen with the Gini criterion (Strobl
  et al., 2021). `"mean"` uses the mean of all items, which can flag
  items without DIF when several items have DIF in the same direction.
  With fewer than three items the Gini criterion cannot choose, and
  `"mean"` is used with a message. See Identification in Details.

- anchor_items:

  Optional character vector of item names whose DIF is set to average
  zero. Overrides `anchor`. The anchor is applied to the posterior draws
  after fitting, so it does not change the fitted model. See
  Identification in Details.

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
  compiled Stan code for faster sampling. If `FALSE`, the model is not
  fitted and the result holds what is needed to fit it yourself:
  `dif_formula`, `dif_data` (the data with the columns the function
  adds) and `dif_prior` (the priors of the DIF model, including those of
  the baseline model that apply), for example
  `brm(res$dif_formula, data = res$dif_data, prior = res$dif_prior, family = family(model))`.

- covariate_var:

  An unquoted name of a numeric person variable (e.g., `age`), used
  instead of `group_var`. DIF and impact are assumed to change linearly
  with it. Uniform and dichotomous DIF only. Persons without a value are
  left out with a message. See Continuous covariate in Details.

- covariate_values:

  The two values of `covariate_var` to compare, lower value first, for
  example `c(25, 65)`. DIF and impact are the differences between
  persons at the second and the first value. The default is the 10th and
  90th percentiles over persons.

- ...:

  Additional arguments passed to
  [`update.brmsfit`](https://paulbuerkner.com/brms/reference/update.brmsfit.html)
  when refitting the DIF model (e.g., `cores`, `control`). A `prior`
  given here for a specific coefficient takes precedence over the
  function's prior on it (see Details). A prior on the whole class `"b"`
  does not reach the DIF and group effects.

## Value

A list with the following elements:

- summary:

  A [`tibble`](https://tibble.tidyverse.org/reference/tibble.html) with
  one row per item (for uniform DIF) or per item × threshold (for
  non-uniform DIF) containing: `item`, optionally `threshold`,
  `dif_estimate` (posterior mean), `dif_lower`, `dif_upper` (credible
  interval), `dif_sd` (posterior SD), `pd` (probability of direction),
  `rope_percentage` (proportion inside ROPE), `flag` (classification)
  and `anchor` (whether the item is one of the anchor items). Positive
  DIF means the focal group gives higher responses to the item (or is
  more likely to respond above the threshold) than the model implies
  given the impact. A single anchor item with uniform or dichotomous DIF
  has DIF zero by definition and the flag `"Anchor"`.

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

- impact_draws:

  The posterior draws of the impact, with the same anchor as
  `dif_draws`.

- spacing_draws:

  The posterior draws behind `spacing`, or `NULL`.

- anchor:

  The anchor method used: `"gini"`, `"mean"` or `"items"` (from
  `anchor_items`).

- anchor_items:

  The anchor items used (all items for `"mean"`).

- anchor_criterion:

  A [`tibble`](https://tibble.tidyverse.org/reference/tibble.html) with
  one row per item: `item`, `dif` (posterior mean item DIF relative to
  the mean of all items, for threshold-level DIF the mean over the
  item's thresholds), `gini` (the Gini criterion when the groups are
  aligned at that item) and `gini_pick_percentage` (the percentage of
  posterior draws in which the item has the highest criterion). The Gini
  anchor is the item with the highest `gini`. `NULL` with fewer than
  three items.

- anchor_plot:

  A [`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html) of
  the Gini criterion across alignment points (Strobl et al., 2021), or
  `NULL` with fewer than three items.

- settings:

  A list with `prob`, `rope`, the items, the group levels and the DIF
  type, used by
  [`dif_reanchor`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_reanchor.md).
  With `covariate_var` also `covariate`: its name, the mean over persons
  and the two values compared. With `refit = FALSE` it holds only
  `covariate`, or is `NULL` without `covariate_var`.

- dif_model:

  The fitted DIF `brmsfit` object (if `refit = TRUE`), or `NULL`.

- dif_formula:

  The `brmsformula` used for the DIF model.

- dif_data, dif_prior:

  With `refit = FALSE` only: the data and the priors (a `brmsprior`, or
  `NULL` if there are no user-set priors) for fitting the DIF model
  yourself. For a fitted model, use `dif_model$data` and
  [`prior_summary`](https://mc-stan.org/rstantools/reference/prior_summary.html)`(dif_model)`.

- baseline_model:

  The original baseline model.

- plot:

  A [`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html)
  forest plot of DIF effects with credible intervals and ROPE.

## Details

For polytomous models, two types of DIF can be tested:

- Uniform DIF (`dif_type = "uniform"`, default):

  A single location shift per item across groups, modelled as an item ×
  group effect. This tests whether the average item difficulty differs
  between groups.

- Non-uniform / threshold-level DIF (`dif_type = "non-uniform"`):

  Each item receives group-specific thresholds. DIF effects are the
  differences in each threshold between groups, revealing whether DIF
  affects specific response categories.

In all cases a difference between the groups' latent means (impact) is
estimated separately from DIF. DIF is defined relative to an anchor: by
default a single item chosen with the Gini criterion (Strobl et al.,
2021). See Details.

DIF by a numeric person variable such as age is estimated without
cutting it into groups with `covariate_var`, as the difference between
two values of the variable.

The function constructs a DIF model from the baseline model. In the
formulas below, `g` is a 0/1 indicator of the focal group and `difc1`,
..., `difc(K-1)` are item × group contrasts that the function adds to
the data (see below):

- **Dichotomous models** (`family = bernoulli()`): The baseline
  `response ~ 1 + (1 | item) + (1 | id)` becomes
  `response ~ 1 + (1 | item) + (1 | id) + g + difc1 + ... + difc(K-1)`.

- **Polytomous uniform DIF** (`dif_type = "uniform"`): The baseline
  `response | thres(gr = item) ~ 1 + (1 | id)` becomes
  `response | thres(gr = item) ~ 1 + (1 | id) + g + difc1 + ... + difc(K-1)`.

- **Polytomous non-uniform DIF** (`dif_type = "non-uniform"`): The
  baseline becomes `response | thres(gr = item_group) ~ 1 + (1 | id)`,
  where `item_group` identifies each item × group combination, which
  gets its own thresholds. The person distribution has mean 0 in both
  groups, so a difference in latent means moves all thresholds of the
  focal group by the same amount. For each posterior draw, the threshold
  differences between groups are centred on their mean across items
  (each item weighted equally). The mean is the impact and the centred
  differences, with sign reversed, are the DIF.

In the dichotomous and uniform models, the DIF of the K items is written
as K - 1 sum-to-zero contrasts on an orthonormal basis, so the effect of
`g` is the impact relative to the mean of all items. The contrasts have
normal(0, 1) priors and `g` a normal(0, \\\sqrt{4 + 1/K}\\) prior. This
gives every pair of items the same prior on their DIF difference,
normal(0, \\\sqrt{2}\\), and is equivalent to giving each item its own
DIF effect with a normal(0, 1) prior and `g` a normal(0, 2) prior. The
anchor below then moves the impact and DIF to the anchor items. To
change these priors, set them per coefficient, e.g.
`set_prior("normal(0, 0.5)", class = "b", coef = "difc1")`; the names
are `difgroup` and `difc1` to `difc<K-1>` (with an `x` appended if the
data already have such columns). Use `refit = FALSE` to see them in
`dif_prior`. A prior on the whole class `"b"` does not change them,
because brms gives coefficient-specific priors precedence.

The baseline model must not contain `group_var` for these two models,
since the DIF model adds the group effect itself.

**Identification.** DIF and a difference in latent means cannot be told
apart without a constraint, since shifting every item for one group is
the same as shifting that group's persons. The data identify only impact
plus DIF for each item. The anchor fixes the split: in each posterior
draw, the mean DIF of the anchor items (for threshold-level DIF, the
mean over each item's thresholds) is subtracted from every DIF effect
and added to the impact. This is valid when the anchor items are free of
DIF, which the data cannot show. Interpret DIF as relative to the
anchor, not as absolute.

*Gini anchor* (`anchor = "gini"`, the default). The anchor point of
Strobl et al. (2021): the groups are aligned at the item where the Gini
index of the absolute item DIF is largest, that is, where a few items
differ a lot and the rest overlap. The criterion is computed on the
posterior means of the item DIF, so the anchor is one item, used in
every draw. Its DIF is zero by definition (for threshold-level DIF, the
mean of its thresholds is zero). The method assumes that most items are
free of DIF. When a majority of items share the same DIF, treating them
as the reference is an equally valid solution (Strobl et al., 2021).
`anchor_criterion` shows the criterion at each item and how often each
item would be chosen across the posterior draws, and `anchor_plot` shows
the criterion across alignment points. Several peaks of similar height
mean that different sets of items agree with each other.

*Mean anchor* (`anchor = "mean"`). DIF is zero on average across items.
The mean DIF of all items then becomes part of the impact. When several
items have DIF in the same direction, this moves the DIF-free items in
the other direction by that mean, and they can be flagged. The same
problem with the mean of all items as anchor is documented for
frequentist DIF tests (Wang, 2004).

*Named anchor items* (`anchor_items`). Anchor items can come from
substantive knowledge or from an anchor selection, for example
`easyRasch2::RMdifAnchor()`. With two or more anchor items, their own
DIF estimates show how much they disagree with each other.

The anchor is applied to the posterior draws, so
[`dif_reanchor`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_reanchor.md)
can change it without refitting the model, for example to anchor on two
items whose Gini criterion is about equally high.

In simulations of uniform DIF with a 3-category partial credit model, 6
or 10 items, 400 or 800 persons and DIF of 0.8 logits in none or two
items, items without DIF were flagged (credible interval excluding zero)
in 4.0–5.5\\ Gini anchor and up to 72\\ favoured the same group. The
Gini anchor detected DIF somewhat less often than the true anchor at 400
persons. A smaller simulation of threshold-level DIF gave the same
pattern. Results and code are in the package's development repository
(`dev/dif-anchor-studies.qmd`).

**Continuous covariate.** With `covariate_var`, the 0/1 indicator `g` is
replaced by `(covariate - mean) / (high - low)`, where `low` and `high`
are `covariate_values`. One unit is then the step from `low` to `high`,
so DIF and impact are differences in logits between two kinds of
persons, as for two groups, and the priors, the ROPE and the anchors
mean the same. The values rescale the estimates, and values further
apart make DIF larger relative to the ROPE and the prior. Choose them
for their meaning and before seeing the results. The coefficient names
in `dif_prior` are `difvalue` and `difc1` to `difc<K-1>`. DIF that rises
and then falls with the covariate can be missed, since the model is
linear. Check this with
[`plot_residual_covariate`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_residual_covariate.md),
applied to `dif_model`. The person distribution has the same variance at
every covariate value. In a simulation with 400 persons, 8 items with 4
categories and the Gini anchor, 3.1–4.3\\ zero, also when the latent
mean was curved or the latent variance changed along the covariate. A
linear DIF of 0.8 logits was found in 91\\ cases, and DIF that rose and
then fell by the same amount in 2\\ (`dev/dif-covariate-study.qmd` in
the development repository).

**Spacing.** For `dif_type = "non-uniform"`, the element `spacing`
compares the distances between adjacent thresholds across groups. A
common shift of all of an item's thresholds cancels in these
differences, so they need no anchor and are not affected by impact. A
spacing difference means that the groups use the response categories of
the item differently.

**Sign.** For every DIF type, positive DIF means that the focal group
(the second factor level) gives higher responses to the item than the
reference group at the same latent level (for threshold-level DIF: is
more likely to respond above that threshold), and positive impact means
the focal group has the higher latent mean.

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

Strobl, C., Kopf, J., Kohler, L., von Oertzen, T., & Zeileis, A. (2021).
Anchor point selection: Scale alignment based on an inequality
criterion. *Applied Psychological Measurement*, *45*(3), 214–230.
[doi:10.1177/0146621621990743](https://doi.org/10.1177/0146621621990743)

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

dif_result <- dif_statistic(
  model     = fit_base,
  group_var = gender,
  data      = df
)

dif_result$summary
dif_result$plot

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

# Uniform DIF (default): one shift per item, Gini anchor
dif_uni <- dif_statistic(fit_pcm, group_var = gender, data = df_pcm)
dif_uni$plot
dif_uni$anchor_criterion
dif_uni$anchor_plot

# Non-uniform DIF: threshold-level effects
dif_nu <- dif_statistic(fit_pcm, group_var = gender, data = df_pcm,
                         dif_type = "non-uniform")
dif_nu$summary
dif_nu$plot

# DIF by age, comparing persons aged 65 and 25
df_age <- na.omit(phq9[, c(paste0("q", 1:9), "age")])[1:200, ] %>%
  mutate(across(q1:q9, ~ .x + 1)) %>%
  rownames_to_column("id") %>%
  pivot_longer(!c(id, age),
               names_to = "item", values_to = "response")
fit_age <- update(fit_pcm, newdata = df_age)
dif_age <- dif_statistic(fit_age, covariate_var = age, data = df_age,
                         covariate_values = c(25, 65))
dif_age$summary
dif_age$plot
# }
```
