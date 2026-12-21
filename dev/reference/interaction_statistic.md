# Rater interaction (bias) analysis for many-facet Rasch models

Checks whether a rater (or other facet element) rates some items, or
some groups of persons, differently than the model with main effects
only predicts. This is the bias or interaction analysis of many-facet
Rasch measurement (Myford & Wolfe, 2003, 2004). Facet x item and facet x
item x group interactions are computed without refitting the model,
conditional on each person's total score. Facet x group interactions
(differential severity) refit the model with the interaction.

## Usage

``` r
interaction_statistic(
  model,
  facet_var,
  interaction = c("item", "group", "item_group"),
  group_var = NULL,
  item_var = item,
  person_var = id,
  data = NULL,
  prob = 0.95,
  rope = 0.5,
  adjust = c("simultaneous", "none"),
  anchor = c("gini", "median", "mean"),
  ndraws_use = NULL,
  refit = TRUE,
  ...
)
```

## Arguments

- model:

  A fitted
  [`brmsfit`](https://paulbuerkner.com/brms/reference/brmsfit-class.html)
  many-facet Rasch model (`bernoulli` or `acat` with logit link, as for
  the other conditional statistics).

- facet_var:

  Unquoted name of the facet variable, for example `rater`.

- interaction:

  Which interaction to check, see Details: `"item"` (facet x item, the
  default), `"group"` (facet x person group) or `"item_group"` (facet x
  item x person group, that is, DIF within each facet element).

- group_var:

  Unquoted name of a person-level grouping variable with exactly two
  levels. Required for `interaction = "group"` and `"item_group"`. The
  second factor level is the focal group.

- item_var:

  Unquoted name of the item variable. Default `item`.

- person_var:

  Unquoted name of the person variable. Default `id`.

- data:

  Optional data frame holding `person_var` and `group_var`. Needed when
  `group_var` is not in the model formula, because brms keeps only
  formula variables in `model$data`. Only the person to group mapping is
  taken from it.

- prob:

  Width of the credible intervals. Default 0.95.

- rope:

  Half-width of the region of practical equivalence around zero, in
  logits. Default 0.5, as in
  [`dif_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_statistic.md).
  Set to 0 to skip the ROPE.

- adjust:

  `"simultaneous"` (default) gives intervals that hold jointly for all
  rows of a table, so the flags control the chance of any false flag in
  the table. `"none"` gives a separate interval per row, as
  [`dif_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_statistic.md).
  See Details.

- anchor:

  For `interaction = "group"`: how the differential severity is anchored
  over the facet elements. `"gini"` (the default) aligns at the element
  chosen with the Gini criterion (Strobl et al., 2021), as
  [`dif_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_statistic.md).
  `"median"` uses the median element and `"mean"` the mean of all
  elements. The Gini anchor needs at least three elements; otherwise the
  mean is used, with a message. See Details. Ignored for the other
  interactions.

- ndraws_use:

  Optional number of posterior draws to use. Default `NULL` uses all
  draws. Not used for `interaction = "group"`, which uses all draws of
  the refitted model.

- refit:

  For `interaction = "group"`: if `TRUE` (the default) the model with
  the interaction is fitted by updating `model`. If `FALSE`, the result
  holds `refit_formula`, `refit_data` and `refit_prior` to fit it
  yourself, as in
  [`dif_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_statistic.md).

- ...:

  For `interaction = "group"`: further arguments to
  [`update.brmsfit`](https://paulbuerkner.com/brms/reference/update.brmsfit.html),
  for example `cores` or `control`.

## Value

A list with:

- summary:

  A [`tibble`](https://tibble.tidyverse.org/reference/tibble.html) with
  one row per interaction element. For `"item"`: `cell`, the item
  column, the facet column. For `"group"`: the facet column. For
  `"item_group"`: `cell`, the item column, the facet column, and the
  rater-specific DIF. Then `n_persons` (for the group interactions
  `n_reference` and `n_focal`), the persons with information on the
  element, `estimate`, `sd`, `lower`, `upper`, `pd`, `rope_percentage`,
  `flag`, `ppp` and `p_adj`. `"group"` has no `ppp`, and the Gini anchor
  element has the flag `"Anchor"`. Cells without persons with
  information (all with extreme total scores) are left out, with a
  message.

- common:

  For `"item_group"`: the same columns for the DIF shared by all facet
  elements, one row per item. `NULL` otherwise.

- draws, common_draws:

  Matrices (draws x elements) behind the estimates and intervals.

- impact, impact_draws:

  For `"group"`: the difference in latent means, focal minus reference
  group, with the same anchor (posterior mean, SD and interval), and its
  draws.

- refit_model, refit_formula:

  For `"group"`: the refitted `brmsfit` (`NULL` with `refit = FALSE`)
  and its formula. With `refit = FALSE` also `refit_data` and
  `refit_prior`.

- settings:

  A list with `interaction`, `prob`, `rope`, `adjust`, the variable
  names and the group levels, and for `"group"` the anchor used and the
  anchor element.

## Details

**The statistic** (`"item"` and `"item_group"`). For each posterior
draw, the item parameters and the facet effects are taken as known, and
each person's responses are compared with their expected values given
the person's total score, as in the conditional
[`infit_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/infit_statistic.md).
For an interaction element (one facet x item cell, or one facet
element's ratings of one item for one group of persons), let \\s_n\\ be
person \\n\\'s summed score in the element. The score \\T = \sum_n
(s_n - E\[s_n \| r_n\])\\ and the information \\I = \sum_n Var(s_n \|
r_n)\\ give \\T / I\\, one Newton step from zero of the conditional
maximum likelihood estimate of a shift in the element's location, in
logits. When an element holds several of a person's ratings, \\Var(s_n
\| r_n)\\ is that of their sum, from the elementary symmetric functions,
not the sum of their variances.

The same quantity is computed for data replicated from the model,
conditional on each person's total score. The estimate, interval, pd and
ROPE percentage describe the draws of the observed minus the replicated
value. The observed value alone would carry only parameter uncertainty
and give intervals that are far too narrow. `ppp` is the two-sided
posterior predictive p-value of the mean observed value against its
replicated distribution. `p_adj` is the single-step max-T adjusted
p-value of the estimate against zero, from the same draws and reference
distribution as the simultaneous interval (see the decision rule below):
it is below `1 - prob` when that interval excludes zero, whatever
`adjust` is. Unlike `p_adj` in
[`item_restscore_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/item_restscore_statistic.md),
it is not computed from the replicated values alone, because the
anchoring below shifts the observed values only.

**Interactions and signs.**

- `"item"`: the bias of each facet element on each item. Positive means
  lower ratings than expected (a more severe rating of that item), the
  sign of
  [`facet_parameters`](https://pgmj.github.io/easyRaschBayes/dev/reference/facet_parameters.md).
  The table of cell biases is anchored by Tukey's median polish
  (Fink, 1988) of the posterior means: the medians of each facet
  element's and each item's cells are removed, so the biases show
  departures from the main effects only. The same offsets are removed
  from every draw, which keeps the shape of the posterior. A random
  facet effect is shrunk toward zero, and without the anchoring the part
  it leaves out would appear as bias in all of that element's cells.
  Medians rather than means keep one strongly biased cell from moving
  the other cells of its element and item in the other direction.

- `"group"`: differential severity. Positive means the element gives the
  focal group higher ratings, relative to the anchor, the sign of
  [`dif_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_statistic.md).
  This interaction is not computed with the conditional statistic. Each
  person's total score contains the differential severity of the raters
  who rated the person, so conditional on it a rater's differential
  severity appears with the opposite sign in the other raters of the
  same persons. This is artificial DIF (Andrich & Hagquist, 2012). In
  simulations with two raters per person it flagged raters without
  differential severity in up to 47% of cases. Instead, the model is
  refitted with a group effect and one effect per facet element for the
  focal group, as
  [`dif_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_statistic.md)
  does for items (with the facet in the role of the item, the same
  sum-to-zero contrasts and priors). The group effect is the impact, the
  difference in latent means. Impact and differential severity are
  identified only up to a common shift, which the anchor fixes in each
  draw. With `anchor = "gini"` the anchor element has differential
  severity zero by definition.

- `"item_group"`: `common` holds the item DIF shared by all facet
  elements, and `summary` the part specific to each element (its own
  item DIF minus the common DIF). Both are centred on the mean over
  items, within each element for the specific part. Positive means
  higher ratings for the focal group.

**Nested designs.** With one rater per person (for example, teachers
rating their own students), a rater's severity toward a group shifts all
of a person's ratings equally and cannot be separated from the person's
location. A refitted model can then compare each rater's group
difference with the other raters' only under the assumption that the
true group difference is the same for every rater's persons, so for
`"group"` the function stops if no person is rated by more than one
facet element. `"item_group"` is identified within persons and works in
nested designs.

**Decision rule.** The flags follow
[`dif_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_statistic.md):
interval excluding zero and under 5% of the draws inside the ROPE gives
`"... detected"`, interval excluding zero only `"... likely"`, over 95%
inside the ROPE `"Negligible"`, otherwise `"Inconclusive"`. A rater x
item table has many cells, and with a separate 95% interval per cell
about 5% of the cells without bias are flagged `"likely"`. With
`adjust = "simultaneous"` the interval is the posterior mean plus or
minus \\c\\ posterior SDs, with \\c\\ the `prob` quantile over draws of
the largest absolute standardised deviation over the rows (a single-step
max-T interval; Hothorn, Bretz & Westfall, 2008), so that the intervals
hold jointly. The ROPE criterion of `"detected"` is a criterion of size
and is not adjusted. For `"item_group"`, the common and the specific
tables are adjusted separately. In simulations of rater x item tables (6
or 12 raters, 4 items, 200 or 400 persons), the simultaneous flags gave
at least one false flag in 6% to 13% of the tables and flagged 54% to
100% of the cells with a bias of 1 logit. For `"group"` with the Gini
anchor (same design, half the persons in each group, differential
severity of 1 logit for none, one or two raters), at most 5% of the
tables had a false flag, and 31% to 100% of the raters with differential
severity were flagged, the fewest with 12 raters and 200 persons. The
median anchor flagged more of them but gave false flags in up to 22% of
the tables, the mean in up to 93% when two raters favoured the same
group. `"item_group"` has not yet been evaluated in simulations.

## References

Andrich, D., & Hagquist, C. (2012). Real and artificial differential
item functioning. *Journal of Educational and Behavioral Statistics*,
*37*(3), 387–416.
[doi:10.3102/1076998611411913](https://doi.org/10.3102/1076998611411913)

Fink, A. M. (1988). How to polish off median polish. *SIAM Journal on
Scientific and Statistical Computing*, *9*(5), 932–940.

Hothorn, T., Bretz, F., & Westfall, P. (2008). Simultaneous inference in
general parametric models. *Biometrical Journal*, *50*(3), 346–363.

Myford, C. M., & Wolfe, E. W. (2003). Detecting and measuring rater
effects using many-facet Rasch measurement: Part I. *Journal of Applied
Measurement*, *4*(4), 386–422.

Myford, C. M., & Wolfe, E. W. (2004). Detecting and measuring rater
effects using many-facet Rasch measurement: Part II. *Journal of Applied
Measurement*, *5*(2), 189–227.

Strobl, C., Kopf, J., Kohler, L., von Oertzen, T., & Zeileis, A. (2021).
Anchor point selection: Scale alignment based on an inequality
criterion. *Applied Psychological Measurement*, *45*(3), 214–230.
[doi:10.1177/0146621621990743](https://doi.org/10.1177/0146621621990743)

## See also

[`facet_parameters`](https://pgmj.github.io/easyRaschBayes/dev/reference/facet_parameters.md),
[`infit_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/infit_statistic.md),
[`dif_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_statistic.md)

## Examples

``` r
# \donttest{
library(brms)
# Simulated ratings: 60 persons, 3 criteria, each person rated by two of
# three raters
set.seed(1)
persons <- data.frame(id = 1:60, gender = rep(c("f", "m"), 30),
                      theta = rnorm(60))
raters <- list(R1 = 1:40, R2 = 21:60, R3 = c(1:20, 41:60))
d <- do.call(rbind, lapply(names(raters), function(r) {
  expand.grid(id = raters[[r]], item = c("c1", "c2", "c3"), rater = r,
              stringsAsFactors = FALSE)
}))
d <- merge(d, persons)
b <- c(c1 = -0.5, c2 = 0, c3 = 0.5)
d$y <- rbinom(nrow(d), 1, plogis(d$theta - b[d$item]))

fit <- brm(y ~ 1 + item + (1 | rater) + (1 | id), data = d,
           family = bernoulli(), chains = 2, iter = 1000)
#> Compiling Stan program...
#> Error in .fun(model_code = .x1): Boost not found; call install.packages('BH')

# Rater x item bias
interaction_statistic(fit, facet_var = rater)$summary
#> Error: object 'fit' not found

# Differential severity by gender (gender is not in the model, so pass
# the data)
interaction_statistic(fit, facet_var = rater, interaction = "group",
                      group_var = gender, data = d)$summary
#> Error: object 'fit' not found
# }
```
