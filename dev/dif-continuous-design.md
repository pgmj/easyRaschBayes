# DIF by a continuous covariate in dif_statistic(): design (2026-12-23)

Status 2026-12-23: step 1 implemented as `dif_statistic(covariate_var =,
covariate_values =)`. The user agreed on the 10th and 90th percentiles as
default and on a linear effect. Step 2 implemented as
`plot_residual_covariate()`. Minimal simulation run on the
host 2026-12-25, results in `dev/dif-covariate-study.qmd`. Remaining: the
vignette example. The feasibility fits are in
`dev/dif_continuous_proto.R`.

## Goal

Estimate DIF by a numeric person variable such as age, in logits with credible
intervals, without cutting it into groups. The smoothed residuals
(`dev/covariate-residuals-plan.md`) show the form of a departure but give no
effect size.

## Model

The uniform DIF model already codes the group as a number g (0/1) and adds
g + K - 1 sum-to-zero item contrasts multiplied by g. Replace g with a scaled
covariate:

    x = (age - mean(age)) / (high - low)

where `low` and `high` are two covariate values to compare. Then

- the coefficient of x is the impact: the difference in latent mean between
  persons at `high` and at `low`,
- each item's DIF is its difference in location between `high` and `low`.

Both are differences between two kinds of persons in logits, as for two
groups. The priors, the anchors (Gini, mean, named items), `dif_reanchor()`,
pd, ROPE and the forest plot therefore apply without change. Scaling by the
SD instead would make the ROPE of 0.5 and the normal(0, 1) prior mean
something else than for groups, and the result harder to explain.

Default `low` and `high`: the 10th and 90th percentiles over persons, printed
in the output and plot label ("age 54 vs. 21" for `phq9`). The user can set them. They
rescale the estimates and, through the prior and the ROPE, the conclusions, so
they should be chosen for their meaning and not after seeing the results.

## Feasibility check

The same model with x in SD units, fitted with the package's own extraction
and anchoring code. About 30 s with stanli (600 persons, 9 items, 2 chains),
largest Rhat 1.011.

| Simulated data | True | Estimate, per SD of age (95% CI) |
|---|---|---|
| DIF in q5 | 0.60 | 0.58 (0.42, 0.75) |
| Impact | 0.40 | 0.43 (0.28, 0.58) |
| Other eight items | 0 | -0.11 to 0.05, all intervals include 0 |

The Gini anchor chose q9, an item without DIF. With the mean of all items as
anchor, q4 and q8 were flagged without having DIF (-0.16 and -0.13, intervals
excluding 0). This is the known problem with that anchor, and the reason to
keep Gini as the default here too.

On `phq9`, with the Gini anchor (q7): q6 -0.20 (-0.36, -0.04) and q9 -0.20
(-0.35, -0.05) per SD of age (12.8 years), and q4 -0.16 (-0.32, 0.00). These
are the three items that stood out in the residual plot. Impact -0.04 (-0.19,
0.11).

## Interface

    dif_statistic(model, covariate_var = age, data = d)
    dif_statistic(model, covariate_var = age, covariate_values = c(25, 65),
                  data = d)

- A separate argument, not a numeric `group_var`. Today a numeric `group_var`
  with two values is treated as groups and one with more values stops, and a
  silent change of meaning would be easy to miss. Exactly one of `group_var`
  and `covariate_var` must be given.
- `dif_type = "non-uniform"` stops with an explanation. Thresholds per item x
  group have no direct counterpart.
- Same output elements. `settings` also stores the covariate name, its mean and
  the two values, so estimates can be converted to other units.
- Checks: numeric, varies, one value per person (stop if it changes within a
  person), persons with a missing covariate left out with a message, and the
  covariate not already in the baseline formula.

## Is the relation linear?

The model assumes that DIF and impact change linearly with the covariate. A
departure that goes up and then down would be missed. Two steps:

1. First version: linear only, with the residual plot as the check. Drawn for
   the fitted DIF model, the curves should be flat. A remaining bend means the
   linear model is not enough.
2. Later, if needed: a spline basis with a few columns, each multiplied by the
   same item contrasts. The DIF of an item is then a curve, still anchored per
   draw, and summarised as the difference between `low` and `high`. The Gini
   criterion would need one number per item, for example that difference.

## Companion plot

`plot_residual_covariate()`: observed minus LOO expected score,
smoothed, one panel per item, band from simulated responses. Works on the
baseline model (where is the DIF?) and on the DIF model (is linear enough?).
Not the paper's PAV version, which cannot show this in a model without the
covariate.

## Wang et al. (2018): what it adds

Wang, Strobl, Zeileis & Merkle, Psychometrika 83(1), 132-155. Score-based tests
for the two-parameter model: fit the model without DIF, order persons by the
covariate, and test whether the cumulative casewise derivatives (scores) of a
parameter drift from 0. The covariate can be continuous, ordinal or
categorical, and no groups or cut points are needed.

- **Same quantity as the residual plot.** In the PCM the score for a uniform
  shift of an item is the expected minus the observed item score. The plot
  shows it smoothed, the test accumulates it. This is a better basis for the
  plot than the PAV residuals.
- **A test, not an effect size.** It finds departures of any form, including
  non-linear ones, but gives no DIF in logits. It complements the linear model.
- **Impact has to be modelled.** The authors show that a mean or variance that
  changes with the covariate looks like DIF if ignored. In their example
  (mathematics items, SES) the apparent DIF disappeared once the person means
  and variances could differ. Our model has linear impact and one common
  variance, hence the two added simulation conditions.
- **All items are the anchor**, so DIF in one item can spread to others. Their
  simulations had one violating parameter. Their suggested remedy is to free
  the worst item and repeat.
- Their simulations used binary items and ordinal covariates with 4 to 12
  levels, not continuous ones, and pairwise (and marginal) ML.

Tried here with conditional ML (`dev/dif_score_test_proto.R`), as Strobl et al.
(2015) did for the Rasch model according to Wang et al. Conditioning on the sum
score removes impact of any form. Runs in seconds.

| Data | Item | Statistic | p | Holm p |
|---|---|---|---|---|
| Simulated | q5 (DIF) | 3.83 | < 0.0001 | < 0.0001 |
| Simulated | q4, largest without DIF | 1.62 | 0.011 | 0.085 |
| phq9 | q9 | 1.61 | 0.011 | 0.10 |
| phq9 | q7 | 1.31 | 0.065 | 0.52 |
| phq9 | q6 | 1.30 | 0.069 | 0.52 |

The test finds the simulated DIF. In `phq9` no item remains after adjusting for
nine items, so the DIF model's intervals for q6 and q9, which are unadjusted
and relative to the anchor q7, are weak evidence. The two methods also ask
different questions: q7 departs in the other direction and is the anchor,
which makes q6 and q9 look further away than relative to all items.

`easyRasch2::RMdifTree()` already uses score-based tests of all item parameters
together, to split the sample. A per-item conditional test would fit
easyRasch2 better than this package. Not decided.

## Before release

- Simulation, **ask first**, host run: share of DIF-free items flagged and
  power for the Gini anchor, with 0, 1 and 2 DIF items (same direction), n 300
  to 1000, impact 0 and present, a skewed covariate, one condition with
  non-linear DIF, and two with impact the model does not describe: a latent mean
  that is non-linear in the covariate, and a latent variance that changes with it. The existing DIF simulations cover groups only.
- Tests without sampling: scaling, checks, and that a covariate with two
  values 0/1, compared at 0 and 1, gives the same DIF model as `group_var`
  apart from centring.
- Help page, NEWS, and a short example with age in the PCM vignette.
- Literature: Wang et al. (2018) for DIF along a continuous variable without
  groups (see below). It does not cover our model, an item x covariate effect.
  A source for that is still missing.

### Minimal simulation

`dev/dif_covariate_sim.R`: 6 cells (no DIF, one and two DIF items, curved DIF,
curved impact, changing latent SD), 400 persons, 8 items with 4 categories, 200
replications per cell. Run on the host 2026-12-25, no failed
replications, write-up in `dev/dif-covariate-study.qmd`. It leaves out of the list above: other sample sizes, a skewed
covariate, a cell without impact, and the plot for the model without DIF.

## Order of work

1. `covariate_var` in `dif_statistic()` with tests.
2. `plot_residual_covariate()`.
3. Simulation script for the host.
4. Vignette example, after the simulation. Section "DIF by age" written
   2026-12-24, before the simulation, at the user's request
   (`vignettes/pcm-rasch-analysis.Rmd.orig`). Ages 25 and 55 are compared. It
   says that error rates have not been studied for a numeric variable. Knitted
   in a scratch copy with a short fit only. Remaining: the host fit
   (`FIT=dif_age`), a paragraph interpreting its results, and the knit. Revise
   the sentence on error rates when the simulation is done.
