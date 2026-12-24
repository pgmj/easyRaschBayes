# Sum score predictive check: plan (2026-12-23)

Status: prototype built and run on three saved fits (2026-12-23), see the last
section. Implemented as `plot_sumscore()` (`R/sumscore_plot.R`). No simulation
has been run.

## Purpose

Compare the observed sum score distribution with the one the fitted model
predicts for **new persons** from the estimated latent distribution. The item
level tools (infit, item-restscore, `plot_calibration()`) condition on the
person or on the total score, so they largely do not check whether the normal
person distribution fits. EAP locations and marginal reliability rely on it.

A response level LOO-PIT ECDF was considered first and set aside. With 2-4
categories the randomised PIT is mostly noise, pooling lets items that
discriminate too much and too little cancel, and per item it adds little to
infit and the calibration plot. A sum score has many more values.

## What it can and cannot show

- **Shape, not location or spread.** The thresholds and the person SD are
  estimated from the same responses, so the mean and SD of the predicted sum
  scores should be close to the observed ones almost by construction. The
  information is in the shape: a spike at 0 or the maximum, skewness, two
  groups, heavy tails.
- **Not specific.** Local dependence, items with different discrimination and
  threshold misfit also change the sum score distribution. A departure says
  that something is wrong with the joint model, not that it is the person
  distribution. Read it after the item level checks.
- **Not a reason to abandon conditional item fit**, which does not use the
  person distribution.

## Computation

For each posterior draw s:

1. Draw new persons from the estimated latent distribution of draw s. With
   several person effects (hurdle PCM: hurdle and severity; MFRM with a halo
   term) use their joint covariance, and new levels for all of them.
2. Simulate responses to the same items each observed person answered (and
   the same raters in an MFRM), and keep person covariates in the model.
3. Sum per person and count persons at each score.

`brms::posterior_predict()` does steps 1-2 with new ids,
`allow_new_levels = TRUE` and `sample_new_levels = "gaussian"`. The default
("uncertainty") resamples the estimated persons and can hide some of the misfit
looked for, so the setting must be explicit. To verify: support for
`hurdle_acat`, and that one new person gets the same draw on all items.

Predictions for the *observed* persons should not be used: their effects are
estimated from the same responses, which weakens the check (see the prototype
results).

`acat` responses are coded from 1 in brms and are recoded to start at 0.

## Plot

Observed counts as bars per sum score. Predicted median as points and a 95%
pointwise interval per score. Caption states n, the interval, that it is
pointwise, and that predictions are for new persons. `theme_bw()`, colours as
in the other plots. `output = c("ggplot", "data")`.

Check `bayesplot::ppc_bars()` first (observed bars, predicted intervals for
discrete outcomes) before writing the plot ourselves.

Working name: `plot_sumscore()`, one function for both model types (user,
2026-12-23). The model type is read from the family. `score = c("sum",
"count")` chooses the score: the count is the number of items above the lowest
category, which in the hurdle model depends on the hurdle part only.

## Missing responses

Sum scores are only comparable between persons who answered the same items.
Proposal: persons with complete responses only, the number left out in the
caption, and the same restriction in the replicates. In an MFRM where persons
have different numbers of ratings the sum score has no common range: stop with
a message, or leave MFRM out of the first version.

## Example

The hurdle vignette data are the natural case: does the PCM reproduce the
number of persons with score 0 (216 in the vignette), and does the hurdle PCM?
Use the saved fits, no refit is needed.

## Order of work

1. Prototype in `dev/` on the saved PCM and hurdle fits. Compute it, check
   the brms points above, and look at the plot.
2. Decide from the prototype whether it earns an exported function.
3. Null check: how often observed counts fall outside the pointwise interval
   when the model is correct. Reusing the data for estimation should make this
   conservative. **Ask before running**, full run on the host.
4. Function, tests, help page, NEWS, pkgdown, vignette section.
5. Randomised PIT ECDF of the sum score only if step 1 shows something the
   band plot does not. It is one summary with a simultaneous band, but
   harder to read.

## Simulation conditions (user, 2026-12-23; ask before running)

Person distributions: normal (null), skewed, heavy-tailed, and mixtures of two
normal groups, including a mixture with a group near the floor (persons
without symptoms), which is close to what the hurdle model describes. n from
200 to 1000. Outcome: how often counts fall outside the interval, and which
shape summaries react. Fitted models assume a normal distribution throughout.

## Prototype results (2026-12-23)

Script `dev/sumscore_ppc_proto.R`, 1000 draws, output in
`dev/results/sumscore_ppc_*` (rds and png).

| Fit | n | Score 0: observed | Score 0: predicted (95%) | Scores outside |
|---|---|---|---|---|
| PCM, NHANES PHQ-9 | 1000 | 216 | 174 (140-209) | 0, 1, 2, 10 |
| Hurdle PCM, same data | 1000 | 216 | 210 (178-241) | none of 28 |
| PCM, `phq9` | 600 | 8 | 1 (0-5) | 0, 9 |

- The PCM predicts too few persons at 0 and too many at 1 and 2. The hurdle
  PCM shows no departure, also for the count score.
- Predicted skewness for the PCM is 1.81 (1.62-2.01), observed 1.52. For the
  hurdle PCM 1.53 (1.34-1.73).
- Mean and SD matched in all three fits, as expected.
- Independent check: a PCM simulation written without `posterior_predict()`
  gave the same score probabilities (largest difference 0.001).
- Predictions for the observed persons still showed too few zeros for the PCM
  (180, 158-205), but no longer the difference in skewness. The first version
  of this plan said they would reproduce almost any distribution. That was
  too strong.
- `posterior_predict()` supports `hurdle_acat` with new persons, one draw per
  person across items, and the two person effects drawn jointly.
- With 28 scores, one or two outside a pointwise 95% interval is expected
  under a correct model, or fewer. Read the pattern, not single scores.

## Open questions

- Exported function or not (step 2).
- MFRM with unequal numbers of ratings, and incomplete responses. The
  prototype stops when persons answered different numbers of items.

## Related checks in Säilynoja et al. (2025), reread 2026-12-23

- **Discrete rootogram (Section 3.2, Fig. 19b)** is the plot to use for the
  sum score: predicted counts as points with pointwise intervals, observed
  counts as points, those outside highlighted, and the y axis on a square root
  scale with untransformed counts. The paper recommends rootograms for counts
  with few distinct values or sharp changes such as excess zeros. Tried on the
  NHANES fits: the tail is readable, which it is not with linear bars. Use
  shape as well as colour for the points outside.
  `bayesplot::ppc_rootogram(style = "discrete")` exists (bayesplot 1.16.0).
  Compare with it before keeping our own plot.
- **PAV-adjusted residuals against a covariate (Section 4.4, Fig. 24)**:
  CEP minus prediction for each event, plotted against a predictor. Not in
  easyRaschBayes. It cannot show DIF by a covariate that is not in the model:
  the residual depends only on the prediction, so the DIF averages out. Tried
  in `dev/covariate_residuals_proto.R`; plain residuals work, see
  `dev/covariate-residuals-plan.md` and `dev/dif-continuous-design.md`. The
  same limit applies to `ppc_ordbeta_pav_residuals()` in
  `analyses/ordbeta_ppc/ppc_ordbeta.R`.
- **Bar graphs of category frequencies (Sections 4.1, 5, 6)** are called
  useless as predictive checks for binary and ordinal data, because even
  simple models reproduce the frequencies. The same applies to a per-item
  category count check here, so none is planned. (`plot_bars()` describes the
  data and is not a predictive check.)
- **One-versus-others calibration (Section 5)** is for unordered categories.
  The cumulative events in `plot_calibration()` are what Section 6 recommends
  for ordinal data.
- **Distribution of predictions under the calibration curve**: Figs. 20c and
  26 draw it as quantile dots, the same idea as our new bars.
- The paper checks a marginal distribution of responses. Summing over a
  person's items and predicting new persons is our adaptation, not theirs.

## Rootogram: ours against bayesplot (2026-12-23)

`Rscript dev/sumscore_ppc_proto.R rootogram`, figures
`dev/results/sumscore_rootogram_{own,bayesplot,bayesplot_restyled}.png`.

- `bayesplot::ppc_rootogram_grouped(style = "discrete", prob = 0.95)` on the
  same predictions gives the same numbers: 56 of 56 scores matched, largest
  difference 0, same scores outside.
- Usable as is for a quick look. For the package its drawing falls short:
  points outside differ from those inside only by a small diamond instead of a
  square in the same colour, the y axis has ticks at 0 and 50 and up only, the
  legend and axes say y and y_rep, and the x axis ends at the highest score
  observed or predicted instead of the highest possible.
- Restyling from outside fixes the theme, labels and shapes, and could fix the
  axis breaks, but the colour of single points is fixed inside the function
  and the legend title did not follow.
- Recommendation: draw it ourselves (about 20 lines), and use bayesplot in a
  test as an independent check of the counts and intervals
  (`skip_if_not_installed("bayesplot")`; it is not in DESCRIPTION today, but
  brms imports it).
