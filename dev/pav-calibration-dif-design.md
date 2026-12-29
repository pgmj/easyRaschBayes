# Calibration plot by group: a visual DIF diagnostic (design)

Written 2026-12-26 on MJ's request. Design only: nothing is built and no
simulation has been run. Probably not for 0.5.0 (MJ, 2026-12-26).

## Aim

Give `plot_calibration()` a grouping argument that draws one PAV curve per
group for each item and event, with a band per curve, as a visual check for
DIF without a test. It should follow the easyRasch2 design of
`RMitemCatFitPlot(type = "calibration", dif_var = )` where possible.

easyRasch2 sources: `R/item_cat_fit_dif.R` (bands and plot),
`R/item_cat_fit_plot.R` (help text, section "Groups (`dif_var`)"),
validation in `dev/catfit_dif/PLAN.md` ("Validating the permutation bands").

## The easyRasch2 design

- The item parameters are estimated once, from all respondents, and every
  group's curves are drawn against the same predictions.
- The band is a simultaneous band for each curve (item x event x group). The
  group labels are permuted within total scores, which keeps each group's
  count at every score. Each point is standardised by its permutation mean
  and SD. The band is the permutation mean +- c SD, with c the 1 - alpha
  quantile of the curve's largest |z| over the permutations. A curve crosses
  its band when its simultaneous permutation p is at most alpha.
- The band is centred on the pooled data, not on the model. An item that
  misfits for everyone moves all groups' bands together, so curves that
  separate point to DIF.
- Bands are not corrected across curves. The caption says so.
- Respondents with missing responses are left out (complete cases).
- Validation (easyRasch2, Rasch model without DIF, 54 cells, 1000 datasets,
  B = 999): simultaneous rate per curve .034 to .049 at alpha .05, with no
  effect of impact. A pointwise band was rejected because 9% to 37% of
  DIF-free curves had a point outside it.

## Why the null still holds

Under the Rasch model, a person's response vector is independent of the
group given the total score, whatever the groups' ability distributions
(Holland & Thayer, 1988; Kreiner & Christensen, 2011). This is a property of
the model, not of the estimator. If each person keeps their responses and
their predicted probabilities, and only the group labels move, the labels
are exchangeable within total scores under the null. So the permutation band
is valid for a Bayesian fit too, under the conditions below.

The band is conditional on the data and is not posterior-predictive. That
does not matter for the null of no DIF, but the help text should say so.

## Conditions

1. **No group term in the model.** Neither DIF parameters nor the group in
   the person part (for example `y ~ ... + group + (1 | id)`). If a
   prediction depends on the person's group, permuting the labels without
   recomputing it is not valid. Check that the grouping variable does not
   occur in the model formula, and stop if it does.
2. **The total score must be sufficient.** `.check_sufficient_score_brmsfit()`
   (`R/conditional_score.R`) already checks this for the conditional infit:
   `bernoulli()` or `acat` with the logit link, no `disc` term, and a single
   person intercept `(1 | id)`. Reuse it. This settles the open point of
   whether an `acat` model with discriminations could slip through.
3. **Hurdle PCM: probably not.** As far as I can work out, the total score
   is not sufficient in a hurdle PCM: P(k) / P(0) contains the truncated PCM
   denominator, which is not exponential in theta, so the model is not an
   exponential family with the score as the statistic. Then the permutation
   null fails. This is my own derivation, not checked against the
   `hurdle_acat()` parameterisation. Until it is checked,
   `plot_calibration_hpcm()` gets no grouping option.
4. **Facets.** With raters, the total score is sufficient only among persons
   rated on the same items by the same raters. The permutation would then be
   within total score and rating design, and these strata can be very small.
   Leave `by = "facet"` and models with `facet_var` out at first.
5. **Missing responses.** Complete cases, as in easyRasch2, with
   `n = X of Y respondents (complete cases)` in the caption (the easyRasch2
   caption convention). Strata by total score and
   pattern of answered items would be the alternative, but gives small strata.

## Choice of predictions (to decide)

**(a) Posterior predictions, as `plot_calibration()` uses now:** posterior
means, LOO by default. In-sample with complete data under the Rasch model,
the prediction is a function of the total score, so a group's points are the
same in every permutation, as in easyRasch2. With LOO the prediction also
depends on the person's own response, so a group's points move between
permutations. The null still holds, but every permutation needs a full PAV
per group, and the easyRasch2 validation covers this case less directly.

**(b) Probabilities given the total score, from the posterior item
parameters:** the posterior mean of P(event | total score), as
`R/conditional_score.R` computes for the conditional infit. This is the
easyRasch2 prediction with posterior draws in place of the CML estimates. No
person location is estimated, so the overfitting of in-sample person
estimates that made LOO the default does not arise. Points are fixed under
permutation, and the easyRasch2 validation applies most directly.

Leaning towards (b), because it is the easyRasch2 design. The cost is that
the grouped plot uses another prediction than the ungrouped one, which the
help text and the x-axis label must state. Decide before building.

## Interface (proposal)

- `plot_calibration(..., dif_var = NULL, dif_data = NULL)`, the names
  `plot_icc()` already uses. `dif_data` is needed because brms drops
  variables that are not in the formula, which under condition 1 is always
  the case. Same rows and row order as the model data.
- Up to four groups, as in easyRasch2 (`.catdif_styles()`: Okabe-Ito
  colours, line types and shapes). Bands with `alpha = 0.2`. Points outside
  their band marked with a black ring.
- `by = "item"` and `by = "pooled"`. The permutation is over persons, so it
  is valid for curves pooled over items too.
- The histogram strip below 0: one strip per group would take up too much
  room. Options are to drop it with `dif_var`, or to draw it for all
  respondents. Decide with the drawing.
- Diagonal above the bands, from 0 to 1, as in the ungrouped plot since
  2026-12-26.
- Output `"data"`: add `group`, `lower`, `upper`, `outside`, `B` used.

## Checks before release

1. **Code checks (container).** Group counts per score unchanged by each
   permutation. A grouping constant within scores gives a zero-width band.
   Same seed, same band. Under (b), points identical across permutations.
2. **Calibration under the null (ask MJ before running).** A small version
   of easyRasch2 study B with brms fits: Rasch and PCM, impact 0 and 1,
   two groups (equal and 80:20), n 250 and 1000, k 5. Report the
   simultaneous rate per curve at alpha .05 and .10. If (a) is chosen, run
   both in-sample and LOO. Container smoke only, full run as a host script
   with `--cores`.
3. **Power is not part of the release check.** easyRasch2 paused its
   studies C to E (Rasch model false, unbalanced DIF, known patterns). The
   same caveats go into the help text in words, as in easyRasch2.

## Open questions for MJ

- Prediction (a) or (b).
- Whether to drop the histogram strip with `dif_var`.
- Whether the hurdle PCM gets a grouped version later, and if so with which
  null.
