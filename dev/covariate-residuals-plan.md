# Residuals against a continuous covariate: prototype notes (2026-12-23)

Script `dev/covariate_residuals_proto.R`, output
`dev/results/covariate_residuals_{sim,phq9}.{png,rds}`. Version B is in the package as
`plot_residual_covariate()` (`R/residual_covariate_plot.R`), see the last section.

## Idea

Show for each item whether responses depart from the Rasch model along a
continuous covariate such as age, without cutting it into groups. A trend for
one item that the others do not share suggests DIF.

## The paper's version does not work for this

Säilynoja et al. (2025, Section 4.4) plot CEP - p against a predictor. The CEP
from PAV is a function of the prediction p only. A Rasch model has no
covariate, so persons with the same prediction but different ages get the same
residual, and DIF by age is averaged away. The method suits models that
include the covariate. The same limit applies to `ppc_ordbeta_pav_residuals()`
when the covariate is not in the model.

What works is the observed score minus the LOO expected score, smoothed over
the covariate (local linear, nearest 60% of persons), with a pointwise 95%
band from responses simulated from the LOO probabilities.

## One simulated dataset

600 persons, 9 items, PHQ-9-like thresholds, latent mean +0.4 logits per SD of
age (no DIF), and DIF in q5 only (0.6 logits per SD of age). One fit of the
ordinary PCM. Change in the smoothed residual from the youngest to the oldest
(2nd to 98th percentile), in score points:

| Version | q5 (DIF) | Largest among the other eight |
|---|---|---|
| A. PAV (paper) | 0.06 | 0.09 |
| B. Observed minus expected | 0.99 | 0.12 |
| C. As B, minus the person's mean residual | 0.87 | 0.24 |

- A misses the DIF. B shows it, and the other items stay near 0 although the
  latent mean rises with age.
- C was meant to remove a trend shared by all items. It was not needed here
  and moved part of q5's DIF to the other items. Prefer B.

## phq9 and age

Largest departures with B: q6 and q4 (-0.27 and -0.25 from youngest to
oldest), q9 outside the band over 43% of the age range and q6 over 25%. A
per-item score test found no item after Holm adjustment
(`dev/dif-continuous-design.md`). The band is pointwise and nine items are shown, so this is a
reason to look closer and not a finding.

## Not known yet

- How often the band is crossed without DIF, and power at smaller DIF. One
  dataset says nothing about error rates. Needs a simulation (ask first).
- DIF in several items in the same direction: it would be absorbed by the
  person locations, as in any DIF method without an anchor.
- How strongly the span and the ends of the age range affect the picture.
- Whether to follow up with a model: a continuous covariate in
  `dif_statistic()` (item x age), which gives an effect in logits. This may be
  the more useful feature, with the plot as its companion.

## Implemented: `plot_residual_covariate()` (2026-12-23)

Works for the dichotomous, partial credit, rating scale and hurdle models, on
the model without DIF and on the `dif_model` of `dif_statistic()`. Covariate
values are matched by person from `data`, since brms drops the covariate from
the model data. Up to 1000 draws by default (6 to 8 s for 600 persons x 9
items).

Checks (`dev/residual_covariate_checks.R`, one dataset each, figures
`dev/results/residual_covariate_*.png`):

| Model and data | Largest residual in q5 | Share of q5 outside | Other items outside |
|---|---|---|---|
| No DIF in model, linear DIF in q5 | 0.56 | 80% | 0 to 12% |
| Linear DIF model, linear DIF in q5 | 0.03 | 0% | 0% |
| Linear DIF model, DIF that rises and falls | 0.51 | 85% | 0% |

In the last case the DIF estimate is -0.24 (-0.64, 0.17), 90% inside the ROPE:
the linear model alone would miss it. This is why the plot of the DIF model
belongs with the estimate. Error rates are still not studied.
