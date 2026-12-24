# Alternative link functions (cloglog, cauchit): notes (2026-12-24)

Started from three papers by Shim and colleagues, in
`code/shared/articles/mixture_irt/`. Status: the package does not support other
links as measurement models. Functions that gave wrong results for them have
been corrected. Any use would be as a sensitivity analysis.

## The papers

- Shim et al. (2023, Behav Res Methods 55, 200-219): cloglog with one item
  parameter, as an alternative to the 3PL for guessing.
- Shim et al. (2025, Behav Res Methods 57, 176): cauchit with one item
  parameter, as an alternative to the 4PL for guessing and slipping.
- Shim & Bonifay (2026, Br J Math Stat Psychol): Aranda-Ordaz link (includes
  logit, cloglog as a limit) compared with the logistic positive exponent and
  residual heteroscedasticity models.
- The negative log-log paper (Shim et al., 2024) is not in the folder and has
  not been read.

Reservations:

- Only the logit link makes the sum score sufficient. Rankings can contradict
  it: in the 2023 Table 1, pattern 10000 has EAP -1.47 and 01100 has -1.87. In
  the 2025 Table 1, 10011 has -0.10 and 01100 has 0.09. All four reproduced.
- The information and SE comparisons between links are not on a common scale.
- Cloglog has no lower asymptote, so it does not model guessing among the
  lowest scorers.
- Link and trait distribution are hard to separate, since all fits assume a
  normal trait.
- Cloglog is not symmetric: reverse-scored items give a different model.
- Best evidence: TIMSS 2003, where cloglog fits multiple-choice items better and
  logit fits constructed-response items better.

## brms

`bernoulli()` and `acat()` accept cloglog and cauchit. Negative log-log is
cloglog on reversed scores. Aranda-Ordaz ran as a non-linear formula with one
asymmetry parameter for all items. Item-specific asymmetry would need
informative priors.

Test fits: one simulated dataset per response type, generated with cloglog, 200
persons, 6 items (2 or 3 categories), 2 chains of 1000 iterations, stanli. No
divergences, largest Rhat 1.025. They show that the code runs, not how well the
methods perform. `loo()` gave many high Pareto k values, so comparing links
needs K-fold or a marginal likelihood. Scripts and fits were temporary and are
not saved.

## What works with cloglog and cauchit, EAP scoring

| Status | Functions |
|---|---|
| Work | `person_parameters()` (EAP, draws), `item_parameters()` (no information), `RMUreliability()`, `plot_calibration()`, `plot_sumscore()`, `plot_residual_pca()`, `plot_residual_covariate()`, `fit_statistic_rm()`, `fit_statistic_pcm()`, `posterior_to_prior()`, `plot_targeting()` |
| Work with `method = "theta"` | `infit_statistic()`, `q3_statistic()` (less well calibrated than the conditional method) |
| Need care | `dif_statistic()`: the refit keeps the link, but the ROPE of 0.5 and the priors were chosen for logits |
| Stop, could be extended | `plot_ipf()`, `plot_icc()`, `facet_parameters()` |
| Stop, should | `item_restscore_statistic()`, conditional infit and Q3, `interaction_statistic()` |

EAPs, SEs and item locations are in different units for each link and cannot be
compared directly.

## Changes made (uncommitted 2026-12-24)

Decided by the user in three steps: link check in three functions, the same for
the other ordinal families, then the score table and the category bands.

- `.non_rasch_reason()` in `R/input_checks.R` identifies models other than
  `bernoulli` and `acat` with the logit link. Custom families are not checked.
- `person_parameters()`: `wle` and `wle_se` are `NA` and `score_table` is
  `NULL`, with a message. Before, WLEs used logit formulas. In the cloglog test
  fit the mid-scale SE was about 0.92, against 0.65 from the cloglog information.
- `item_parameters()`: `item_information` is `NULL`, with a message.
- `plot_icc()`: stops for dichotomous models with another link.
- `plot_targeting()`: `person_estimate = "wle"` stops. Category bands are
  computed for the model's link (`.modal_boundaries_link()` in
  `R/targeting_helpers.R`). With cloglog, adjacent categories are equally likely
  log(log(2)) = -0.37 units from the threshold. The hull algorithm is kept for
  the logit, so those plots are unchanged. The axis label names the link, and
  the caption explains the offset. `softit` and probit are covered too, and any
  other link stops.
- Tests: `test-link-check.R` (mocked draws, no sampling) and
  `test-targeting.R` (boundaries against category probabilities on a grid).

After the code review 2026-12-24 (`dev/code-review/code-review-2026-12-24.md`):

- `plot_targeting()` stops for `panel = "categories"` with `cumulative`,
  `sratio` and `cratio` (decided by the user), and for links without a boundary
  formula. `panel = "thresholds"` works for all of them, with the link in the
  axis label and `categories = NULL` in the list output. Bands from each
  family's own probabilities can be added later if needed.
- `.non_rasch_reason()` also covers models with a `disc` parameter.

## Open

- `plot_ipf()` for other `acat` links: only needs the category probabilities.
- `plot_icc()`: places persons by sum score, so probably leave it.
  `plot_calibration()` covers much of the same ground.
- The checks have not been run on a real `cumulative`, `sratio` or `cratio` fit.
- R CMD check was OK 2026-12-24, but without tests, examples, vignettes and the
  PDF manual. A full check remains.
