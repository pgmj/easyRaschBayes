# easyRaschBayes (development version)

Requires `brms` 2.24.0 or later. The hurdle PCM (`hurdle_acat()`) now runs
with `brms` from CRAN, without the patched branch.

## Changes to results

- `dif_statistic()`: the default anchor is now the single item chosen with
  the Gini criterion (Strobl et al., 2021), instead of the mean of all items,
  which flagged items without DIF when several items had DIF in the same
  direction. `anchor = "mean"` anchors on the mean of all items, and is used
  automatically with fewer than three items. **DIF estimates, impact and flags
  change for all DIF types.**
- `dif_statistic()`: uniform and dichotomous DIF are now item x group effects
  with normal priors instead of item random slopes, which shrank DIF towards
  zero. A random item intercept, `(1 | item)`, is replaced by fixed item
  effects in the DIF model. **Results change for both.**
- `dif_statistic()` stops if the baseline model already contains `group_var`
  (uniform and dichotomous DIF).

## New features

### Many-facet Rasch models

- `infit_statistic()`, `item_restscore_statistic()` and `q3_statistic()`: new
  `facet_var` argument, for example `facet_var = rater`. Each item x rater
  combination is treated as an item. `infit_statistic()` can also pool over
  raters or items (`by`), and Q3 output gets a `pair_type` column. A warning
  flags rating designs that do not connect all raters and items.
- `plot_residual_pca()`: new `facet_var` argument. Each person x rater
  combination is treated as a person.
- New `facet_parameters()`: rater severity with observed and fair average
  ratings.
- New `interaction_statistic()`: rater x item bias, and differential severity
  between two groups of persons.
- New `plot_facet_map()`: persons, raters, items and the rating scale on one
  logit scale.
- New `facet_descriptives()`: tables of the rating design, the ratings of each
  rater and the agreement of rater pairs, from the raw data.
- New `plot_facet_design()`, `plot_facet_categories()` and
  `plot_facet_profile()`: persons shared by raters, category use by rater, and
  item profiles by rater, from the raw data.
- New `contr_sum_zero()`: sum-to-zero contrasts that give every level of a
  fixed factor the same prior variance.
- New vignette "Many-Facet Rasch Models with easyRaschBayes".

### Differential item functioning

- `dif_statistic()`: new `covariate_var` argument estimates DIF by a numeric
  variable such as age, as the difference in logits between two of its values
  (`covariate_values`).
- `dif_statistic()`: new `anchor_items` argument to choose the anchor, and new
  output `anchor_criterion` and `anchor_plot`. For `dif_type = "non-uniform"`,
  `spacing` compares the distances between thresholds across groups.
- New `dif_reanchor()` applies another anchor to a `dif_statistic()` result
  without refitting.
- `dif_statistic(refit = FALSE)` also returns `dif_data` and `dif_prior`, so
  the DIF model can be fitted with `brm()` directly.
- New `plot_residual_covariate()`: observed minus expected item scores
  smoothed over a numeric variable such as age.

### Model checks and information

- New `plot_calibration()` and `plot_calibration_hpcm()`: PAV-adjusted
  calibration plots (Säilynoja et al., 2025) by item, pooled or by rater, with
  leave-one-out predictions by default.
- New `plot_sumscore()`: observed sum scores against those predicted for new
  persons, also for the hurdle partial credit model.
- New `plot_information()`: test information, standard error of measurement or
  conditional reliability across the latent scale.

### Data plots

- `plot_bars()` and `plot_stackedbars()`: counts are easier to read.
  `viridis_option` and `viridis_end` in `plot_bars()` now set the bar colors,
  and `text_y` is deprecated.

### Speed

- The conditional methods of `infit_statistic()`, `item_restscore_statistic()`
  and `q3_statistic()` are faster and use less memory when persons answer only
  some items. Results for complete data are unchanged. With missing responses
  they differ only by simulation noise.
- `q3_post()` and `q3_statistic(method = "theta")` are faster with many item
  pairs.

## Bug fixes

- Models with fixed item effects and a covariate whose name starts with the
  item variable's name, such as `item_order` next to `item`: the covariate was
  read as an item effect. The functions stopped with an error, or returned
  **wrong item locations** for item labels with spaces or punctuation, and
  `posterior_to_prior()` wrote an item prior for the covariate.
- Models with fixed item effects and an intercept: treatment coding of the
  items was assumed. Other contrasts, such as `contr.sum()`, gave an error, or
  **wrong item locations** for item labels with spaces or punctuation. If the
  contrasts were set with `options(contrasts = ...)`, set the same option when
  running the functions.
- `person_parameters()` and `item_parameters()` used Rasch formulas for models
  with another link or ordinal family, or with a discrimination parameter
  (`disc`). `wle` and `wle_se` are now `NA`, and `score_table` and
  `item_information` are `NULL`, with a message.
- `person_parameters()` returned missing or **wrong WLEs** when persons had
  several responses to the same item, for example from several raters. `wle`
  and `wle_se` are now `NA` and `score_table` is `NULL`, with a message, and
  `plot_targeting(person_estimate = "wle")` stops. EAP estimates are unchanged.
- `plot_targeting()`: the category bands were wrong for `acat` and `bernoulli`
  models with another link than logit, and for the `cumulative`, `sratio` and
  `cratio` families. The bands now use the model's link. For these families,
  and for links without band formulas, only `panel = "thresholds"` is
  available.
- `plot_targeting(person_estimate = "wle")` and `plot_icc()` now stop for
  models whose link they do not support.
- `plot_targeting()` and `plot_targeting_hpcm()`: the panels had different x
  axes, so the same location was at different horizontal positions.
- `item_restscore_statistic()` failed when a person with a total score of 0
  had a pattern of missing responses that no other person had.

# easyRaschBayes 0.4.0

CRAN release: 2026-11-10

## Breaking changes

- `item_restscore_statistic()`, `infit_statistic()` and `q3_statistic()` now
  condition on each person's total score, both for the expected values and
  for the replicated data. They accept only Rasch-family models (`bernoulli`
  or `acat`, logit link, no `disc`). `method = "theta"` in
  `infit_statistic()` and `q3_statistic()` gives the 0.3.0 results.
  **Results change.**
  - `item_restscore_statistic()` adds Kreiner's expected gamma
    (`gamma_exp`), a mid-p `ppp` and a max-T adjusted `p_adj`. `gamma_diff`
    is now observed minus expected, and `gamma_obs_q*` is replaced by
    `gamma_rep_q*`.
  - Conditional infit matches `iarm::out_infit()` for the same item
    parameters.
  - `q3_post()` adds `q3_p_adj`, adjusted over item pairs, and its reference
    line is the mean replicated Q3.
- `infit_post()` `infit_ppp` and `q3_post()` `q3_ppp` compared each draw's
  observed value with the mean of the replicated values, not with the same
  draw's replicated value. `infit_ppp` is now also P(observed > replicated)
  with mid-p ties, so values near 1 indicate underfit, as for `q3_ppp`.
  **Results change.**
- `plot_targeting()` and `plot_targeting_hpcm()` follow
  `easyRasch2::RMtargeting()`. The bottom panel shows response-category
  bands, with categories that are never most likely and disordered
  thresholds marked in red and labelled with their posterior probabilities.
  `panel = "thresholds"` gives a dot-and-whisker plot. New arguments
  `panel`, `xlim`, `category_labels`, `viridis_*`, `row_gap` and
  `output = "list"`, plus `person_estimate` in `plot_targeting()`. The
  defaults for `bins` and the x-axis change, and `sort_items = "location"`
  puts the easiest item at the top. 'scales' is added to Imports.

## New features

- New datasets `phq9` (600 NHANES respondents, nine items with four
  categories, as in easyRasch2) and `phq9_nhanes` (1000 NHANES respondents,
  including zero responses, for the hurdle partial credit model).
- `plot_icc()` gains `method` and `score_breaks` for forming class
  intervals, as in `easyRasch2::RMitemICCPlot()`, and a caption stating the
  grouping. `n_intervals` is renamed `class_intervals` in `plot_icc()` and
  `plot_icc_hpcm()`, and the old name is deprecated.
- `plot_icc()` with `dif_var` separates groups by shape and line type as
  well as colour. `plot_ipf()` adds line types, and `plot_tile()` and
  `plot_stackedbars()` use `theme_bw()`.
- `plot_icc()`, `plot_icc_hpcm()` and `plot_residual_pca()` report how many
  persons with missing responses they leave out.
- `item_restscore_post()` and `infit_post()` accept any item column name.
- `item_parameters()` `n_eff` is now `posterior::ess_bulk()`. 'posterior' is
  added to Imports.

## Bug fixes

- `dif_statistic()` for polytomous models loaded differences in group means
  onto the items as DIF. Impact is now estimated separately (new `impact`
  element), and all DIF types share one sign: positive means easier for the
  focal group. **Results change for polytomous models.**
- Rating scale models gave every item the same thresholds.
  **Results change for rating scale models.** `0 + item` models no longer
  fail in `plot_residual_pca()` and `plot_targeting()`.
- `person_parameters()` and `person_parameters_hpcm()` now compute the WLE
  of persons with missing responses from the items they answered, with a
  new `n_items` column.
- `person_parameters()` and `plot_icc()` counted sum scores from the lowest
  observed category instead of category 1.
- `q3_statistic()`, `q3_statistic_hpcm()`, `plot_residual_pca()` and
  `item_restscore_statistic()` stop if a person and item combination occurs
  more than once. Previously only the last response was kept.
- `plot_icc_hpcm()` placed class intervals in the severity panel at their
  mean EAP, which made observed points look misfitting, and shifted
  responses down when there were no zeros. **Plots change.**
- `plot_ipf()` and `plot_icc()` use the model's link for cumulative, sratio
  and cratio models, and stop for non-logit `acat` models and models that
  estimate `disc`.
- `plot_residual_pca()` aligns eigenvector signs across draws by the dot
  product with the mean direction.
- `plot_icc()` partial gamma used the wrong column for numeric item labels.
- `posterior_epred_hurdle_acat()` failed when items had different numbers
  of categories.
- `infit_statistic_hpcm()` and `q3_statistic_hpcm()` failed with
  ordered-factor responses or a single draw, and with item labels that brms
  renames.

## Documentation

- `infit_statistic()` and `infit_post()` state that the infit ppp is
  conservative, also with the conditional method, and suggest
  `item_restscore_statistic()` as well.
- Corrected `RMUreliability()` return value, `plot_residual_pca()` `style`
  default and centring, and `plot_icc()` partial gamma sign. Added caveats
  to `posterior_to_prior()` and `plot_icc_hpcm()`. `infit_statistic_hpcm()`
  is no longer described as conditional infit.

# easyRaschBayes 0.3.0

- New custom brms family `hurdle_acat` for hurdle partial credit models (H-PCM).
  This is written by [Kristoffer Magnusson](https://rpsychologist.com/)
- Several adapted (experimental) functions for H-PCM, all using the `*_hpcm` suffix.
  - `infit_statistic_hpcm()`
  - `q3_statistic_hpcm()`
  - `item_parameters_hpcm()`
  - `person_parameters_hpcm()`
  - `RMUreliability_hpcm()`
  - `plot_icc_hpcm()`
  - `plot_targeting_hpcm()`
- Bug fix - changed post processing functions to use `median_hdci()` 
  instead of `median_hdi()` to avoid issues with multimodal posteriors.
- Bug fix - corrected the WLE person estimates in `person_parameters()` and 
  `person_parameters_hpcm()`. The polytomous Warm bias correction had the wrong 
  sign, biasing estimates outward; WLE now matches `catR`/`TAM`. Extreme (minimum 
  and maximum) scores now receive proper finite WLE estimates instead of being 
  clamped to the `theta_range` bounds.

# easyRaschBayes 0.2.0.1

- Fix for `plot_icc()` theta values.

# easyRaschBayes 0.2.0

- Updates:
  - `infit_statistic()` is now faster and defaults to not output outfit statistics, 
since these are of dubious value (see [Müller 2020](https://doi.org/10.1186/s40488-020-00108-7) 
and [Johansson, 2025](https://pgmj.github.io/rasch_itemfit/)).
  - `item_restscore_statistic()` is now faster and has output similar to `infit_post()`.
  - `q3_statistic()` is now faster and has output similar to `infit_post()`.
  - `plot_residual_pca()` is now faster.

- Three post-processing helper functions that output a list with result table(s) and a plot:
  - `infit_post()` for the output of `infit_statistic()`
  - `item_restscore_post()` for the output of `item_restscore_statistic()`
  - `q3_post()` for the output of `q3_statistic()`

- Other new functions:
  - `plot_icc()` can both produce a basic conditional Item Characteristic Curves plot 
  and optionally a DIF ICC plot, the latter also reporting a partial gamma DIF 
  magnitude coefficient. This is inspired by `iarm::ICCplot()`
  - `item_parameters()` to retrieve item threshold locations
  - `person_parameters()` to retrieve person locations (latent scores) using EAP and WLE, 
  and also a transformation table from ordinal sum score to EAP/WLE.
  - `posterior_to_prior()` that extracts priors from a `brmsfit` model 
  that may be useful in model fit assessment. An article will be added later, 
  exploring this further.
  - `plot_tile()`, `plot_bars()`, and `plot_stackedbars()` uses wide format item data to create plots to review
  response patterns.

# easyRaschBayes 0.1.0

- Initial release.
