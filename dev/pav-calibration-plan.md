# PAV-adjusted calibration checks for ordinal Rasch models (plan)

Status: plan only, 2026-11-05. Nothing implemented or run.
Revised 2026-11-27, see "Revised design" below. The original design further
down is kept as history.

## Revised design (2026-11-27)

User decisions 2026-11-27:

- An easyRaschBayes function first. The bayesplot PR/issue is later and
  optional.
- Only the families the package already supports: `bernoulli`, `acat`
  (PCM, RSM, `thres(gr = )`) and `hurdle_acat`. No `cumulative`, `sratio`,
  `cratio`.

Checked in the code 2026-11-27:

- `posterior_epred()` gives S x N for `bernoulli` and S x N x K for `acat`
  and `hurdle_acat` (hurdle slot 1 = P(Y = 0), `posterior_epred_hurdle_acat`).
  Items with fewer categories have trailing zero slots in both. One event
  builder covers all three: P(y >= k) = reverse cumulative sum over slots
  k+1..K. For the hurdle model the first event, P(y >= 1), is the hurdle
  part itself.
- Draw selection: reuse `.select_draw_ids()` (conditional_score.R:490).
- MFRM: `.facet_setup()` / `.resolve_facet()` as in `infit_statistic()`,
  which has `facet_var = NULL, by = c("cell", "item", "facet")`.
- Plot output convention: `ggplot` objects (plot_icc), `output =
  c("patchwork", "list")` (plot_targeting). Results go in columns, never in
  attributes (house rule).
- Hurdle variants of other functions are separate `_hpcm` functions
  (`plot_icc_hpcm`, `plot_targeting_hpcm`, `q3_statistic_hpcm`).
- Sister function in easyRasch2: `RMitemCatFitPlot(type = "pav")`, CML
  conditional forecasts, grey85 band, #1c5cab step curve, grey40 diagonal,
  "Conditional event probability" on y. Match the look where it fits.

Core (from `analyses/ordbeta_ppc/ppc_ordbeta.R`, `pav_calibration_core()`):
PAV once on y ordered by the posterior mean (or PSIS-weighted LOO) event
probability, band from PAV of replicated events in the same ordering,
`band = "joint"` (one posterior draw per replicate) or `"independent"`
(events drawn from p_bar). LOO forces `"independent"`. Not bayesplot's
`prep` route (rank-wise average of per-draw PAV curves, artefact found in
the ordbeta null simulation).

User decisions 2026-11-27 (answers to four questions):

1. Hurdle: separate `plot_calibration_hpcm()`, a thin wrapper over the
   shared core, as the other `_hpcm` functions.
2. Panels: by item by default (item x event grid). `by = c("item",
   "pooled", "facet")`, `"facet"` only with `facet_var`.
3. Output: `output = c("ggplot", "data")`. The data are a tibble, nothing in
   attributes.
4. LOO: implement both, `loo = FALSE` for now. The default is decided after
   a small null check on a correctly specified PCM (ask before running).

### Proposed signature

```r
plot_calibration(model, item_var = item, person_var = id,
                 facet_var = NULL, by = c("item", "pooled", "facet"),
                 items = NULL, loo = FALSE, psis_object = NULL,
                 band = c("joint", "independent"), prob = 0.95,
                 B = 1000, ndraws_use = NULL, ncol = NULL,
                 output = c("ggplot", "data"))
plot_calibration_hpcm(<same arguments without facet_var>)
```

- `by = "facet"` with `facet_var`: facet level x event panels (rater
  calibration). `by = "item"` with `facet_var` pools over raters within item.
- `items` subsets panels as in `plot_icc()`. For long scales the user pages
  with it, so no built-in paging.
- Events labelled "P(y >= k)" with the category labels the model data use.
  Items with fewer categories get fewer events, empty events are dropped.
- `band = "joint"` silently becomes `"independent"` with `loo = TRUE`, and
  the caption says which band was used.
- LOO: `loo` in Suggests, `requireNamespace()`. `psis_object` accepted
  (for example from `loo::loo(model, save_psis = TRUE)$psis_object`). The
  hurdle LOO needs `log_lik_hurdle_acat`, which is exported. Message when
  any Pareto k > 0.7, with the count.
- Data columns: `item` (and `facet` when used), `event`, `.row`, `p`,
  `cep`, `lower`, `upper`, `outside`, `pareto_k` (NA in-sample).
- Plot: theme_bw(), grey85 band, #1c5cab step curve, grey40 dashed
  diagonal, rug of p, x "Predicted probability" (or "LOO predicted
  probability"), y "Conditional event probability (PAV)". Caption via
  `.erb_caption()`: band type, prob, B, and a note that the band is a guide,
  not a test.
- Memory: events built one at a time from the epred array. Help text points
  to `ndraws_use` for large N.

### Order of work

1. Core helpers in new file `R/calibration_plot.R`: event builder, PAV core,
   PSIS weights. Unit tests of the core on simulated probabilities (no
   brms), including agreement with `stats::isoreg()` and the band behaviour.
2. `plot_calibration()` for `bernoulli` and `acat`, with tests on small
   cached fits (alignment when brms dropped NA responses, unequal category
   counts, `items`, `by`).
3. `facet_var` / `by = "facet"`.
4. `plot_calibration_hpcm()`.
5. Small null check (container smoke, host full run), then the LOO default.
6. Docs: help, NEWS, `_pkgdown.yml`, vignette model-checking section, a
   rasch_book chapter or section with the null check.

### Progress log

- 2026-11-27, step 1 DONE (uncommitted). `R/calibration_plot.R` with
  internal helpers only: `.calib_event_prob()` (P(y >= k), S x n, one event
  at a time, optional `rows`), `.calib_row_ncat()` (categories per row from
  the trailing zero slots of draw 1), `.calib_pav_sorted()` +
  `.calib_tie_id()`, `.calib_pav()` (CEP + band, `joint`/`independent`,
  weights force `independent`), `.calib_loo_weights()` (PSIS on -log_lik
  with r_eff = 1 when not given, or a user `psis` object with a dimension
  check). Tests in `tests/testthat/test-calibration.R`, 37 pass.
  - Ties: each y is replaced by its tie-group mean before
    `stats::isoreg()`. This equals the weighted PAV of the tie-pooled data
    (the isotonic least-squares fit is constant over equal consecutive
    values) and is checked against a copy of easyRasch2's stack `.pav()`.
    Posterior means rarely tie, but this keeps the two packages consistent.
  - The joint band samples one draw index per replicate up front.
  - Speed: one event, N = 2000, S = 1000, B = 1000 takes 0.25 s in the
    container. Memory is the B x N replicate matrix (16 MB at N = 2000,
    160 MB for `by = "pooled"` at N = 20,000).
  - `loo` is not yet in Suggests (step 2, DESCRIPTION).
- 2026-11-27, step 2 DONE (uncommitted). Exported `plot_calibration()`
  in `R/calibration_plot.R`, `loo` added to Suggests, NAMESPACE and
  `man/plot_calibration.Rd` from roxygen (the package Rd also picked up
  the MFRM DESCRIPTION text, which had not been re-roxygenised).
  - Split: the exported function extracts epred, slots, items and LOO
    weights. `.calib_panels()` is a pure function of those and is what the
    tests cover (52 tests, no brms fits, as in the rest of the test suite).
    `.calib_plot()` draws.
  - Response slots: brms requires acat responses to be positive integers or
    ordered factors (checked, brms 2.23.0), and the value is the slot.
    Bernoulli slot = y + 1. Event labels use the data values:
    "response ≥ 2", ..., and "response = 1" for bernoulli.
  - `facet_var` / `by = "facet"` stop with "not implemented yet" (step 3).
  - LOO: r_eff from `loo::relative_eff()` with chain ids when all draws are
    used, otherwise 1. Its "ESS has been capped" warnings (one per response
    on short chains) are suppressed. Message with the count of Pareto k
    above min(1 - 1/log10(S), 0.7) among the selected items.
  - Plot: dichotomous items and `by = "pooled"` use `facet_wrap()` (`ncol`),
    otherwise an item x event `facet_grid()`. No `coord_equal()`, as in
    easyRasch2. Dotted diagonal, grey85 band, #1c5cab step, rug of
    predictions, caption via `.erb_caption()`.
  - Smoke run in the container (scratchpad, not kept): phq9 rows 1-300,
    PCM with 40 NA responses dropped by brms (2,660 rows) and dichotomised
    RM, 2 chains x 600 iterations. By item, pooled, LOO, user
    `psis_object`, the draw-mismatch error and an unknown item all
    behaved. PCM by item with B = 300 took 3.9 s. Plots checked by eye.
  - `check_man()`: only the missing link to `plot_calibration_hpcm()`,
    which step 4 adds.
  - `_pkgdown.yml` and NEWS not yet updated (step 6). The pkgdown
    reference index will complain about the new export until then.

## Why

Säilynoja, Johnson, Martin & Vehtari (2025, arXiv 2503.01509, Section 6 and
Discussion) recommend PAV-adjusted calibration plots of the cumulative event
probabilities for ordinal models, one plot per event (M - 1 plots). Bar plots
of category frequencies are uninformative for ordinal models, since nearly any
model reproduces the marginal frequencies. For flexible models and small data
they recommend leave-one-out predictive distributions.

## What bayesplot has (checked in github-repos-cloned/bayesplot, commit 3b03f62a, 2026-10-12, 1.16.0.9000)

- `R/ppc-calibration.R`: `ppc_calibration()`, `_grouped()`, `_overlay()`,
  `ppc_loo_calibration()`, `ppc_loo_calibration_grouped()`,
  `ppc_calibration_data()`. All abort unless y is 0/1. NEWS: "for models with
  binary outcomes". No branch or commit on ordinal/categorical/cumulative
  calibration.
- Ordinal use is possible by hand only: binarise each cumulative event and loop.
- The `yrep` route (`.calibration_interval_data_from_yrep`) is the paper
  version: p = colMeans(yrep), PAV once on y ranked by p, band from PAV of each
  yrep draw in the same ranking. The `prep` route averages per-draw PAV curves
  rank by rank, which is the artefact found in the ordbeta null simulation
  (analyses/ordbeta_ppc). LOO resamples each observation's draws with PSIS
  weights and then runs the same steps.

## Starting point

`pav_calibration_core()` in `analyses/ordbeta_ppc/ppc_ordbeta.R`: takes an
S x N matrix of per-draw event probabilities, optional LOO weights, and
`band = "joint"` (one posterior draw per replicate, Säilynoja) or
`"independent"` (events drawn from p_bar, Dimitriadis et al. 2021). Only event
construction needs to change.

## Design

1. **Models.** `bernoulli` (1 event); `acat`, `cumulative`, `sratio`,
   `cratio` (K - 1 events from the S x N x K `posterior_epred` array);
   `hurdle_acat` (`posterior_epred_hurdle_acat` returns S x N x K). Unordered
   `categorical` (one-versus-others) out of scope.
2. **Events.** P(y >= k), k = 2..K ("at least category k"), the complement of
   the paper's P(y <= k). Same information, reads in the direction of
   thresholds and ICCs. Per-draw event probabilities by reverse cumulative sum
   over the category axis.
3. **Grouping.** Default: one panel per event pooled over items (Säilynoja
   Fig. 29). `by_item = TRUE`: item x event panels, a model-based item
   calibration check. Needs a cap or paging for long scales. Items with fewer
   categories get fewer events. Skip empty events.
4. **In-sample vs LOO.** In-sample default `band = "joint"`. LOO: PSIS weights
   from log_lik, force `band = "independent"` (each observation has its own LOO
   posterior, no joint draw to simulate from), as in the ordbeta prototype.
   Accept a user `psis_object` (moment matching, reloo). Return Pareto k with
   the data and message on high values. High k is likely with few items per
   person. `log_lik_hurdle_acat` is exported, so LOO works for hurdle models.
5. **Bands.** Ordbeta null results: bands are conservative in-sample and LOO.
   Only fresh y gave near-nominal exceedance. In-sample curves bend outward at
   the extremes under a correct model, LOO removes most of this. Document: read
   the curve shape, the band is a guide, the share outside is descriptive and
   not a test.
6. **API.** `plot_calibration(model, item_var = item, person_var = id,
   loo = FALSE, psis_object = NULL, band = c("joint", "independent"),
   by_item = FALSE, prob = 0.95, B = 1000, ndraws_use = NULL)`, argument style
   as in `infit_statistic()`/`plot_targeting()`. Data access: companion
   `calibration_data()` or a `return_data` argument (check what the other
   `plot_*` functions do first). theme_bw(), readable facet strips, colour +
   line type for curve/band/diagonal. Optional quantile dots for the
   distribution of predictions.
7. **Memory.** The epred array is S x N x K (N = 10,000, S = 4,000, K = 5 is
   about 1.6 GB). Use `ndraws_use`, build events one at a time without
   copying the array. PAV via `stats::isoreg` (or `monotone::monotone` if
   installed, as bayesplot does).
8. **Dependencies.** `loo` (psis, weights) in Imports, or Suggests with
   `requireNamespace()`. Already a brms dependency. bayesplot not needed.
9. **Tests.** Small simulated PCM (fit once, cache): output shape, events per
   item, unequal category counts, `bernoulli` one event, `hurdle_acat` event
   construction, LOO path with supplied `psis_object`, alignment when brms
   dropped NA responses.
10. **Validation (ask before running).** Reuse the ordbeta null design for a
    correctly specified PCM: band exceedance in-sample, LOO, fresh y. One
    misfit condition (an item with lower discrimination). Check whether the
    in-sample tail bend and the LOO correction replicate.
11. **Docs.** NEWS, `_pkgdown.yml` reference section, vignette model-checking
    section.

## Upstream option

A bayesplot issue proposing an ordinal wrapper over the binary core. The
`yrep` route has no independent band for LOO, so an easyRaschBayes version
may still be useful.

## Related

- dev/mfrm-design-plan.md (MFRM vignette uses this check).
- Manual binarised `ppc_loo_calibration()` loop for an MFRM, written
  earlier, the starting point for the ordinal version.

## Check of a conditional variant (2026-11-06, container, exploratory)

Idea: for Rasch models, use P(X_i >= k | total score) from the conditional
engine instead of theta-based predictions, with the band from replicates
drawn conditional on each person's total score. Script
`dev/conditional_calibration_check.R`, results in
`dev/results/conditional_calibration/`. Frequentist analogue only: CML item
parameters (eRm), comparator is ML theta plug-in with independent
replicates, not the brms posterior or LOO. PCM, 9 items, 4 categories,
200 reps, n = 500 and 200, item 1 with discrimination 1 (null), 0.5 or 2.

- Conditional curves have mean deviation exactly 0 per item and event (CML
  fits the category counts), so they show shape (slope) only, never
  over- or underprediction of an event overall.
- Pointwise band exceedance under the null: 2.1-2.7% (conditional),
  1.9-3.6% (theta). Both conservative. "Any point outside" happens in
  73-89% of null items, useless as a flag.
- Mean PAV slope under the null 1.01-1.03 for both, so no extra in-sample
  bend from theta here (ML theta depends only on the raw score).
- Item 1 with the highest exceedance, n = 500 / 200 (chance 0.11):
  low discrimination cond .995 / .865, theta .895 / .685;
  high discrimination cond .805 / .340, theta .985 / .650.
  Misfit spills less onto other items with the conditional version.
- Conclusion: works, but for Rasch models it repeats what item-restscore
  and plot_icc() already show (discrimination). It cannot be used for the
  case that motivated calibration (PCM vs hurdle PCM), since the hurdle
  model has no sufficient total score.
- 2026-11-27, step 3 DONE (uncommitted). `facet_var` and `by = "facet"`.
  - `.calib_panels()` is now generic: `group` (item, or facet level),
    `group_levels`, `keep` (rows of the selected items) and `pooled`. With
    `by = "facet"`, `items` still decides which responses enter the rater
    panels.
  - Output columns are named after `item_var` and `facet_var` (as in
    `infit_statistic()`), filled per row from `.row`. Stops if either
    variable is named like an output column (`event`, `p`, `cep`, ...).
  - `.resolve_facet()` for validation and the connectivity warning.
    `.facet_halo_message(method = "theta")`, since `posterior_epred()`
    includes the `(1 | rater:id)` effects. Not `.facet_setup()`: one
    response per person x item x facet is not needed here.
  - Tests: 58 pass (facet grouping with an item subset, pooled subset).
  - Literal `≥` had crept into the code and a test (via heredoc). Both are
    `≥` again. No non-ASCII outside roxygen comments.
  - Smoke on the vignette fits (vignettes/fits, simulated: R6
    discrimination 0.4, R3 central tendency, 12 ratings per person). All
    four fits ran (rsm, rsm_halo with message, rsm_scales with
    `thres(gr = rater)` and message, dichotomous rm). R3's central tendency
    is visible by eye (lowest event above, highest below the diagonal).
  - **Finding, input to step 5.** Rough summary, OLS slope of cep on p
    per rater pooled over events, rsm fit, all draws, B = 300:

    | rater | slope in-sample | slope LOO | outside in-sample | outside LOO |
    |---|---|---|---|---|
    | R1 | 1.08 | 1.02 | .082 | .032 |
    | R2 | 1.06 | 1.01 | .070 | .063 |
    | R3 | 1.17 | 1.13 | .236 | .194 |
    | R4 | 1.07 | 1.02 | .079 | .053 |
    | R5 | 1.11 | 1.06 | .107 | .030 |
    | R6 | 0.96 | 0.88 | .053 | .211 |

    In-sample, the inconsistent rater R6 does not stand out (5% outside,
    slope near 1) and the fitting raters look steeper than the diagonal.
    With LOO the fitting raters move to about 1 and R6 is flatter, with
    21% outside. Likely reason: each person's location is estimated from
    the same 12 ratings in-sample. One dataset and a crude slope summary,
    so this points towards `loo = TRUE` as the default but the null check
    (step 5) must decide. The help text was corrected: the first draft
    said an inconsistent rater's curve is flatter than the diagonal, which
    in-sample it was not. It now says to compare raters, that misfit is
    relative, and gives the vignette example.
- 2026-11-27, step 4 DONE (uncommitted). `plot_calibration_hpcm()`.
  - Shared body moved to internal `.calib_main(..., hpcm)`. Both exported
    functions match their arguments and call it. `plot_calibration_hpcm()`
    has no `facet_var`, `by = c("item", "pooled")`.
  - Family check as in `plot_icc_hpcm()`: `stats::family()` gives
    "hurdle_acat" or "custom" depending on the brms version, both accepted.
    `plot_calibration()` on such a model points to the `_hpcm` function,
    and the reverse error names the family found.
  - Responses via `.hpcm_response_scores()` (0..K-1), slot = score + 1.
    Event labels from 0: "response ≥ 1" (the hurdle event) to the top.
  - `check_man()` clean now that the link target exists. 58 tests pass.
  - Smoke on vignettes/fits/fit_hpcm.rds (9 items, 1,000 persons, 9,000
    responses, 4 categories) and fit_pcm_nhanes.rds (PCM on the same
    data), `by = "pooled"`, 200 draws, B = 200. LOO works for the hurdle
    model (brms finds `log_lik_hurdle_acat`). Pooled HPCM took 15.4 s (not
    profiled. `posterior_epred_hurdle_acat()` loops over responses in R
    and is a likely part).

    | model | sample | ≥ 1 / ≥ 2 | ≥ 2 / ≥ 3 | ≥ 3 / ≥ 4 |
    |---|---|---|---|---|
    | HPCM | in-sample | .67 | .61 | .40 |
    | HPCM | LOO | .16 | .06 | .06 |
    | PCM | LOO | .40 | .10 | .46 |

    (share of responses whose CEP is outside the band; HPCM events are
    scores ≥ 1..3, PCM events are brms categories ≥ 2..4, the same cuts.)
    In-sample the HPCM curves are S-shaped around the diagonal (below at
    low, above at high predictions), the shape of overfitting: each person
    has two locations from 9 responses. LOO removes most of it. Second
    case after the MFRM fits where in-sample misleads. Not a statement
    about which model generated the data.
- 2026-11-27, step 5 scripts WRITTEN and smoke-tested, full run not yet
  run (host). `dev/calibration_null.R` + `dev/calibration_null_summary.R`.
  PCM, 9 items, 4 categories, cond null / lowdisc (I1 discrimination
  0.5), n 300 / 1000, 100 reps (400 fits), 4 chains x 1000 iter (500
  warmup), 1000 draws and B = 500 for the calibration, 10 workers. Three
  modes per fit: in-sample joint, in-sample independent, LOO. Per item x
  event: outside share, OLS slope, calibration in the large, mean
  deviation in the lowest and highest 10% of predictions. Outputs
  gitignored (cells dirs and the smoke rds). Host command:
  `LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript dev/calibration_null.R > dev/results/calibration_null.log 2>&1 &`
  - Smoke (2 reps, n = 150, 400 iterations, container): 4/4 ok, no
    repeated datasets, 0.28 min per fit, 0.05 min for the three
    calibrations. Rhat > 1.01 in all four (short chains, expected). First
    smoke had a column clash (`n` for both panel size and sample size),
    renamed `n_resp`.
  - Smoke numbers are 2 reps and are not results. They had the expected
    direction: under the null in-sample slopes 1.24-1.36, LOO 1.03-1.14;
    I1 had the lowest slope in all modes and the most outside only with
    LOO.
  - 2026-11-27: worker count from the `NCORES` environment variable
    (user request). Unset or empty gives 10 (smoke 2), a non-integer or
    value below 1 stops. Example:
    `NCORES=6 LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript dev/calibration_null.R > dev/results/calibration_null.log 2>&1 &`
- 2026-11-28, step 5 full run DONE on the host: 400/400 ok, no repeated
  datasets. Median minutes per fit 0.95 (n 300) and 4.1 (n 1000), plus
  0.3 and 0.95 for the three calibrations. Max Rhat over all parameters
  (persons included) above 1.01 in 396 of 400 fits, median 1.014, worst
  1.031. Mild, a max over more than 300 parameters with 2000 draws, but
  the fits are not fully clean by the 1.01 rule.
  Mean over items, events and replications (outside = share of
  responses with CEP outside the 95% pointwise band):

  | cell | mode | outside | slope |
  |---|---|---|---|
  | null n 300 | in-sample joint | .04-.07 | 1.26-1.33 |
  | null n 300 | LOO | .03 | 1.04-1.06 |
  | null n 1000 | in-sample joint | .12-.18 | 1.23-1.29 |
  | null n 1000 | LOO | .04 | 1.02-1.03 |
  | lowdisc n 1000, I1 | in-sample joint | .04 | 0.99-1.09 |
  | lowdisc n 1000, others | in-sample joint | .17-.25 | 1.29-1.35 |
  | lowdisc n 1000, I1 | LOO | .29-.37 | 0.69-0.71 |
  | lowdisc n 1000, others | LOO | .03-.04 | 1.07-1.08 |

  (independent band in-sample: outside about .02 higher than joint.)
  - Q1: under the correct model the in-sample curves are steeper than the
    diagonal (slope about 1.3, below it at low and above it at high
    predictions) and the share outside grows with n (.15 at n 1000).
    In-sample predictions include each person's own responses, so they
    overfit. With LOO the slope is near 1 and the share outside .03-.04.
  - Q2: in-sample the item with discrimination 0.5 looks best (slope near
    1, fewest outside) and the well-fitting items look worst. I1 had the
    largest share outside in 0 of 100 replications at both n. With LOO,
    I1 had the largest share outside in 98 (n 300) and 100 (n 1000) of
    100, slope 0.70. Lowest slope picks I1 in 99-100% in every mode, but
    in-sample a reader would take slope 1 as good.
  - Per item under the null with LOO, 95th percentile of the share
    outside .07 (n 300) and .08 (n 1000), slope 5th-95th percentile
    0.93-1.18 and 0.96-1.10.
  - Pareto k > 0.7: mean 0.2 (n 300) and 0.7-0.9 (n 1000) responses per
    replication, out of 2,700 and 9,000.
  - Recommendation for decision 4: default `loo = TRUE`. Awaiting the
    user's decision.
- 2026-11-28, decision 4 SETTLED (user): default `loo = TRUE` in
  `plot_calibration()` and `plot_calibration_hpcm()`. `band` docs now say
  it applies only with `loo = FALSE`. Details gain a paragraph with the
  null-check numbers. Examples show the default (LOO) and `loo = FALSE`
  for comparison. loo stays in Suggests (brms imports it, so it is always
  installed). 58 tests pass. Smoke fit (120 persons): default identical
  to `loo = TRUE`, x label "LOO predicted probability".
- 2026-11-28, step 6 PARTLY DONE (uncommitted):
  - NEWS.md bullet under 0.4.0.9001 New features. `_pkgdown.yml`:
    `plot_calibration` under Item Fit, `plot_calibration_hpcm` under
    Hurdle-PCM specific, Many-Facet desc mentions plot_calibration().
    `pkgdown::check_pkgdown()` clean.
  - Vignette sources (.Rmd.orig) edited, NOT re-knitted (host:
    `Rscript vignettes/precompile.R`). Text written from container runs on
    the saved fits:
    - PCM: new "Calibration of the response categories" after the
      conditional ICCs. By item, LOO, 500 draws: q3, q8, q9 flatter
      (slopes 0.85-0.87 pooled over events, 20-22% outside), q2, q4
      steeper (1.23). Same items as infit. 10 s.
    - MFRM: new "Calibration by rater" at the end of Rater fit, on
      fit_rsm_halo, by = "facet". LOO: R6 slopes 0.60/0.66/0.83, outside
      .31/.22/.12. R3 above the diagonal at low predictions for event 1,
      below at high for event 3 (central tendency). In-sample R6 looked
      best (slopes 1.05-1.37, outside .00-.03), others 1.1-1.6. "What was
      built into the data" now names the calibration plot for R6 and R3.
    - HPCM: added to "Does the hurdle model fit better?", pooled PCM vs
      HPCM with LOO. Outside PCM .32/.10/.46, HPCM .10/.02/.04. PCM top
      event below the diagonal at high predictions. In-sample both
      steep, .35-.73 outside. Pooled HPCM 1.2 min at 500 draws.
    - `sailynoja_recommendations_2025` added to vignettes/references.bib.
  - Not started: rasch_book chapter. Note: calibration_null.R did not
    save sessionInfo() with the results (the book convention asks for
    it).
- 2026-11-30, dev write-up (user: one Bayesian part in rasch_book, dev qmd
  first with more detail than the chapter, PAV calibration first):
  - `dev/pav_calibration.qmd` (+ `dev/pav_calibration.bib`, rendered
    `dev/pav_calibration.pdf`, 13 pages, Typst via new `dev/_quarto.yml`
    copied from easyRasch2). All result numbers are inline R from the
    saved rds, nothing recomputed at render.
  - `dev/pav_calibration_examples.R` -> `dev/results/pav_calibration_examples.rds`
    (+ dated): output = "data" for the four vignette fits, LOO and
    in-sample, 500 draws, B = 1000, seed 2026, sessionInfo saved. 5 min.
  - Audit while writing: removed three claims the numbers did not
    support (steepening largest with least person information: pooled
    HPCM slopes 1.1-1.2 are below the null's 1.3; HPCM overfits most:
    PCM in-sample similar; "in-sample both far off": PCM top event .05).
    Calibration in the large reaches .004, wording fixed.
  - PSIS references (Vehtari et al. 2017, 2024) checked against the PDFs in
    articles/bayes/ (2026-11-30). The 2024 article number is not printed in
    the PDF and was dropped; JMLR URL added. The Pareto k threshold
    min(1 - 1/log10 S, 0.7) is stated in Section 2 of the 2024 paper.

**2026-12-02.** Dev qmd: the two references to the local folder
`analyses/ordbeta_ppc` now point to ordbetareg issue #34
(https://github.com/saudiwin/ordbetareg_pack/issues/34), which readers can
open. PDF re-rendered.
Table 2 (tbl-lowdisc, 36 rows) ran into the page footer, because Typst
keeps a table figure in one block. The dev qmd now sets
`#show figure: set block(breakable: true)` in its own YAML, so long tables
break across pages with the header repeated. `tbl-colwidths` on tbl-null
and tbl-lowdisc stops "others", "outside" and "independent band" wrapping.
Note: Typst's `columns` option means page columns, not pandoc line length
(setting it to 200 gave a one-page PDF).

**2026-12-23.** The rug in `.calib_plot()` (short transparent ticks, easy to
miss) is replaced by histogram bars in a strip below 0, 40 bins, scaled to the
tallest bar of each panel (`.calib_bars()`), so readers see where a curve rests
on few responses. Applies to both exported functions and all `by` values. PCM
vignette: the calibration section moved from unidimensionality to "3. Ordered
response categories", as in the easyRasch2 vignette, with a note on Pareto k.

**2026-12-25.** Audit of the null check before the rasch_book chapter. No wrong
numbers. New script `dev/pav_exact.R` (exact predictions by numerical
integration on the same 400 datasets, no brms), results in
`dev/results/pav_exact.rds`:
- In-sample slope above 1 is explained by the response being part of the total
  score. Expected slope 1.44 / 1.24 / 1.14 / 1.11 / 1.07 / 1.04 for 5 / 9 / 15 /
  20 / 30 / 50 items with 4 categories.
- LOO share outside is .044 / .048 (n 300 / 1000) with the true item parameters
  and .026 / .036 with CML estimates (brms .028 / .038), mainly the same cause as for the infit ppp
  (`dev/infit-calibration.qmd`).
- LOO slopes of 1.03-1.05 come from the PAV smoothing (1.00 without it).
`dev/pav_calibration.qmd` updated. Chapter drafted in rasch_book:
`chapters/bayes-pav-calibration.qmd`, built around LOO, with the in-sample
result as one section (user decision).
