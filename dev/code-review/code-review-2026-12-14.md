# Code review 2026-12-14 (/code-review medium)

Scope: uncommitted diff on top of ef9d2b2 (0.4.0.9002, 25 files). Eight
findings, none fixed yet. Findings are as the reviewer reported them. They
have not been checked by hand.

| # | Severity | File | Finding | Status |
|---|----------|------|---------|--------|
| 1 | important | R/post_helpers.R:952 | `posterior_to_prior()` errors on dichotomous fixed-item models via `.item_effect_cols()` | checked: only for fits without saved contrasts |
| 2 | important | R/post_helpers.R:952 | Exact-name match after `.brms_rename()` misses labels that brms renames differently | checked: not reproduced with brms 2.24.0 |

### Checks 2026-12-14 (container, brms 2.24.0, stanli)

Script: `repro_f1_f2.R` (scratchpad, not kept). Dichotomous fits, 200
persons x 5 items, committed code (HEAD) vs working tree.

- Finding 1, real fits: no error in any case. Fitted under contr.sum and
  called under treatment, labels 0..4 with treatment fit called under
  contr.sum, labels 1..5 (the reviewer's recipe). Old and new code wrote the
  same priors. Reason: brms 2.24 saves the contrast matrix on the factor in
  `model$data` (`attr(, "contrasts")`), so `.item_contrast_candidates()`
  uses the saved matrix and never guesses.
- Finding 1, attribute removed (as for a fit that saved no contrasts): both
  errors occur. Fitted under contr.sum, called under treatment gives "Could
  not match ..."; labels 0..4 fitted under treatment, called under
  contr.sum gives "match both ...". The old prefix code would have
  written priors for b_item1..b_item4 in both cases. Not checked whether
  any brms version saves no contrasts.
- Finding 2: labels `q1&a`, `q2.b`, `q3:c`, `q4<d`, `q5_ä` in `0 + item`.
  brms keeps these characters, `.brms_rename()` gives the same names, and
  old and new code wrote the same five priors. `brms:::rename()` in 2.24.0
  has the same 16 patterns as the copy. The risk is a future brms change.
| 3 | nit | R/calibration_plot.R:635 | Bernoulli factor response gives slots 2/3 | fixed |
| 4 | nit | R/calibration_plot.R:61 | `.calib_row_ncat()` counts categories from the first draw only | not reproduced (brms pads with 0) |
| 5 | nit | R/calibration_plot.R:689 | Pareto-k threshold is 0 or below when S <= 10 | fixed (warning) |
| 6 | nit | R/calibration_plot.R:615 | Item panels sorted alphabetically without `facet_var` | fixed |
| 7 | nit | R/brms_dif.R:830 | Spacing contrasts misaligned when groups use different category counts | fixed |
| 8 | nit | R/brms_dif.R:499 | `anchor_items = <all items>` differs from the default in dichotomous/uniform models | fixed (docs) |

### Checks of findings 3-8, 2026-12-14 (container, brms 2.24.0, stanli)

Script: `repro_minor.R` (scratchpad, not kept). 150 persons, small fits.

- Finding 3: `yf ~ 1 + (1 | item) + (1 | id)`, bernoulli, `yf` a factor
  (no/yes). brms fits it and keeps the factor in `model$data`.
  `plot_calibration()` stops with "Observed responses fall outside the
  categories of the model predictions."
- Finding 4: acat with `thres(gr = item)`, items with 4, 4 and 2
  categories. `posterior_epred()` pads the unused slots with exact 0, no
  NA. `.calib_row_ncat()` gives 2 and 4, and `plot_calibration()` runs.
  Only an underflow of a real category to exactly 0 in draw 1 would
  break it.
- Finding 5: `ndraws_use = 10` gives "600 of 600 responses have Pareto k
  above 0". The threshold formula is loo's own, but with so few draws the
  message is meaningless.
- Finding 6: item factor with levels c, a, b. `.item_levels()` gives
  c a b; `plot_calibration(output = "data")` gives a b c. For a character
  item column both orders are the same (`levels(factor())` also sorts),
  so the reviewer's q1, q10, q2 example applies to the whole package, not
  only this function.
- Finding 7: `.extract_dif_thresholds()` builds spacing from the index-
  paired `d` for items in `uneven`. The warning names thresholds only.
- Finding 8: Details (Identification) already say the default is zero on
  average "by the random-effect distribution in the dichotomous and
  uniform models and exactly in the non-uniform model". Only the
  `anchor_items` @param ("uses the mean of all items") is loose.

## Important

1. **`posterior_to_prior()` errors on dichotomous fixed-item models it used
   to handle.** `R/post_helpers.R:952`. It now calls `.item_effect_cols()`,
   which stops when the `b_` names cannot be matched to the levels and
   contrasts. Triggers: a contrasts option that differs from the one used
   at fitting, and numeric item labels (1, 2, 3) under `contr.sum`, where
   the treatment and sum names match equally well.
   `posterior_to_prior()` needs only the `b_` names, not the contrast
   matrix. Reproduction: fit `y ~ 1 + item + (1|id)` with items 1..9, then
   set `options(contrasts = c("contr.sum", "contr.poly"))` and call
   `posterior_to_prior(fit)`. Suggested fix: `tryCatch` with a fallback to
   the exact-name/`other_vars` filter, or a mode that returns the matched
   columns without checking the contrasts.

2. **Exact-name match misses some item labels.** `R/post_helpers.R:952`.
   Fixed item effects are now found only when names rebuilt with
   `.brms_rename()` (a copy of `brms:::rename()` for brms 2.21-2.23) match
   exactly. Labels that brms renames differently (other brms versions,
   characters outside the 16 copied patterns) give no match. The result is
   "Could not detect item parameters" in `posterior_to_prior()` or "none
   detected" in `item_parameters()`. The old prefix match found these.
   Suggested fix: if the exact match fails and no covariate has a longer
   name, fall back to the prefix match minus the `other_vars` names.

## Nits

3. **Bernoulli factor response.** `R/calibration_plot.R:635`.
   `as.integer(as.numeric(y)) + 1` assumes 0/1 numeric or logical. If a
   two-level factor response reaches `model$data`, the slots are 2/3 and
   `.calib_panels()` stops with "Observed responses fall outside the
   categories". Check first whether brms keeps a factor response in
   `model$data` for bernoulli.

4. **Category count from one draw.** `R/calibration_plot.R:61`. In acat
   and hurdle_acat models, `.calib_row_ncat()` takes the last strictly
   positive slot in the first draw. NA padding or a probability that
   underflows to 0 gives a wrong count, so the function either errors or
   drops an event. Suggested fix: count categories from the data (observed
   maximum per item or the `thres(gr)` counts), or treat NA as 0 and use
   several draws.

5. **Pareto-k threshold for few draws.** `R/calibration_plot.R:689`.
   `min(1 - 1/log10(S), 0.7)` is 0 or below for S <= 10 (and -Inf for
   S = 1), so `ndraws_use = 10` reports every response as unreliable.
   Suggested fix: require or warn about a minimum S when `loo = TRUE`, or
   clamp the threshold.

6. **Panel order.** `R/calibration_plot.R:615`. Without `facet_var`, panels
   follow `sort(unique(item))` (q1, q10, q2, ...). With `facet_var`, and in
   `plot_icc()` and the other plots, they follow factor order via
   `.item_levels()`. Suggested fix: use `.item_levels()` in both branches.

7. **Spacing with uneven categories.** `R/brms_dif.R:830`. Spacing
   contrasts pair thresholds by index. When the groups use different
   numbers of categories for an item, they compare different boundaries
   and can be flagged "DIF detected". The existing warning mentions only
   threshold DIF. Suggested fix: skip spacing for items in `uneven` (or give
   NA), or extend the warning.

8. **All-items anchor vs default.** `R/brms_dif.R:499`. In dichotomous and
   uniform models the random-slope DIF averages zero only in distribution.
   So `anchor_items = <all items>` moves the estimates relative to
   `anchor_items = NULL`, which the docs describe as "the mean of all
   items". Subtitles and anchor columns also differ. Suggested fix:
   document NULL as the model's random-effect constraint, or map all items
   to the same exact-mean anchor in both cases.

### Fixes 2026-12-14

- 3: `plot_calibration()` codes a factor or character bernoulli response
  by its levels (second level = 1, as brms does) and labels the event
  "resp = <second level>".
- 5: with `loo = TRUE` and fewer than 100 draws, a warning replaces the
  Pareto k message. `ndraws_use` docs updated.
- 6: without `facet_var`, items follow `.item_levels()` (factor order).
- 7: items in `uneven` are left out of the spacing contrasts. The warning
  and the `spacing` docs say so. New test in test-dif.R.
- 8: `anchor_items` @param now says what NULL means and that naming all
  items differs from NULL in the dichotomous and uniform models.
- 4: left as is.

Checks: test-dif.R 34 pass, test-calibration.R 58 pass; `repro_minor.R`
rerun: factor response and `ndraws_use = 10` (warning) run, factor levels
c, a, b kept in that order. Fixes 3, 5, 6 have no unit tests (they sit in
the body of `plot_calibration()`, which needs a fit).
