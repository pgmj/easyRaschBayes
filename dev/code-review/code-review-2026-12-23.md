# Code review 2026-12-23 (/code-review medium)

Scope: uncommitted working tree on top of ca67710 (0.4.0.9005), mainly
`R/sumscore_plot.R`, `R/residual_covariate_plot.R` and `covariate_var` in
`dif_statistic()`. Seven findings: six fixed 2026-12-23, and finding 1 was a
false positive. No CLAUDE.md rule was broken.

"Checked" says how the finding was checked at review time: "run" = the reviewer
ran the internal helper, "read" = from reading the code only.

After the fixes the full test suite passed in the container (943 passed, 0
failed, 0 warnings, 0 skipped). The tests for findings 2-6 failed on the old
code. R CMD check has not been run.

| # | Severity | File | Finding | Checked | Status |
|---|----------|------|---------|---------|--------|
| 1 | important | R/sumscore_plot.R:181 | Models with `(1 \| id:testlet)`: the new persons keep the observed persons' estimated testlet effects | read | **false positive**, code unchanged; test guards the behaviour |
| 2 | important | R/residual_covariate_plot.R:216 | Items answered in part of the covariate range get curves extrapolated outside their data | run | fixed: `NA` outside the item's own range, message if no grid point is inside; documented; tests |
| 3 | nit | R/brms_dif.R:740 | `refit = FALSE` with `covariate_var` does not return the comparison values or the mean | read | fixed: `settings$covariate` returned; documented; test |
| 4 | nit | R/brms_dif.R:856 | Rows with a missing person ID stop with "must have one value per person" | run | fixed: rows left out with a message; test |
| 5 | nit | R/residual_covariate_plot.R:199 | LOO weights without `r_eff`, unlike `plot_calibration()` | read | fixed: shared `.loo_r_eff()`, used when all draws are used; test |
| 6 | nit | R/brms_dif.R:900 | Both comparison values can get the same plot label | run | fixed: digits added until the labels differ; test |
| 7 | nit | tests/testthat/test-sumscore.R:71 | No test runs the prediction step of `plot_sumscore()` or the body of `plot_residual_covariate()` | read | fixed: tests with mocked brms predictions (acat, bernoulli, hurdle, testlet, LOO) |

## Important

1. **False positive: testlet effects of new persons.** Claim: brms keeps the
   stored `id:testlet` column, so the observed persons' effects are reused.
   `validate_newdata()` does keep it at first, since `combine_groups()` only
   builds a missing column. It then calls `validate_data()`, where
   `model.frame()` drops the stored column and the groups are combined again
   from the new person labels. Checked on a fitted model (150 persons, 6 items,
   2 testlets, brms 2.24.0): predictions were identical with and without the
   stored column, and the variance of the testlet difference (5.6) agreed with
   2 x the estimated testlet variance (5.6). The suggested fix was tried and
   taken out again. A test checks that brms gives new levels to both terms.

2. **Curves outside an item's data.** One grid, from the 2nd to the 98th
   percentile over all persons, is used for every item, and the local linear
   smoother extrapolates. Scenario: dichotomous items, a answered at ages 20-80
   and b only at 20-40; b got a residual of -0.97 at age 64 and -1.46 at 78,
   which is impossible for a 0/1 item. Suggested fix: set the curve and band to
   NA outside the item's observed covariate range (keeps 40 rows per item).

## Nits

3. **Scaling not returned with `refit = FALSE`.** `settings$covariate` is only
   filled after a refit. A user who fits `dif_formula` with `brm()` gets logits
   per (high - low) without knowing the two values. Suggested fix: return
   `covariate[c("name", "mean", "values")]` there too, and document it.
4. **Missing person IDs.** `.dif_covariate()` treats all NA persons as one
   person. Scenario: two respondents with `id = NA`, aged 30 and 50. Suggested
   fix: leave out rows without a person before building `key`, and from `keep`.
5. **`r_eff` in the LOO weights.** With all draws used, `plot_calibration()`
   computes `loo::relative_eff()`, this function takes it as 1. The number of
   high Pareto k can differ for the same fit. Suggested fix: a shared helper.
6. **Identical labels.** `format(values, digits = 3)` gives "ph 3.12" for both
   3.121 and 3.124. Suggested fix: more digits until the labels differ.
7. **Prediction step untested.** The new-person data, the acat recoding to 0,
   the hurdle maximum and the LOO step are not covered. Suggested fix: a small
   saved fit or mocked brms predictions, including an `id:testlet` model.
