# Code review 2026-12-29 (/code-review medium)

Scope: uncommitted working tree on top of 37ebb1f (0.4.0.9007). Six findings,
all fixed 2026-12-29. No CLAUDE.md rule was broken. Line numbers are from before
the fixes.

"Checked" says how the finding was checked: "run" = reproduced by the reviewer
(1-3 by building the refit formula, data and priors with `refit = FALSE`,
without sampling; 4 on constructed probabilities), "read" = from reading the
code only. The code behind findings 1-5 was read a second time afterwards and
agrees with them. After the fixes the full test suite passed in the
container (16 files, 1341 expectations), and R CMD check without tests, vignettes
and manual gave Status OK.

| # | Severity | File | Finding | Checked | Status |
|---|----------|------|---------|---------|--------|
| 1 | important | R/interaction_statistic.R:601 | `interaction = "group"`: the fixed rater effects do not get the normal(0, 5) prior | run | fixed; test |
| 2 | important | R/interaction_statistic.R:572 | `interaction = "group"`: rows with a missing response count as ratings | run | fixed: only the ratings behind the model are used; test |
| 3 | important | R/brms_dif.R:1657 | `dif_statistic()`: baseline without an intercept gives flat priors for the fixed item effects | run | fixed: the intercept is put back; help page; test |
| 4 | important | R/residual_covariate_plot.R:358 | `plot_residual_covariate()` stops with a LAPACK error when an item has no predicted score variance | run | fixed: no correction for such an item; test |
| 5 | nit | R/interaction_statistic.R:604 | `interaction = "group"`: the message that a class "b" prior does not apply to the group effects is hidden | read | fixed: own message; test |
| 6 | nit | dev/results/.t | Empty stray file, untracked and not ignored | read | fixed: deleted (0 bytes) |

## Important

1. **Rater priors.** `.interaction_group_refit()` replaces `(1 | rater)` with
   fixed effects but does not use `fx$added`. `dif_statistic()` then sees rater
   as already fixed, so `item_added` is `FALSE` and no priors are set. Without
   a class b prior in the baseline model, the rater effects get flat priors,
   and a rater who gives everyone the same category has an improper posterior.
   With a baseline class b prior meant for the items, such as normal(0, 1),
   that prior also applies to the raters and shrinks their severity.
   Suggested fix: when `fx$added` is `TRUE`, add normal(0, 5) priors for the
   rater coefficients, merged with the user's `prior`.
2. **Missing responses.** `n_per_person`, `n_tab` and `n_shared` are computed
   from all rows of `data`. With 30 persons rated by one rater each, but a row
   with `NA` for every other rater, the stop for nested designs is bypassed,
   the counts are too high and the message about few shared persons is not
   shown. Suggested fix: keep only rows with an observed response, for persons
   in the model, before the check and the counts.
3. **No intercept.** For `y ~ 0 + (1 | item) + (1 | id)`,
   `.fixed_main_effect()` adds `+ item` to a formula without an intercept, and
   R uses one dummy per item instead of the sum-to-zero contrasts. The priors
   for item1, item2, ... match no coefficient and are dropped silently.
   Suggested fix: put the intercept back, or set the priors on the coefficient
   names that are generated.
4. **No score variance.** `.refit_smoother()` inverts `crossprod(Z, v * Z)`,
   which is singular when all score variances of an item are numerically 0. The
   plot fails for all items. Rare in practice. Suggested fix: return `s`
   unchanged for such an item, or stop with a message that names it.

## Nits

5. **Hidden message.** `suppressMessages()` around `dif_statistic()` also
   removes the message about class "b" priors. Suggested fix: suppress only the
   other messages, or repeat this one with rater wording.
6. **Stray file.** Suggested fix: delete it before committing.

## Found while fixing

- `y ~ (1 | item) + (1 | id) - 1`: the random item intercept was not found,
  because R reads the right-hand side as one subtraction. It was kept in the DIF
  model. Fixed in `.sum_terms()`, with a test.
- `dev/interaction_severity_sim.R` (arm centred) and
  `dev/interaction_group_refit_sim.R` put the random rater effect back and would
  have stopped, since `brm()` does not accept priors without a parameter. Both now
  drop the rater priors.

## Were study results affected?

- **Finding 1:** the arms fixed and halo_term of `interaction_severity.rds` had
  flat priors on the rater effects. The effect is negligible. Eight of its
  datasets (200 persons, 6 and 12 raters, null and two_mixed, arm fixed) were
  refitted with flat priors, and the draws were reweighted to normal(0, 5). The
  differential severity changed by at most 0.002 logits (posterior SD 0.2-0.3)
  and its posterior SD by at most 0.15%. The refits agreed with the saved
  estimates within 0.04. The halo_term arm was not refitted. No rerun needed.
  `interaction_group_refit.rds` and the centred arm have a random rater effect
  and no such parameters.
- **Finding 2:** no. The simulated data have no missing ratings.
- **Finding 3:** no. All baseline models have an intercept.
- **Finding 4:** no. It stops with an error, and `dif_covariate_band_sim` had none.
- **Finding 5:** no. It concerns a message only.
