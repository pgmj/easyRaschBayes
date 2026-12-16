# Code review 2026-12-16 (/code-review medium)

Scope: uncommitted diff on top of 8b4533f (DIF anchoring: Gini default,
`dif_reanchor()`, fixed item x group effects), mainly `R/brms_dif.R`. Seven
findings, all fixed 2026-12-16. Findings are as the reviewer reported them. They
have not been checked by hand. `tests/testthat/test-dif.R` passed in the
container.

| # | Severity | File | Finding | Status |
|---|----------|------|---------|--------|
| 1 | important | R/brms_dif.R:658 | `dif_reanchor()` defaults `anchor = "gini"`, so changing only `prob`/`rope` silently replaces a mean or `anchor_items` anchor | fixed: `anchor = NULL` keeps the result's anchor |
| 2 | important | R/brms_dif.R:450 | Both-groups check counts rows, not non-missing responses; an item all-NA in one group gets prior-only DIF | fixed: counts only rows with an observed response |
| 3 | important | R/brms_dif.R:510 | Package coef-level priors on difgroup/difc* outrank a user class-level `b` prior; comment says user prior wins | fixed: documented + message, package priors kept |
| 4 | important | R/brms_dif.R:491 | Dichotomous DIF now keeps the baseline RHS; a group term already in the baseline is collinear with `difgroup` | fixed: error when the baseline contains the group |
| 5 | pre_existing | R/brms_dif.R:438 | `unique_items` keeps NA; NA becomes an item, a contrast, and possibly the Gini anchor | fixed: rows with NA item dropped first |
| 6 | nit | R/brms_dif.R:753 | All-NA Gini values: `which.max()` gives `integer(0)`, every DIF/impact draw becomes NaN | fixed: mean anchor with a message, no criterion plot |
| 7 | nit | R/brms_dif.R:440 | Anchor resolution runs before the at-least-two-items check, so a misleading fallback message comes before the error | fixed: two-item stop moved above anchor resolution |

## Important

1. **`dif_reanchor()` anchor default.** `prob` and `rope` default to NULL
   (keep the original), but `anchor` defaults to `"gini"`. Scenario:
   `res <- dif_statistic(fit, gender, anchor_items = c("q6", "q7"))`;
   `dif_reanchor(res, prob = 0.9)` returns results anchored on the Gini item,
   with no message. Suggested fix: `anchor = NULL`, inheriting
   `dif_result$anchor` / `dif_result$anchor_items` when neither is given.
2. **Both-groups check ignores NA responses.** Long data where q3 was not
   given to group M (rows present, response NA) passes the check. brms drops
   the rows, and q3's DIF and Gini criterion come from the normal(0, 1) prior.
   Suggested fix: tabulate only rows with non-missing response and group.
3. **User class-level `b` prior.** With
   `prior = set_prior("normal(0, 0.3)", class = "b")`, the DIF contrasts still
   get normal(0, 1) and the impact normal(0, sqrt(4 + 1/K)), because brms
   ranks coef-specific priors above class-level ones. Suggested fix: skip the
   package priors when a class-level `b` prior is given, or document that only
   coef-specific priors override them.
4. **Dichotomous baseline with a group term.** The old code rebuilt
   `1 + group + (1 + group | item) + (1 | person)`; the new code adds
   `difgroup` + contrasts to the baseline RHS. A baseline such as
   `~ 1 + gender + (1 | item) + (1 | id)` then has `gender` and `difgroup`,
   which are collinear, and the reported impact (`difgroup` only) is wrong.
   Suggested fix: stop or drop when the baseline RHS contains `group_name`.

## Pre-existing

5. **NA item labels.** `unique_items` includes NA, so K, the Helmert basis,
   the Gini criterion and the summary include an "NA" item fitted from the
   prior alone, which can be chosen as the anchor. Suggested fix: drop rows
   with NA item before building the basis.

## Nits

6. **Degenerate Gini.** When all centred item DIF means are exactly 0, every
   Gini value is NA and the anchor is `character(0)`, so all draws are NaN.
   Suggested fix: fall back to the mean anchor with a message.
7. **Message order.** With one item, the "Gini anchor needs at least three
   items" message appears before the "DIF needs at least two items" error.
   Suggested fix: move the two-item stop above anchor resolution.

## Fixes 2026-12-16

All in `R/brms_dif.R`, with tests in `tests/testthat/test-dif.R` (whole file
passes in the container; `man/dif_reanchor.Rd` regenerated).

- 1: `dif_reanchor(anchor = NULL)`. With neither `anchor` nor
  `anchor_items`, a Gini or mean result keeps its anchor and an item anchor
  keeps its items. The existing round-trip test now asks for
  `anchor = "gini"` explicitly. New test: `prob = 0.9` alone leaves anchor,
  anchor items and draws unchanged for all three starts.
- 2: the both-groups table uses only rows with a non-missing response. The
  response name is now read before the check.
- 5: rows with an NA item label are dropped before `unique_items` is built.
- 6: when `which.max()` finds no Gini value, `.dif_finish()` falls back to
  the mean anchor with a message. The criterion plot is also skipped
  (`anchor_plot = NULL`): it failed on all-NA Gini values too, which the
  reviewer had not mentioned.
- 7: the at-least-two-items stop now comes before `.resolve_dif_anchor()`.
- 3 (user decision): the package priors stay. Reason: they are set as a
  pair (contrasts normal(0, 1), group normal(0, sqrt(4 + 1/K))) that
  matches the validated dummy model, and one class-level prior would also
  shrink the impact; a baseline class-level prior was chosen for other
  covariates. Changed: code comment, `...` and Details docs (names
  `difgroup`, `difc1`.., override by `coef`), and a message when the `prior`
  in `...` has a class-level `b` row. A `dif_prior_sd` argument was
  considered and not added.
- 4 (user decision): `stop()` when `group_var` is among the variables of
  the baseline RHS, for the dichotomous and uniform models (both build on
  the baseline formula). Non-uniform DIF rebuilds its formula and is not
  affected. Dropping the term silently was rejected. Examples and the
  vignette use baselines without the group.

Tests added for 3 and 4; `test-dif.R` passes, `man/dif_statistic.Rd`
regenerated.
