# Code review 2026-12-21 (/code-review medium)

Scope: uncommitted working tree on top of 070d6b1 (0.4.0.9003), mainly the new
`R/interaction_statistic.R` and `R/facet_map.R`. Seven findings. Findings are as
the reviewer reported them. They have not been checked by hand. No CLAUDE.md
rule applies to the package code.

All seven fixed 2026-12-21. `test-interaction.R` (100 passed), `test-facet-map.R`
and `test-facets.R` passed in the container. The new test for 1 fails on the old
centring order (R1's specific DIF summed to about 1.4 per draw instead of 0).

| # | Severity | File | Finding | Status |
|---|----------|------|---------|--------|
| 1 | important | R/interaction_statistic.R:402 | `item_group`: element-specific DIF is centred over the element's own items, the common DIF over all items; with incomplete designs or `keep_c` drops the specific DIF is shifted by a constant | fixed: common DIF subtracted first, then centred within each element; test with R1 lacking c4 |
| 2 | important | R/interaction_statistic.R:375 | `item`: a rater x item cell with no conditional variance gives NA obs/rep in every draw; `.summarise_dif_draws()` then fails on `if (NA)` | fixed: cells with no persons with information or non-finite draws dropped with a message (stop if none left); test |
| 3 | important | R/interaction_statistic.R:806 | `group`: two-level check uses `droplevels(g)` but `dif_statistic()` gets the original factor; NA-group rows silently dropped by brms in the refit | fixed: unused levels dropped before `dif_statistic()`; persons in the model without a group stop, as `.interaction_person_groups()`; tests |
| 4 | nit | R/interaction_statistic.R:868 | `.group_anchor()`: all-NA Gini gives `which.max()` = `integer(0)` and a non-conformable error; no mean-anchor fallback as in `.dif_finish()` | fixed: mean anchor with a message; test |
| 5 | nit | R/interaction_statistic.R:859 | Fewer than 3 elements: silent switch to mean anchor, `settings$anchor` still says `"gini"` | fixed: `.group_anchor()` returns the anchor used, stored in `settings$anchor`; message on fallback; `@param anchor` documents it; tests |
| 6 | nit | R/facet_map.R:161 | `plot_facet_map()` errors from `.facet_draws()` name `facet_parameters()` | fixed: `.facet_draws(fun = "facet_parameters")`, `plot_facet_map()` passes its name; test in test-facet-map.R |
| 7 | nit | R/interaction_statistic.R:442 | `.double_centre()` is unused in package code (only in tests), left over from mean centring | fixed: function and its test removed |

## Important

1. **Mismatched centring in `item_group`.** `cell_contrast()` centres each
   facet element over the items it has, then subtracts the common DIF, which
   is centred over all items. Scenario: R1 rates only c1 and c2, common DIF
   (+0.6, +0.4, -1.0) over c1..c3, R1's own DIF equal to the common DIF; R1's
   specific DIF comes out at about (-0.5, -0.5) instead of 0, and R1 can be
   flagged. Suggested fix: subtract `common[, item_block]` first, then centre
   within each element over its non-NA cells.

2. **Cells without conditional variance in `item`.** In `.interaction_draw()`
   info is 0, then NA, so the cell's obs and rep are NA in every draw. The
   `item_group` branch drops such cells with `keep_c`; the `item` branch does
   not. Scenario: dichotomous MFRM, one rater rated two persons who both
   scored the maximum; `.summarise_dif_draws()` stops on `if (NA)`. Suggested
   fix: drop cells with `counts$cell == 0` (with a message) before median
   polish and the summary.

3. **Group factor handling in `group`.** The check runs on `droplevels(g)` and
   accepts NA groups, but `dif_statistic()` receives the original column.
   Scenario: `gender` with an unused level `"other"` passes here, then
   `dif_statistic()` stops with "must have exactly 2 levels. Found: 3"; persons
   with NA gender lose their ratings from the refit without a message.
   Suggested fix: pass the dropped-level factor, and drop NA-group rows with a
   message or stop, as `.interaction_person_groups()` does.

## Nits

4. **All-NA Gini in `.group_anchor()`.** E.g. three or more elements with equal
   posterior mean differential severities. Fall back to the mean anchor with a
   message, as `.dif_finish()` does.

5. **`settings$anchor` misreports the anchor** when `.group_anchor()` falls
   back to the mean with fewer than three elements. Return the anchor used and
   store it, or message on fallback.

6. **Wrong function name in `plot_facet_map()` errors.** Pass the caller name
   into `.facet_draws()` and use it in its `stop()` messages.

7. **Dead `.double_centre()`.** Remove it and its test in
   `tests/testthat/test-interaction.R`, or keep it under `dev/`.
