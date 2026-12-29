# Code review 2026-12-25 (/code-review medium)

Scope: uncommitted working tree on top of 37ebb1f (0.4.0.9007), mainly
`R/facet_descriptives.R`. Eight findings, seven fixed 2026-12-25 and one left
for the release. No CLAUDE.md rule was broken. Line numbers are from before the
fixes.

"Checked" says how the finding was checked: "run" = reproduced by running the
code on small constructed data, "read" = from reading the code only.

After the fixes the full test suite passed in the container. R CMD check has not
been run. One earlier test expected the average to equal the deviation for
raters without items in common, and was changed to expect `NA` (finding 4).

| # | Severity | File | Finding | Checked | Status |
|---|----------|------|---------|---------|--------|
| 1 | important | R/facet_descriptives.R:641 | `pairs` merges different person x item cells when IDs and item labels contain dots | run | fixed: cells numbered from the integer codes; test |
| 2 | important | R/facet_descriptives.R:226 | `plot_facet_design()` caption says all raters are linked when the design is not connected through the items | run | fixed: separate caption when Missing links > 0; help page; test |
| 3 | important | R/facet_descriptives.R:390 | `plot_facet_categories()` has no caution when raters rated different items | run | fixed: caption names persons, items or both, within items with `by_item`; help page; test |
| 4 | important | R/facet_descriptives.R:685 | `plot_facet_profile()`: an item rated by one rater always lies on the average line | run | fixed: average is `NA` where it follows from the rater's own value alone, with a message; help page; test |
| 5 | nit | R/facet_descriptives.R:612 | Numeric responses: unused categories at the ends of the scale are not counted, and this is not documented | run | fixed: documented under `response_var` |
| 6 | nit | R/facet_descriptives.R:117 | Observed combinations can show 100% for an incomplete design | run | fixed: "> 99%" and "< 1%"; test |
| 7 | nit | cran-comments.md:5 | TODO placeholders, and version 0.5.0 against 0.4.0.9007 in DESCRIPTION | read | open, release step |
| 8 | nit | R/facet_descriptives.R:674 | `plot_facet_profile()` draws the line across items the rater did not rate | read, plot data run | fixed: cells without ratings kept as `NA`, lines break; test |

## Important

1. **Merged cells in `pairs`.** `.facet_pairs()` uses
   `interaction(d$person, d$item)`, which pastes the labels with ".". Persons
   "1" and "1.1" with items "1", "1.1" and "2" gave 5 ratings per pair instead
   of 6, without a warning. Suggested fix: number the cells from the integer
   codes of person and item.
2. **"All levels are linked".** `link_text` looks at the persons only. With R1
   on i1-i2 and R2 on i3-i4 for the same 10 persons, the caption says that all
   raters are linked, while `facet_descriptives()` says "Not connected" and
   Missing links = 1. Suggested fix: a separate text when
   `des$deficiency > 0`, and the same condition in `@details`.
3. **Different items per rater.** `same_persons` uses the person x rater matrix
   only. The caption was `NULL` for the data in finding 2, although differences
   in category use can come from the items. Suggested fix: also check that all
   raters rated the same person x item combinations, and name items in the
   caption.
4. **Items rated by one rater.** The additive model estimates the effect of
   such an item from that rater alone, so `average` equals `deviation` whatever
   the ratings are (0.125 for both in the check). Suggested fix: `average = NA`
   for these items, and for raters that share no items with others, with a
   message and a sentence in the help page.

## Nits

5. **Category range.** The range is the observed minimum to maximum. If nobody
   used 5 on a 1-5 scale, `unused` is "none" and `pct_highest` is the percent
   of 4s. An ordered factor with all levels gives the right result. Suggested
   fix: say so under `response_var`.
6. **Rounding to 100%.** 2699 of 2700 ratings gave "Partly crossed, connected"
   and "100%". Suggested fix: "> 99%", and "< 1%" at the other end.
7. **cran-comments.md.** Already covered by the release steps in
   `dev/next-release-todo.md`.
8. **Line across unrated items.** Cells without ratings are dropped, so
   `geom_line()` joins the items on either side. Suggested fix: keep the cells
   with `NA` so that the line breaks.
