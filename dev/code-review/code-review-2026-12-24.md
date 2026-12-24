# Code review 2026-12-24 (/code-review medium)

Scope: uncommitted working tree on top of d99fe5c (0.4.0.9006), mainly
`plot_information()` and the link checks. Seven findings, all fixed 2026-12-24.
No CLAUDE.md rule was broken.

"Checked" says how the finding was checked: "run" = reproduced by running the
code, "read" = from reading the code and the diff only.

After the fixes the full test suite passed in the container. The new tests for
each finding failed on the old code. R CMD check gave Status: OK, run without
tests, examples, vignettes and the PDF manual. The tests use mocked draws: no
real `disc`, `cumulative`, `sratio` or `cratio` fit has been tried.

| # | Severity | File | Finding | Checked | Status |
|---|----------|------|---------|---------|--------|
| 1 | important | R/information_plot.R:157 | Models with estimated `disc` are accepted and give wrong information, SEM and reliability | run (mocked draws) | fixed: stops; shared `.has_disc()`, also used by `plot_icc()`; test |
| 2 | important | R/information_plot.R:285 | Plot fails when `xlim` contains no whole number | run | fixed: `pretty()` breaks with fewer than two whole numbers; test |
| 3 | important | R/information_plot.R:275 | Person distribution wrong or missing when `xlim` leaves out many or all persons | run | fixed: scaled to the peak of the whole distribution, left out below 0.5% of it; test |
| 4 | pre-existing | R/brms_plots.R:659 | `plot_targeting()`: category bands and axis label wrong for `cumulative`, `sratio` and `cratio` | read | fixed: stops for `panel = "categories"` (user decision); label names the link; test |
| 5 | pre-existing | R/person_parameters.R:306 | WLE, score table and `item_information` returned for models with estimated `disc` | read | fixed: `.non_rasch_reason()` covers `disc`; documented; test |
| 6 | nit | R/information_plot.R:233 | SEM unreliable, `Inf` or an error at very extreme locations | run | fixed: squared deviations; test |
| 7 | nit | R/brms_plots.R:660 | `panel = "thresholds"` stops for links it does not need a boundary formula for | read | fixed: stops only for `panel = "categories"`; NEWS and help page; test |

## Important

1. **Estimated discriminations in `plot_information()`.** `.non_rasch_reason()`
   checks family and link only, and the item information assumes disc = 1.
   With mocked draws where every disc was 3, the curve was the one for disc = 1,
   although information scales with disc^2. Suggested fix: stop for these
   models. `R/item_draws.R` (from line 244) already has the check and message
   used by `plot_icc()`. See also finding 5.
2. **`xlim` without a whole number.** The breaks are
   `seq(ceiling(l[1]), floor(l[2]), by = 1)`. `xlim = c(0.2, 0.8)` passes the
   input check, but printing stops with "wrong sign in 'by' argument".
   Suggested fix: use `pretty(l)` when there is no whole number in the range.
3. **Person distribution with a narrow `xlim`.** The density is scaled by its
   maximum inside the plotted range. A small tail is drawn at full height, and
   with no density in the range 0/0 gives no area, while the caption still
   describes all persons. Suggested fix: scale by the maximum over the full
   range, and leave out the area and its caption text when nothing is visible.

## Pre-existing

4. **Bands for the other ordinal families.** `link` is set to "logit" and the
   adjacent-category geometry is kept, but the caption says the bands show the
   most likely response, and the axis says "logit scale" also for probit. The
   bands are an open item in `dev/alternative-links-notes.md`; the label is not.
   Suggested fix: compute the bands from each family's probabilities, or stop
   for `panel = "categories"`. Take the label from the model's link.
5. **Estimated `disc` in `person_parameters()` and `item_parameters()`.** The
   sum score is not sufficient in these models, but no message is given.
   Suggested fix: treat an estimated `disc` as a reason in
   `.non_rasch_reason()`, which also solves finding 1.

## Nits

6. **Variance as E(X^2) - E(X)^2.** Precision is lost far from the thresholds.
   With two 4-category items the SEM was `Inf` at 38 logits but finite at -38.
   The review also got a quantile error from NaN at +/-36 with simulated draws.
   Suggested fix: `sum(p * (score - mean)^2)`.
7. **Link check before the panel type.** `panel = "thresholds"` draws no bands,
   but bernoulli("log") and bernoulli("identity") now stop there too. NEWS.md
   does not mention it. Suggested fix: stop only for `panel = "categories"`, or
   document the restriction.
