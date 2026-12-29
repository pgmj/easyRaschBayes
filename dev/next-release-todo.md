# Next release (after 0.4.0): small fixes

## Count labels in plot_bars() and plot_stackedbars() (noted 2026-11-09)

`plot_bars()` (R/data_plots.R, geom_text after geom_col):

1. Labels overlap when panels are narrow. "n = 217" has a fixed size at a
   fixed height (`text_y = 6`). With `ncol >= 2`, the left item-label strip
   takes about half of each panel, the bars get narrower than a three-digit
   label, and neighbouring labels overlap. Seen with phq9 (600 persons) at
   7 x 7 inches, both 9 items in 2-3 columns and 4 items in 2 columns.
2. Poor contrast. The text uses reversed magma (`viridis_option = "A"`,
   `direction = -1`) on viridis "D" bars, so pink/orange text sits on dark
   purple/blue. Bars below 6% leave the light text on the white background
   (q4 "n = 29" nearly invisible).
3. `viridis_option` and `viridis_end` change only the text colour. The fill
   uses `scale_fill_viridis_d()` with defaults.

`plot_stackedbars()`: orange labels are hard to read on the yellow segments.

Possible fixes (behaviour changes, so not in 0.4.0):

- labels just above each bar in dark grey, without "n = ", or
- labels inside the bars in black or white chosen by fill lightness, with
  `check_overlap = TRUE`
- one palette for fill and text, so `viridis_option` affects the whole plot

## CRAN release date in NEWS.md (decided 2026-12-16)

The pkgdown site is rebuilt before CRAN submission, so pkgdown's automatic
"CRAN release" date for the new version is missing on the release site
until the next release build. Convention: the latest release gets a
manual `CRAN release: YYYY-MM-DD` line under its NEWS.md heading (date
from the CRAN package page). At each release, add the line for the new
version and remove it from the previous one, which pkgdown then dates
automatically.

## brms 2.24.0 and the `stanli` backend (noted 2026-12-02)

brms 2.24.0 was released on 2026-12-02 and is installed in the container.
It adds `backend = "stanli"`, which needs no C++ toolchain or compilation
step (brms NEWS). The user reports a clear speed gain for brms. To do for
the next version: test `stanli` in the vignettes (fit time and identical
results against the current backend) and decide whether to use it there.

Setup (container and host done 2026-12-02): stanli itself is not on CRAN.
For the vignette update, show readers this setup code (brms >= 2.24.0
from CRAN first):

    install.packages("brms")   # needs brms >= 2.24.0
    install.packages("stanli", repos = "https://seantalts.r-universe.dev")
    library(stanli)
    stanli_install()   # downloads the prebuilt runtime from GitHub

and then fit with `brm(..., backend = "stanli")`.

Container: stanli 0.33.0.1, runtime v0.33.0 (linux-arm64) in
~/.cache/R/stanli. A one-parameter bernoulli fit with `backend = "stanli"`
ran in 0.35 s with no compilation. No Rasch model tested yet.

The same release adds `posterior_predict(output = "probability" / "pit" /
...)`, which could be relevant to `plot_calibration()` later. Not checked.

### stanli run-time comparison on the vignette hurdle PCM (2026-12-02)

Script `dev/stanli_benchmark_hpcm.R`: same data, formula, priors, chains,
iter and seed as the vignette, rstan then stanli. Timing is the wall time
of the whole `brm()` call, so rstan's compilation is included. The output
also splits off time outside the chains (wall minus slowest chain).
Results in `dev/results/stanli_benchmark_hpcm.rds`.

Container smoke test (200 iter, 2 chains, not for the vignette): rstan
136 s wall (58 s outside the chains, mostly compilation), stanli 50 s wall
(under 1 s outside the chains). An earlier smoke run gave 187 s and 27 s,
so container timings vary a lot. Posterior means agreed to about 0.03.

Host full run, 2026-12-02 (M4 Max, brms 2.24.0, 4 chains, 1000 warmup +
1000 sampling iterations each, one run per backend):

| backend | wall | outside chains | warmup per chain | sampling per chain |
|---|---|---|---|---|
| rstan  | 352 s | 53 s (compile) | 72, 72, 90, 260 s | 39-41 s |
| stanli |  69 s | under 1 s      | 41-46 s           | 22-24 s |

- stanli was 5.1 times faster in wall time in this run. Part of that is
  one slow rstan warmup chain (260 s). With rstan's typical chain (about
  112 s) plus compilation the rstan wall would be about 165 s, so a
  fair "usually" figure is 2-3 times faster. One run each, so no spread.
- Sampling alone is about 1.7 times faster with stanli (23 s vs 40 s per
  chain), and stanli has no 53 s compile step.
- Same posterior: across the 30 b_, sd_ and cor_ parameters, means differ
  by at most 0.009, at most 0.06 posterior SDs. Max Rhat 1.011 (rstan) and
  1.015 (stanli), min bulk ESS 454 and 402, no divergences in either.
- stanli printed "Informational Message ... lkj_corr_cholesky_lpdf: Random
  variable[2] is 0" lines from all four chains during warmup. These are the
  usual sporadic early-warmup rejections for the correlation matrix; rstan
  did not print them with refresh = 0. They can be silenced with
  `show_messages = FALSE` in `brm()`: brms passes extra arguments on to
  `stanli::sample_model()`. Checked in the container 2026-12-02 (hurdle
  PCM, 2 chains, 200 iter): 6 notices with TRUE, none with FALSE. The
  option also drops other sampler notices and anything the model prints,
  but brms's own warnings (divergences, Rhat, ESS) still appear.

Vignette prose (draft, for the "Fitting the hurdle PCM" section, next to
the setup code above): on a laptop (Apple M4 Max) the hurdle PCM took
about 6 minutes with the default backend, including about 1 minute of
compilation, and about 1 minute with `backend = "stanli"`, with the same
estimates. Timings depend on the computer and vary between runs.

## Done 2026-12-16

- Count labels: `plot_bars()` puts counts (no "n = ") just above each bar
  in grey20, `viridis_option`/`viridis_end` set the fill (defaults "D"/1,
  same bars as before), `text_y` deprecated with a warning.
  `plot_stackedbars()` text is black or white by WCAG contrast with each
  segment when `text_color = NULL` (new default). Tests in
  tests/testthat/test-data-plots.R.
- brms: DESCRIPTION requires brms >= 2.24.0. CRAN 2.24.0 fits the hurdle
  PCM (container check, rstan and stanli). Patched-branch text removed
  from the hpcm vignette, ?hurdle_acat, README, fit-vignette-models.R.
- stanli: PCM vignette "A faster backend (optional)" with install and
  usage code, the same in the hurdle vignette (standalone, hurdle example,
  notes that hurdle_acat() works with stanli), README pointer. Vignette
  fits stay on rstan. Prose added to .Rmd.orig and the knitted .Rmd.
- Re-knit pending on the host (plot_stackedbars figures in both vignettes).

## Release preparation 2026-12-25

- R CMD check --as-cran on 0.4.0.9007 in the container (no CRAN incoming
  checks, no pdflatex): tests and all examples passed. One package warning,
  `bayesplot` used in a test but not declared: added to Suggests. `priorsense`
  is left out of Suggests, since only the .Rmd.orig calls it.
- Real `cumulative`, `sratio`, `cratio`, acat probit, acat `disc` and cloglog
  fits tried (200 persons, 5 items): the link checks behave as intended.
- NEWS regrouped and shortened, README and cran-comments updated.
- MFRM vignette: section "Rater x criterion bias" with
  `interaction_statistic()`. It has its own seed and restores the previous one,
  so the later sections are unchanged. Knitted in the container.
- Remaining: version number and NEWS release date, full check on the host with
  the PDF manual, R-hub, win-devel, results in cran-comments.md.
- Vignette figures compressed with tinyimg (lossy = 1), also done at the end of
  vignettes/precompile.R. Tarball 7.0 -> 3.6 MB.
- dif_statistic() example cut to one partial credit model with uniform DIF
  (CPU time 465 -> 170 s). Optional later: one model instead of two in the
  infit, restscore, q3, item/person parameter and targeting examples.

Container check with the old and new band on the same fits (cells and seeds of
`dev/dif_covariate_sim.R`):

| Model, data | Datasets | Points outside, old | new | Items with any point outside, old | new |
|---|---|---|---|---|---|
| Linear DIF model, no DIF | 24 | 0.2% | 4.7% | 2.6% | 26% |
| Linear DIF model, curved DIF: the DIF item | 24 | 21% | 64% | 79% | 100% |
| Linear DIF model, curved DIF: the other items | 24 | 0.9% | 8.3% | 7.7% | 30% |
| Model without DIF, no DIF | 20 | 2.6% | 7.1% | 16% | 34% |

The band now has its nominal pointwise coverage for the linear DIF model and is
about 40% narrower. The price is that a curve leaves the band somewhere more
often without DIF, as expected for a pointwise band: at least one of the 8
items did so in 88% of the 24 datasets without DIF (linear DIF model).
Therefore the band was made simultaneous (user, 2026-12-26): `.curve_band()`
gives mean -/+ c SD at each covariate value, with c the 95% quantile over
the simulated curves of the largest standardised distance from their mean. 95%
of an item's simulated curves then lie entirely within its band. There is no
adjustment over items.
In the last row the data have impact, which the model without
the covariate does not include. That may explain a value above 5%, not checked.

Host run done 2026-12-26 (`dev/dif_covariate_band_sim.R`, the same 1200
datasets, 0 failed, 237 min on 3 cores). Items without DIF with a curve
outside, over the four cells where the linear DIF model is right: 5.6% (SE 0.3)
with the final band, 25.1% corrected and pointwise, 3.2% with the first band.
At least one of 8 items: 31-36% of datasets. Curved DIF found in 81.5% (first
band 79.0%). With curved impact or curved DIF in another item, 7% of the items.
The rates are in `?plot_residual_covariate`, the PCM vignette source and
`dev/dif-covariate-study.qmd`.

Remaining:

- Host: install the package, knit the PCM vignette (new figure) and render
  `dev/dif-covariate-study.qmd`.

Done 2026-12-26: `\%` replaced by `%` in the roxygen text of `dif_statistic()` and
`plot_residual_covariate()`. With markdown on, it became `\\%` in the Rd files and
the rest of the line was missing in the help.

## Rhat in the DIF simulations (2026-12-26)

Max Rhat was above 1.01 in nearly all fits (study with groups: 4 chains x 500
draws, highest 1.05 with fixed effects; covariate study: 2 x 500, highest
1.06). It is the largest of more than 400 Rhat values, mostly persons.

- With independent draws, the largest of 430 Rhat values is already 1.008 to
  1.014 for 2 x 500 draws and 1.005 to 1.007 for 4 x 500 (6 simulated sets).
- Four of the covariate datasets with the highest Rhat (1.057-1.060) refitted
  with the same settings: max Rhat 1.018-1.030, in a person parameter each
  time. Rhat of the anchored DIF at most 1.013 with bulk ESS above 1000. The
  impact had Rhat at most 1.006 and ESS 216-329.
- One of them (null, rep 11) with 4 x 2000 draws: max Rhat 1.003, anchored
  DIF ESS above 12000, impact ESS 2440.
- DIF estimates differed by at most 0.02 logits from the saved ones (common
  anchor), but in two of the four datasets another item became the Gini
  anchor. With nearly equal criteria, simulation noise decides the anchor.
- The highest values with random slopes (1.18) were not reproduced: the
  worst dataset with n = 400 and 6 items gave 1.013 and 1 divergence.

## WLE with several raters per person (2026-12-26)

- `person_parameters()` compared a sum over all raters with a WLE table that has
  each item once: 114 of 150 WLEs were `NA` in the vignette's rating scale
  models and the others were wrong. With several responses per person and item,
  `wle` and `wle_se` are now `NA`, `score_table` is `NULL`, and
  `plot_targeting(person_estimate = "wle")` stops. Tests in `test-link-check.R`.
- MFRM vignette: subsection "When the raters affect the person scores", citing
  Koçak (2026). Text only, added to the .Rmd.orig and the knitted .Rmd.
- Open: with one rater per person there are no repeated responses, so WLEs are
  still returned, and they ignore the rater's severity. A `facet_var` argument
  with WLEs per item x rater cell would solve both cases, except for models
  with a halo term.

## MFRM references and shared persons (2026-12-26)

- MFRM vignette cites Robitzsch & Steinfeld (2018), Wind & Jones (2019),
  Casabianca et al. (2023) and Wind & Ge (2021), all read in full text
  (`articles/MFRM/`). Text only, in the .Rmd.orig and the knitted .Rmd.
  Also cited in help pages: Robitzsch & Steinfeld in `person_parameters()`,
  Wind & Jones in `infit_statistic()`, Wind & Ge in `interaction_statistic()`.
- Robitzsch & Steinfeld (2018, p. 115): with random person x rater effects
  there is no unique WLE, only the EAP. A later `facet_var` WLE should
  therefore not cover halo models.
- `interaction_statistic(interaction = "group")`: new columns
  `n_reference_shared` and `n_focal_shared`, and a message when fewer than
  half of the persons are rated by several raters. Before, it stopped only when
  no person was. Tests in `test-interaction.R`.
