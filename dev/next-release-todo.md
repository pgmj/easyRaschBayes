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
