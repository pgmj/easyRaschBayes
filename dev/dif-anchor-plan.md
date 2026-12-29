# DIF anchoring in dif_statistic(): plan

Started 2026-12-06. Background: easyRasch2's RMdifAnchor() and its three
studies (easyRasch2/dev/dif_anchor_tests.qmd, rasch_book chapter
dif-anchor-tests.qmd). Study 1 found that the centred anchor (DIF relative
to the average item) flags DIF-free items at rates up to .87 under
unbalanced DIF (n = 600, 10 items x 4 categories, 0.6 logits).

## Current state

All three DIF types in `dif_statistic()` (R/brms_dif.R) use the centred
definition:

- dichotomous and polytomous uniform: fixed group effect (impact) plus
  item random slopes `(0 + g | item)` with a mean-zero normal prior;
- non-uniform: per draw, threshold differences centred on their mean over
  items.

Only impact + DIF_i is identified by the likelihood. A normal (L2) prior
on the DIF effects puts the split where the DIF effects average zero, so
the mean DIF of a set of same-direction DIF items moves into the impact
and DIF-free items shift the opposite way. (This last step is my
reasoning, not a published result.)

Flag rule: "DIF likely" needs only the credible interval to exclude 0, so
the ROPE does not protect against small artificial shifts with large n.

## Agreed with the user 2026-12-06

1. Anchor-free spacing contrasts for `dif_type = "non-uniform"`: per draw,
   difference between groups in the distance between adjacent thresholds.
   Counterpart of RMdifAnchor `level = "spacing"`. Post-processing of the
   existing draws.
2. User-specified anchor items, `anchor_items = c(...)`: per draw, shift
   c = mean DIF of the anchor items, DIF' = DIF - c, impact' = impact + c.
   Post-processing, works for all three DIF types.
3. Explore a Gini anchor per draw (Strobl et al., 2021): per draw, the
   shift that makes the DIF vector sparsest. Carries anchor uncertainty
   into the DIF posterior. Needs a simulation before it can be a default.
4. Explore shrinkage priors on the DIF effects (below).

Not ported: the forward (MTT) anchor, which is built on repeated
significance tests and random tie-breaks.

## Shrinkage priors: notes from the papers (articles/bayes/priors/)

Read: Piironen & Vehtari (2017, regularized horseshoe), Kallioinen et al.
(2023, priorsense), Yanchenko et al. (2025, R2D2 for GLMMs), Zhang et al.
(2022, R2D2), Yanchenko et al. (2026, group R2D2, skimmed). Not read:
Aguilar & Bürkner (2025, correlated predictors), Griffin & Brown (2017,
heredity in interactions), Koch et al. (2020, causal confounder
selection). None of them is about DIF.

- Idea: a sparsity prior on the DIF effects, with impact as its own
  parameter under a normal prior, makes "most items are DIF-free" part of
  the model. The posterior then prefers the split of impact + DIF_i that
  leaves most DIF effects near zero, a soft version of an anchor chosen
  from the data, where the normal prior gives the mean. (My reasoning.)
- Regularized horseshoe (P&V eq. 2.8): beta_j ~ N(0, tau^2 lambda~_j^2),
  lambda_j ~ C+(0, 1), with a slab of width c that caps the largest
  effects. c^2 ~ Inv-Gamma(nu/2, nu s^2/2) gives a Student-t_nu(0, s^2)
  slab (eq. 2.11). For DIF, s states the largest DIF we expect (perhaps
  1-2 logits).
- Global scale (P&V eq. 3.12): tau0 = p0 / (D - p0) * sigma / sqrt(n),
  with p0 the prior guess of the number of DIF items, D the number of
  items. For a logistic model the pseudo variance is 1 / (mu (1 - mu)),
  4 at mu = .5 (P&V Table 1). The acat family is not in their table, so
  the binary value is an approximation.
- Which n: eq. 3.12 assumes unit-variance covariates. A DIF dummy is
  nonzero only for the focal group's responses to one item, so the
  information per coefficient comes from about n_focal responses, not from
  all rows. brms's `par_ratio` uses the total number of rows, which would
  shrink harder than intended. Set `scale_global` directly from n_focal.
  To be checked against the prior on m_eff by simulation from the prior
  (P&V Sec. 3.4 suggests drawing m_eff when no closed form applies).
- P&V Sec. 2.4: the original horseshoe gives funnel-shaped posteriors and
  divergences; the regularized version and a non-centred form help.
- Strobl et al. (2021): when a majority of items share the same DIF,
  treating them as the reference is equally valid. With a sparsity prior
  this can show up as a bimodal posterior for the impact (two sparse
  solutions), with sampling problems. A design cell is needed for it.
- R2D2 (Zhang 2022, Yanchenko 2025) puts the prior on model R^2. In a
  Rasch model R^2 is dominated by person and item variance, so a prior on
  R^2 says little about how many items have DIF. Lower priority. Group
  R2D2 (Yanchenko 2026) groups covariates, which could fit thresholds
  within items for non-uniform DIF, but it is for linear models only.
- priorsense (Kallioinen 2023) power-scales the prior and likelihood. Can
  report whether DIF conclusions depend on the horseshoe settings
  (diagnostic threshold 0.05). It works with brms fits.

## brms feasibility (container, stancode only, brms 2.24.0, 2026-12-06)

Works:

    bf(response | thres(gr = item) ~ imp + dif,
       imp ~ 0 + g + (1 | id),
       dif ~ 0 + dif1 + ... + difK, nl = TRUE)
    prior(horseshoe(...), class = "b", nlpar = "dif") +
      prior(normal(0, 3), class = "b", nlpar = "imp")

Also works: `R2D2()` on the dif nlpar, and student-t DIF random slopes
`(0 + g | gr(item, dist = "student"))` in the current linear formula.
Fails: horseshoe on all `b` with a coefficient-specific prior on `g`
("Defining separate priors for single coefficients ... is not allowed when
using special priors for the whole class"). Not yet checked: that the nl
acat model samples well, the hurdle model, and non-uniform DIF with a
shrinkage prior.

The student-t random slopes are a cheap middle option: heavier tails than
the normal, so DIF items pull the impact less, with no new model form.

## Order

1. Spacing contrasts and `anchor_items` (no simulation needed).
2. Prototype in dev/: Gini anchor per draw, horseshoe model, student-t
   slopes. Smoke test on one simulated dataset with unbalanced DIF.
3. Simulation (needs the user's yes, host run): null and unbalanced DIF,
   comparing centred, Gini per draw, true anchor, horseshoe, student-t on
   false flags ("DIF likely" and "DIF detected") and power.
4. Decide the default.

## Log

- 2026-12-06: plan written after reading the papers and the brms check.
- 2026-12-06: step 1 implemented (uncommitted). `anchor_items` argument
  (post-processing, `.apply_dif_anchor()`), `spacing` + `spacing_draws`
  for non-uniform DIF (in `.extract_dif_threshold()`), flag logic moved to
  `.summarise_dif_draws()` (same output as before), `anchor` column,
  "Anchor" flag for a single anchor item, plot subtitle names the anchor.
  Help text: identification section rewritten, Wang (2004) added. NEWS.
  Tests: 6 new (31 pass in test-dif.R).
  Smoke test (container, stanli, 400 persons, 6 items x 3 categories, DIF
  +0.8 on I1-I2, impact 0.3, one dataset, 2 chains x 800 iter):
  centred: impact 0.65, I1/I2 DIF 0.38/0.35, clean items -0.06 to -0.26,
  all "Inconclusive" or "Negligible". Anchor I3-I6: impact 0.48 (95% CI
  .22-.74), I1/I2 0.54/0.51 "DIF likely", clean items -0.10 to 0.10.
  Non-uniform with the same anchor: impact 0.43, I1 thresholds 1.01/0.61,
  I2 0.25/0.88, spacing contrasts all "Inconclusive" (none simulated).
  The refit keeps the baseline fit's backend (update.brmsfit).
- Limitation found in the smoke test: in the uniform and dichotomous
  models the DIF effects are random slopes, shrunk towards their mean of
  zero, which is the mean of all items. Re-anchoring afterwards moves the
  split but does not undo that shrinkage, so DIF items stay pulled
  towards the others (I1/I2 0.54/0.51 against a true 0.8, impact 0.48
  against 0.3; one dataset, so partly noise). The non-uniform model has no
  shrinkage. This is a reason to look at step 2 (horseshoe or student-t),
  where the prior itself centres on the DIF-free items. Note in the help?
  Not yet: wait for the simulation.
- 2026-12-06: step 2 prototype, dev/dif_anchor_proto/proto.R, results in
  proto_smoke.rds (container, stanli, 4 chains x 1000 iter, ONE dataset
  per scenario, so differences are partly noise). 400 persons, 6 items x
  3 categories. Unbalanced: I1, I2 +0.8, impact 0.3. Null: no DIF.
  In the null data every method gives impact 0.40-0.45, so this sample's
  own impact is about 0.4, not 0.3.
  Unbalanced, estimates for I1/I2 and range for the clean items I3-I6:
  | method | impact | I1 / I2 | clean items | flags I1/I2 |
  | mean of all items | 0.62 | 0.42 / 0.35 | -0.28 to -0.11 | Inconclusive |
  | true anchor (I3-I6) | 0.42 | 0.62 / 0.55 | -0.08 to 0.09 | DIF likely |
  | Gini per draw | 0.42 | 0.62 / 0.55 | -0.08 to 0.09 | Inconclusive |
  | Gini on means (I3) | 0.40 | 0.64 / 0.57 | -0.06 to 0.11 | DIF likely |
  | horseshoe (p0 = 1) | 0.47 | 0.52 / 0.42 | -0.08 to 0.00 | Inconclusive |
  | student-t slopes | 0.60 | 0.42 / 0.36 | -0.26 to -0.10 | Inconclusive |
  Null: all items "Negligible" with every method; horseshoe intervals
  narrowest.
  Findings:
  * Gini per draw picks a clean item in 94% of draws (I1 2.7%, I2 3.5%)
    and gets the point estimates right, but each item is the anchor in
    some draws, where its DIF is exactly 0. That point mass puts the
    2.5% quantile of I1 and I2 at 0.000 and blocks the flag. Selecting a
    single item per draw is a design problem, not noise. Candidate fix:
    a robust centre per draw that is not a single item, e.g. the median
    item DIF (breakdown 50%), or the mean of the items closest to the
    Gini anchor point.
  * Gini on the posterior means = anchor_items with one item. Works here,
    but one item's noise moves every other item (clean items' intervals
    wider than with the true anchor).
  * Horseshoe anchors well (clean items near 0, narrow) but shrinks the
    DIF items too (0.52/0.42 against 0.62/0.55 with the true anchor), so
    I1/I2 are not flagged at n = 400. p0 = 1 was below the true 2.
    Needs tuning of p0 and the slab, and power checks at larger n.
    0 divergences (adapt_delta 0.95), about twice the fit time.
  * Student-t slopes changed nothing: with 6 items the tails cannot be
    learned. Drop.
  Divergences: normal slopes 2, student-t 1-3 (default adapt_delta).
- 2026-12-06: step 2 round 2, dev/dif_anchor_proto/proto2.R, results in
  proto2_smoke.rds (container, stanli, ONE dataset per scenario). Median
  anchor per draw added, student-t dropped, horseshoe p0 = 1 and 2 with
  slab scale 2. Datasets: unbalanced n = 400 (same as round 1),
  unbalanced n = 1000, null n = 1000. In the n = 1000 unbalanced data the
  true-anchor estimates are I1 0.58, I2 1.03 (truth 0.8 both), so this
  sample's DIF is uneven.
  Unbalanced n = 1000: true anchor impact 0.25, clean items -0.09 to
  0.09. Median per draw 0.34, clean -0.18 to -0.01, I1/I2 0.49/0.94,
  flags as true anchor. Horseshoe (either p0) 0.27-0.28, clean -0.08 to
  0.02, I1/I2 0.51-0.53/1.02-1.03, flags as true anchor. Gini per draw
  0.22, flags as true anchor (no point-mass problem at this n). Gini on
  means (I5) 0.16. Mean of all items 0.51, clean -0.35 to -0.18, but
  "Inconclusive", since the DIF slope SD grows and every interval is
  about 1.1 wide (true anchor 0.33).
  Unbalanced n = 400: median per draw and Gini on means flag I1/I2 as
  "DIF likely" like the true anchor. Horseshoe (both p0) and Gini per draw
  do not (lower limits at 0).
  Null n = 1000: every method "Negligible" for all items, impact 0.30;
  horseshoe intervals narrowest (0.14-0.18 against 0.24).
  Findings:
  * Median per draw is the best simple candidate so far: no refit, no
    tuning, flags like the true anchor in both datasets. It is biased
    when the DIF items sit in the middle of the sorted values: with 2 of
    6 items at +DIF the median is the mean of the 3rd and 4th values,
    which includes the largest clean item, so clean items move to about
    -0.1 and DIF is understated by about the same.
  * Horseshoe: p0 = 1 or 2 made little difference. Good anchoring and
    narrow intervals for clean items, but at n = 400 the DIF items are
    shrunk below the flag. 2-4 times the fit time of the normal-slopes
    model at n = 1000 (139 s against 32 s per chain), 1-6 divergences
    even at adapt_delta 0.95.
  * The current default's main problem in these data is bias and lost
    power, not false flags: the inflated DIF SD keeps clean items
    "Inconclusive". Study 1 of easyRasch2 had false flags with fixed
    effects. The simulation should count both.
- 2026-12-06: step 2 round 3, dev/dif_anchor_proto/proto3.R, results in
  proto3_smoke.rds (container, stanli, same two unbalanced datasets as
  round 2). Fixed-effects uniform DIF: item x group dummies for all items,
  normal(0, 1), impact normal(0, 2). Anchors applied per draw to both
  models: mean of all items (exact, per draw), true anchor, median per
  draw, Gini on posterior means.
  | n | model | true anchor I1/I2 | median I1/I2 | impact (true anchor) | time/chain | div |
  | 400 | random slopes | 0.62 / 0.55 | 0.52 / 0.45 | 0.42 | 7 s | 2 |
  | 400 | fixed effects | 0.75 / 0.66 | 0.64 / 0.55 | 0.39 | 11 s | 0 |
  | 1000 | random slopes | 0.58 / 1.03 | 0.49 / 0.94 | 0.25 | 32 s | 0 |
  | 1000 | fixed effects | 0.61 / 1.08 | 0.51 / 0.98 | 0.23 | 73 s | 0 |
  Fixed effects removes part of the shrinkage at n = 400 (about +0.12),
  little at n = 1000, costs 1.6-2.3 times the fit time, no divergences.
  Flags for I1/I2 and for the clean items are the same under both models
  for the true anchor, median and Gini on means.
- CORRECTION to round 2: "mean of all items" there was dif_statistic()'s
  raw random-slope draws, which are centred only through the prior. Their
  intervals carry the unresolved impact/DIF trade-off and were about 1.1
  wide. Centred exactly per draw (round 3), the intervals are 0.36-0.54
  wide and DIF-free items ARE flagged: "DIF likely" for 3 of 4 (random
  slopes) and 4 of 4 (fixed) at n = 1000, 1 of 4 at n = 400. So the
  default does give false flags when centred exactly, as in easyRasch2's
  Study 1. The current dif_statistic() output avoids them only because its
  intervals are inflated, which also costs power. The round-2 sentence
  "the default's main problem is bias and lost power, not false flags" is
  wrong. The anchor_items code in dif_statistic() already centres
  exactly, so it is not affected.
- 2026-12-06: simulation script dev/dif_anchor_sim.R written (step 3):
  null / unbalanced / balanced (2 DIF items, 0.8), n = 400 / 800,
  6 / 10 items, 3 categories, impact 0.3, 100 reps per cell. Both DIF
  models (random slopes, fixed effects) per dataset, anchors mean / true /
  median / gini (on means), stanli, 4 chains x 1000 iter, one core per job.
  Current default and horseshoe dropped from the comparison (user,
  2026-12-06); the mean of all items stays as a free reference row.
  Smoke test (container, 1 rep per cell, 4 workers, 18 min wall): all 12
  ok. Single-core fit time for one rep of all 12 cells: 3615 s, so 100
  reps = about 100 core-hours at container speed, about 10 h on 10 host
  workers if a host core is as fast (likely less). n = 800 with 10 items
  is 47% of it. Divergences: random slopes 2-10 in 3 of 12 fits (null and
  balanced n = 800 k = 6, null n = 400 k = 6), fixed effects 0. Max Rhat
  1.03, min bulk ESS 210.
- 2026-12-06: adapt_delta 0.95 for both models in dev/dif_anchor_sim.R
  (user asked; random slopes had 2-10 divergences in 3 of 12 smoke fits,
  mostly null cells where the DIF SD goes towards 0). Same setting for
  both models so the fit-time comparison is fair. dif_statistic() itself
  still uses the brms default 0.8; revisit if the run shows divergences
  with random slopes at 0.95.
- 2026-12-06: adapt_delta check on the worst smoke fit (random slopes,
  null n = 800 k = 6, same data and seed, 4 chains): 0.80 -> 10
  divergences, 29 s; 0.90 -> 2, 31 s; 0.95 -> 0, 43 s. One dataset, one
  run each. Set to 0.9 in dev/dif_anchor_sim.R (user's suggestion): most
  of the gain at about 7% extra time. Divergences stay recorded per fit.
- 2026-12-14: the host run of 2026-12-09 (10 workers) crashed at once:
  `parallel::mclapply()` forks, and macOS's objc fork-safety check killed
  every child, so no replications were saved (dev/results/dif_anchor_sim.log).
  dev/dif_anchor_sim.R now uses a PSOCK cluster (`makePSOCKcluster()`,
  `parLapplyLB(chunk.size = 1)`): each worker runs `load_all()` + brms and
  gets the script's objects by `clusterExport()`, progress lines go to the
  log through `outfile = ""`. Workers are set with `--cores=N` (NCORES env
  still works). Container check in a scratch copy, `SMOKE=1 --cores=2`, 11
  saved smoke reps skipped and one refitted (null n400 k6): 12 ok, both
  fits 0 divergences, max Rhat 1.02, estimates within 0.008 of the saved
  rep and the same flags. Host command in the script header.
- 2026-12-15: host run stopped by the user at 914 of 1200 replications
  (75-77 per cell, all files readable). Preliminary summary (container,
  script in the session scratchpad, not kept; anchors per the script):
  * Unbalanced DIF, Type I error rate of DIF-free items (CI excludes 0),
    true / mean / median / gini anchor, %:
    n400 k6  fixed 5.5/45.8/14.0/2.0, slopes 3.2/36.7/12.3/2.0;
    n400 k10 fixed 3.7/17.9/4.7/1.3,  slopes 2.9/11.0/4.1/1.1;
    n800 k6  fixed 3.0/73.0/13.8/1.3, slopes 2.6/69.7/12.5/0.7;
    n800 k10 fixed 4.7/31.3/5.2/1.0,  slopes 3.3/24.8/4.0/0.7.
    Monte Carlo SEs 0.3-2.2 percentage points.
  * Gini picked a DIF item in 1 of 77 replications (n400 k6), never
    elsewhere. Power with gini 92-100% (slopes 90-100%).
  * Null and balanced: all anchors 0-6.6%; slopes near 0% in the null
    (shrinkage of the DIF SD), fixed 3-6.6%.
  * DIF-item bias with the true anchor: slopes -0.05 to -0.15 logits,
    fixed -0.02 to +0.02. Impact with mean anchor under unbalanced DIF
    +0.14 to +0.26.
  * Diagnostics: slopes had divergences in 22% of fits (max 231), fixed
    none. Max Rhat > 1.01 in 99% of fits for both (max over all
    parameters, persons included); min bulk ESS 15 (slopes), 83 (fixed).
    Median fit time fixed/slopes 1.3-1.7x.
  * Impact interval coverage with the true anchor 84-97%, lowest in
    balanced n400 (84-87%); gini 95-100%. Not yet understood.
- 2026-12-16: run finished on the host (restarted 2026-12-15 on 4 workers),
  1200 of 1200 ok, 0 errors; dev/results/dif_anchor_sim.rds + _20261216.
  Full results match the preliminary ones within Monte Carlo error.
  Unbalanced DIF, Type I error rate true / mean / median / gini, %:
    n400 k6  fixed 4.5/46.0/13.8/1.8, slopes 2.8/37.8/11.5/1.5;
    n400 k10 fixed 4.0/18.4/4.5/1.3,  slopes 3.1/11.4/3.8/1.0;
    n800 k6  fixed 4.3/71.8/14.8/2.0, slopes 3.8/69.3/13.8/0.5;
    n800 k10 fixed 4.6/32.0/5.9/1.1,  slopes 3.5/25.4/4.8/0.6.
  Gini picked a DIF item in 1% of replications (n400 k6), else never;
  power with gini 89-100%. Slopes: divergences in 22% of fits, DIF-item
  bias -0.06 to -0.14 with the true anchor; fixed: none, -0.01 to +0.02.
  Total 85 core-hours fixed, 56 slopes. Impact coverage (true anchor;
  mean in the null) 86-89% in balanced n400 and 87-88% in null n800 k10,
  92-98% elsewhere: still not understood.
- 2026-12-16: impact coverage check (container, saved results only, no
  refits; scripts impact_cov.R / impact_cov2.R in the session scratchpad,
  not kept). Reference anchor = true (mean in the null), fixed model.
  * Bias is 0.00-0.03 in every cell; the low coverage comes from spread.
  * The impact error tracks the realised difference between the groups'
    simulated theta means, dhat (rebuilt from each replication's seed as in
    sim_pcm()): cor(error, dhat - 0.3) = 0.65-0.92.
  * SD of dhat over the 100 replications / theory sqrt(4/n), per cell:
    balanced n400 k6 1.26, null n800 k10 1.18, balanced n400 k10 1.16,
    the other nine 0.92-1.09. These three are exactly the low-coverage
    cells (86-88%); the other nine cover 92-98%, mean 94.9%.
  * Seed scheme checked: 1000 other blocks of 100 seeds (cell_id 13-1012,
    n = 400) give a ratio distribution matching chi-square(99) (2.5/97.5%
    quantiles 0.865/1.149 vs theory 0.861/1.139). So the seeds are fine
    and the three cells drew unusually spread person samples by chance
    (1.26 is beyond all 1000 blocks; rare, but the same draws feed both
    models and every anchor, so it is one chance event per cell).
  * Conclusion: no sign of a model or interval problem in the impact.
    For the chapter: report coverage with this explanation, or add
    replications to the three cells.
- 2026-12-16: compared with easyRasch2's anchor study (dev/dif_anchor_tests.qmd
  there, Study 1; rasch_book chapters/dif-anchor-tests.qmd). Same direction
  for Gini: below the true anchor's error rate and lower power, here
  Type I 0.2-2.5% vs true 2.8-5.5%, power at n400 87.5-98% vs 94.5-99%,
  impact coverage 95-100%. Gini looks better here because (1) forward was
  not in this comparison (not ported), (2) per-item rates with uncorrected
  95% intervals instead of single-step FWER, (3) DIF 0.8 instead of 0.6
  and 200/400 per group, so power is near the ceiling and Gini's cost is
  small, (4) Gini picked a DIF item in 1% (easyRasch2 constant arm: up to
  8.4%). Open: whether a Bayesian forward-type anchor would beat Gini.
- 2026-12-16: decisions (user). (1) New argument `anchor = c("gini",
  "mean")`; naming items in `anchor_items` overrides it. (2) Uniform DIF
  (and dichotomous) moves from random slopes to fixed item x group effects,
  in the same release as Gini. (3) Non-uniform Gini gets its own smaller
  simulation, full 6-cell design: dev/dif_anchor_nu_sim.R. Null / shift
  (both thresholds of I1, I2 +0.8) / onethr (first threshold of I1, I2
  +0.8, item mean 0.4, spacing +0.8) x 6 and 10 items, n = 400, 100
  replications, one fit per dataset (the current non-uniform model, brms
  default priors). Anchors mean / true / gini (Gini on the posterior means
  of the item mean DIF), flags at threshold and item level, plus the
  spacing contrasts. Uses the package's .extract_dif_threshold() and
  .apply_dif_anchor(). Output gitignored. Open: few items and ties (2
  items -> mean anchor with a message?).
- 2026-12-16: smoke test of dev/dif_anchor_nu_sim.R (container, 4 workers,
  1 rep per cell): 6 ok, 0 divergences, max Rhat 1.009-1.013, min bulk ESS
  404-501, fit 28 s (6 items) and 42-52 s (10 items). Full run about 600 x
  40 s = 7 core-hours, under an hour on 10 cores. In the onethr k10 rep
  Gini picked I01, a DIF item (item mean DIF 0.4): the case the run is for.
- 2026-12-16: non-uniform simulation done on the host, 600/600 ok
  (dev/results/dif_anchor_nu_sim.rds). Analysis script in the session
  scratchpad (nu_analysis.R); flagged = 95% interval excludes 0. No
  divergences; max Rhat > 1.01 in 83-86% of fits (max 1.03), min bulk ESS
  193. Type I error rate / power, %, true / mean / gini:
  | cell | item level T1 | item power | threshold T1 | threshold power |
  | null k6 | - / 4.2 / 2.3 | | - / 4.4 / 3.8 | |
  | null k10 | - / 5.1 / 2.4 | | - / 4.4 / 3.2 | |
  | shift k6 | 6.8 / 46.5 / 2.0 | 94.0 / 81.5 / 87.5 | 4.3 / 17.4 / 3.3 | 64.5 / 40.5 / 60.8 |
  | shift k10 | 4.5 / 20.6 / 2.0 | 95.5 / 89.0 / 89.5 | 5.2 / 9.5 / 3.2 | 65.8 / 54.5 / 62.3 |
  | onethr k6 | 4.3 / 18.5 / 3.8 | 50.0 / 36.5 / 40.0 | 4.0 / 7.4 / 4.9 | 58.0 / 48.0 / 51.0 |
  | onethr k10 | 4.9 / 8.1 / 2.9 | 43.0 / 33.5 / 31.5 | 5.4 / 6.8 / 4.1 | 47.5 / 40.5 / 44.0 |
  Gini T1 includes the anchor item (never flagged at item level);
  without it 2.2-4.3%. Gini picked a DIF item: shift 3% (k6) / 0%,
  onethr 15% (k6) / 6% (k10). Impact coverage gini 91-100%, true 91-96%,
  mean 52-95%. Spacing contrasts: Type I 3.3-5.9%, power 42% (k6) / 35%
  (k10) for a spacing change of 0.8. Conclusion: Gini behaves as in the
  uniform run (below the nominal rate, some power lost: item level 6-11.5
  percentage points below the true anchor, threshold level 3.5-7); wrong
  picks when only one threshold has DIF cost power, not false flags. Mean
  anchor fails as before. Supports Gini as the default for non-uniform DIF.
- 2026-12-16: implemented (user's go-ahead, 2-item rule as proposed).
  * dif_statistic(): new `anchor = c("gini", "mean")`; `anchor_items`
    overrides it (anchor = "items"). Gini with < 3 items -> "mean" with a
    message. All anchors go through .apply_dif_anchor(): first centred on
    all items (the criterion table then reads as DIF relative to the
    average item), then moved to the anchor.
  * Uniform and dichotomous DIF: fixed item x group indicators
    (difitem1..K, named by index so brms does not rename them) plus the
    focal indicator, priors normal(0, 1) / normal(0, 2) set per coef, so a
    baseline `class = "b"` prior on other terms is not overwritten. A
    user `prior` in `...` comes first and wins on duplicates. The
    dichotomous model now keeps the baseline right-hand side (it was
    rebuilt as `1 + group + (1 + group | item) + (1 | id)`).
    .extract_dif_slopes() replaced by .extract_dif_fixed().
  * New check before fitting: every item needs responses in both groups.
  * Borrowed from easyRasch2::RMdifAnchor(): the criterion table
    (`anchor_criterion`: item, dif, gini) and the criterion plot
    (`anchor_plot`, same layout, marks and caption idea), the anchor in
    the plot subtitle ("Anchor: I4 (Gini)"), the Details text on the
    Gini assumption and its conservativeness, and .gini_index(). Bayes
    addition: `gini_pick_percentage`, how often each item has the
    highest criterion across posterior draws (the counterpart of
    RMdifAnchor's forward inclusion frequency). Not borrowed: NA DIF for
    the untested anchor (kept 0 + flag "Anchor", as before in this
    package), forward anchor.
  * Tests: fixed extractor, Gini index/rows, criterion table, item means,
    formula for uniform and dichotomous DIF via a brmsfit stand-in,
    2-item rule, empty item x group cell. test-dif + test-basic: 72 pass.
  * Real fits in the container (n = 300, 6 items, I1/I2 DIF 0.8): uniform
    Gini picked I4 and flagged I1/I2 only; mean anchor also flagged I6
    (false); non-uniform Gini picked I3; dichotomous picked I4. Priors
    confirmed in prior_summary().
  * NEWS: "Changes to results" section. Vignette .Rmd.orig: anchor text +
    `dif$anchor_criterion` / `dif$anchor_plot` chunk, strobl_anchor_2021
    added to vignettes/references.bib. The vignette's DIF fit and results
    paragraph must be redone on the host (FIT=dif).
  * Study write-up: dev/dif-anchor-studies.qmd (+ dev/dif_anchor.bib),
    renders from the saved rds files, all prose numbers checked against
    the computed tables. Correction found while checking: Study 1 fit
    time, fixed 164 s vs slopes 104 s median (85 vs 56 core-hours); an
    earlier aggregate in this session had picked the ESS column by mistake.
- 2026-12-16: vignette DIF refit on the host (phq9, 9 items): brms/rstan
  warned "Bulk ESS too low". Only the raw difgroup/difitem coefficients
  were affected (bulk ESS 354-483, Rhat 1.017-1.020): with K dummies plus
  the group effect, the split between them is identified only by the
  priors (a ridge). Reported quantities were fine: anchored DIF ESS
  4111-5278, Rhat <= 1.001, impact ESS 890. Gini picked q6; q7 had the
  same criterion (0.471) and no item was the pick in more than 17% of
  draws (q6 and q7 DIF -0.137 vs -0.134, so no practical difference).
  Fix (user's yes): K - 1 sum-to-zero contrasts on an orthonormal
  (normalised Helmert) basis, difc<m> = g * B[item, m], normal(0, 1), and
  normal(0, sqrt(4 + 1/K)) on the group effect, which is then the
  mean-anchored impact. Prior on centred DIF and that impact is exactly the
  K-dummy model's (centred dummies ~ N(0, I - J/K), impact ~ N(0, 4 + 1/K),
  independent), so the simulated model is unchanged. Prototype on one
  dataset (scratchpad stz_proto.R): posterior means within 0.011, raw min
  ESS 464 -> 709, max Rhat 1.017 -> 1.012, fit 8 s -> 4 s; reported ESS
  somewhat lower in that run (DIF 1777-2319 vs 2331-3228, impact 709 vs
  886). Package fit after the change: raw ESS difgroup 734, contrasts
  2292-2800. .stz_basis() added, .extract_dif_fixed() maps contrasts to
  item DIF, stop for < 2 items. Tests 82 pass.
- 2026-12-16: dif_reanchor(dif_result, anchor, anchor_items, prob, rope)
  added (user's yes), exported, in _pkgdown.yml and NEWS. The post-fit
  steps of dif_statistic() (anchor, criterion, summaries, spacing, plots)
  moved into .dif_finish(), shared by both; anchor argument checks into
  .resolve_dif_anchor(). dif_statistic() results gain `impact_draws` and
  `settings` (prob, rope, items, group levels, DIF type). Re-anchoring
  first centres on all items, which undoes any earlier anchor exactly.
  Tests: re-anchoring from Gini / mean / single item equals anchoring from
  the start, round trip back to Gini, threshold labels and spacing kept,
  input checks (108 pass in test-dif + test-basic). Real fits (uniform and
  non-uniform): dif_reanchor(anchor_items = c("I3", "I4")) gave the same
  draws, summary and impact as a direct dif_statistic() fit with that
  anchor and the same seed, in 0.2 s. Results saved before this version
  have no impact_draws, so dif_reanchor() stops with a message.
- 2026-12-16: vignette DIF refit on the host with the sum-to-zero model:
  no ESS warning. Raw difgroup bulk ESS 408 (just above rstan's 400 for
  4 chains), contrasts 3786-5224, max Rhat 1.006. Gini-anchored impact
  ESS 660, DIF 4308-5308. Gini anchor q6, q7 nearly tied (0.466 vs
  0.465). Vignette DIF section rewritten from the saved result: q2 0.53
  and q9 0.47 "DIF likely", impact -0.05 [-0.40, 0.28]; new chunk
  dif_reanchor(dif, anchor_items = c("q6", "q7")) (estimates move < 0.01,
  narrower intervals). Needs knitting on the host.
- 2026-12-16: DIF sign wording made scale-neutral (user): plot x-label 'positive = higher responses for <focal> at the same latent level', @return summary and Details/Sign; vignette DIF text in terms of reporting symptoms more often at the same level of depression.
- 2026-12-16: refit = FALSE now returns dif_data (with difgroup and
  difc<m> or difitemgroup) and dif_prior (user prior in `...` first, then
  the function's DIF priors, then the baseline model's user priors that
  match a parameter of the DIF model, checked against
  brms::default_prior(), since brm() rejects priors that update() lets
  through). New helpers .merge_priors(), .valid_priors(). Check: brm() on
  the returned spec gave the same priors and identical draws as
  dif_statistic()'s own fit, uniform and non-uniform, with a baseline
  sd prior (scratchpad refit_false_check.R). Tests 116 pass.

- 2026-12-16: dif-anchor-studies.qmd gained "The fixed model in the
  package" (sum-to-zero equivalence), re-rendered.

## Dichotomous models with (1 | item): small trend over item location (2026-12-27)

Checked after the defect found in `interaction_statistic("group")`
(dev/mfrm-tam-gap-analysis.md). Without DIF, the random item effect moves the
DIF estimate by -0.083, -0.045 and -0.026 per logit of item location with 100,
200 and 400 persons, relative to fixed item effects in the same datasets (12
each, SE of the difference 0.001-0.004). For items at -1.5 and 1.5 logits this
is about 0.13, 0.08 and 0.04 logits, against posterior SDs of 0.44, 0.32 and
0.24. Easy items appear slightly to favour the focal group. The polytomous models use fixed
thresholds and are not affected. Script
dev/dif_random_item_check.R, results dev/results/dif_random_item_check.rds.

Changed the same day (user approved): `.fixed_main_effect()` in R/brms_dif.R,
shared with `interaction_statistic("group")`, replaces `(1 | item)` with fixed
item effects (`contr_sum_zero`) in the DIF model, for dichotomous models and
polytomous uniform DIF with a random item intercept. Item effects get
normal(0, 5) priors, so that an item with the same answer from all persons has a
proper posterior. NEWS, help and tests updated. Checked with real fits (group,
covariate, `plot_residual_covariate()`). The check script above was run before
the change. Its "random" arm now needs the old formula, set in the script.
