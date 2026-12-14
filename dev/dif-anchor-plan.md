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
