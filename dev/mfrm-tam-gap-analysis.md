# MFRM functionality: easyRaschBayes vs TAM (2026-12-16)

Status: note for discussion, nothing decided. Compared against TAM 4.3-25
(`tam.mml.mfr()` and related functions), checked from its help pages and
exports in the container. Our side is easyRaschBayes 0.4.0.9003.

## What we cover (some of it beyond TAM)

- Rater (or other) facet as a fixed effect (`contr_sum_zero()`) or as a
  random effect. TAM has fixed facets only, so no pooling.
- Rater-specific thresholds via `thres(gr = rater)`. This matches TAM's
  `rater:step`.
- Halo term `(1 | rater:id)`. `tam.mml.mfr()` has no such term, but TAM can
  fit the model as a multidimensional model with one extra dimension per
  rater and covariances fixed to zero (corrected 2026-12-29, code in
  `dev/mfrm-tam-compare.qmd`).
- Element measures and fair averages with intervals (`facet_parameters()`).
  RMU for a facet via `RMUreliability()` on the facet draws.
- Infit by cell, item or facet. Restscore per cell. Q3 with pair types
  (same rater, same item, neither), which is the halo check. Residual PCA by
  person x rater. Calibration plot by facet.
- Connectivity check of the design. TAM has none.

## What TAM has and we lack

| TAM feature | Our status |
|---|---|
| Interaction (bias) terms: `item*rater`, `rater*female`, three-way. Covers differential rater functioning | Fits in brms, but no function extracts, centres or tests the terms. `interaction_statistic()` and a facet DIF function are planned (dev/mfrm-design-plan.md, "New functions"), not built |
| Wright map (`IRT.WrightMap`) | `plot_facet_map()` planned, not built. `plot_targeting()` shows no facets |
| Outfit per parameter, including each rater element (`tam.fit`, `msq.itemfit`) | Infit only. Deliberate, after the easyRasch2 infit-vs-outfit study |
| Person fit (`tam.personfit`) | Missing in the whole package, not only for MFRM |
| Thurstonian thresholds and expected score curves per rater (`tam.threshold`, `plot`) | `plot_ipf()` works with `thres(gr = rater)`. Conditional ICC per cell or facet element planned for later |
| Deviance, AIC/BIC, likelihood ratio tests (`IRT.compareModels`) | Not wrapped. `brms::loo()` works directly, but no vignette shows it for random vs fixed rater or halo vs no halo |
| Latent regression and group-specific variances (`formulaY`, `group`) | brms can fit these. Untested whether our functions accept such models |
| Multidimensional MFRM (`Q`, `ndim`) | Not supported |
| Sampling weights (`pweights`) | Untested with brms `weights()` |
| Fixing parameters (`xsi.fixed`, `0*rater`) | Partly via `posterior_to_prior()` or tight priors. Not documented for facets |
| Linking across forms (`tam.linking`) | Missing |

TAM has no rater agreement statistics either. Those are a Facets feature
and our planned `rater_agreement_statistic()`.

## Suggested priority (if any goes into the next release)

1. Bias/interaction analysis. The main thing MFRM users expect after rater
   severity, and the largest practical gap.
2. Facet map. The standard MFRM figure. The building blocks exist in
   `R/targeting_helpers.R`.
3. A vignette section on model comparison with `loo()`. Cheap, and it
   answers the open fixed vs random question with the user's own data.

The rest is niche or general to the package (person fit).

## Discussion log

- 2026-12-16: note written, discussion pending.
- 2026-12-16: facet RMU was already documented in `facet_parameters()` and the
  MFRM vignette. Added a facet sentence and `@seealso` to `RMUreliability()`.
- 2026-12-16, user decisions:
  - `plot_facet_map()`: build for this release.
  - Person fit: exists only as the log-likelihood ppp via
    `fit_statistic_rm()`/`fit_statistic_pcm()` with `group = id` (the PPMC
    approach, Sinharay 2016). Calibration unknown, and how it applies with
    facets is unclear. Open.
  - Thurstonian thresholds: not of interest. Andrich thresholds suffice,
    and the category bands in `R/targeting_helpers.R` are modal regions
    (lower convex hull), which handle disordered thresholds. CICC per cell
    or rater: nice, not this release.
  - Latent regression and the rest of the table: not important.
  - Bias/interaction analysis: important, discussion below.

## Bias/interaction analysis (discussion, 2026-12-16)

Source: Myford & Wolfe (2003, pp. 403-404, Eq. 15-16; 2004, Rater x Trait
and Rater x Group examples). The question is whether a rater's severity is
the same across the elements of another facet: items/traits (rater x item),
person groups (rater x group, "differential severity"), time (rater x
occasion). Rater x person is the halo, already modelled with
`(1 | rater:id)`.

Facets method: two stages. Fit the main-effects model, anchor all its
parameters, then estimate one bias term per combination with an SE.
z = bias / SE, |z| > 2 flagged. No multiplicity adjustment across cells,
and the main-effect uncertainty is ignored.

Candidate designs for us:

- Rater x person group. `dif_statistic()` uniform branch adds a group
  indicator plus sum-to-zero contrasts per element of `item_var` to the
  baseline RHS. With `item_var = rater` that is a rater x group model with
  Gini anchoring and ROPE as for DIF. Untested: input checks (several rows
  per person and item) and the non-uniform branch, which rebuilds the
  formula as `thres(gr = item x group) ~ 1 + (1 | id)` and would drop the
  facet terms.
- Rater x item, option A (refit): add `(1 | rater:item)` (shrunk cells,
  SD as an overall amount of bias) or a fixed double-centred interaction.
  Gives effects in logits with intervals. Costs a refit.
- Rater x item, option B (no refit): signed observed minus expected score
  per cell, conditional on the total score through the existing engine,
  max-T adjusted as for restscore. The signed counterpart of cell infit.
  A logit-scale size could come from sum(resid) / sum(var) per draw (first
  Newton step of the Facets anchored estimate).

### Decisions 2026-12-16

- Scope: rater x item and rater x person group.
- Start with option B (no refit). Later combine: B as the calibrated
  screen, A (refit) for the size of flagged effects.
- Decision rule as in DIF (`.summarise_dif_draws()`): interval excludes 0
  = "likely", plus under 5% of draws inside the ROPE = "detected", over 95%
  inside = "negligible", else "inconclusive". ROPE 0.5 logits as in DIF.

### Design draft for option B (not yet confirmed, see the correction below for rater x group in nested designs)

Statistic. For an interaction element e (one rater x item cell, or one
rater x group combination) and each person n, let S_ne be the person's
cells that belong to e. Conditional on the person's total score r_n:

- score T_e = sum_n (s_ne - E[s_ne | r_n]), s_ne the sum over S_ne
- information I_e = sum_n Var(s_ne | r_n)
- bias b_e = -T_e / I_e (severity sign: positive = lower ratings than
  expected, as `facet_parameters()` and Facets)

This is one Newton step from 0 of the conditional ML estimate of a shift
delta in the locations of the cells in S_ne. Given r, the distribution of
s_ne is an exponential family in delta (weights gamma_S(s) exp(-s delta)
gamma_rest(r - s)), so d E[s | r] / d delta = -Var(s | r). T_e / sqrt(I_e)
is the conditional score (LM-type) statistic. Relation to Glas (1998) LM
tests to be checked before citing.

- Rater x item: S_ne is a single cell, so Var(s | r) is the conditional
  item variance that `.cond_moments()` already gives.
- Rater x group: S_ne holds all of person n's cells rated by rater j.
  Var(s | r) is NOT the sum of the cell variances (cells of one person are
  negatively correlated given r). Needs the distribution of the sum over S
  given r from the ESFs of S and of the rest. New helper.
- Identification: a person rated by only one rater carries no information
  on rater x group (S = all cells, Var(s | r) = 0). Rater x group needs
  persons rated by several raters. The function should report how many
  persons contribute and warn when few do.
- Centring: with the main effects in the model and residuals conditional
  on each person's total, the b_e are close to centred within rater and
  within item (or group). Implicit mean anchoring, not Gini. Gini anchoring
  belongs to the refit stage (option A).

Per draw: b_obs from the observed data, b_rep from data replicated
conditional on r (`.cond_replicate()`), same E and I. The DIF rule is
applied to the draws of b_obs - b_rep (centred near the bias, spread
roughly its sampling SD). b_obs alone would only carry parameter
uncertainty and give intervals that are far too narrow. Also a ppp and a
max-T p_adj over elements (`.ppp_maxt()`), as infit and restscore.

Interface sketch: `interaction_statistic(model, facet_var = rater,
by = item, item_var = item, person_var = id, data = NULL, prob = 0.95,
rope = 0.5, ndraws_use = NULL)`. `by` is the item variable or a
person-level grouping variable. `data` as in `dif_statistic()`, because
brms drops variables that are not in the formula. Theta method: not
planned at first (conditional is the default elsewhere).

Calibration: a null simulation (no interaction, with and without halo)
and a power run are needed before the docs state error rates. Ask first.

### Correction: nested designs (2026-12-16)

The draft said rater x group "only works when persons are rated by several
raters". Too strong. Example: 10 teachers, each rating only their own
students, two genders.

- A uniform teacher x gender bias beta_jg shifts all of a student's ratings
  by the same amount, so it is aliased with the student's theta.
  Conditional on the total score (option B) the information is exactly
  zero. Facets' two-stage method has the same problem: the stage-1 person
  measures already absorb the bias, so the bias term comes out near zero.
- A refit with a population model (option A: `(1 | id)` plus a gender main
  effect) does estimate it, as teacher j's gender gap relative to the other
  teachers'. That rests on the assumption that the true gender gap is equal
  across classes. The data cannot separate a teacher who rates girls
  harshly from a class whose girls really score lower (composition,
  teaching, chance with about 25 students per class). A bias shared by all
  teachers can never be separated from a real gender difference.
- Is the equal-gap assumption testable? Not within a nested design. The
  observed gap per teacher is true gap + bias. A heterogeneity test of the
  observed gaps is a joint test: rejection says that true gaps differ, or
  biases differ, or both, not which. Non-rejection is also consistent with
  the two cancelling. It becomes testable only with linking information:
  a double-rated subsample, an external measure of the same students, or
  students who change teacher. A double-rated subsample makes the design
  partly crossed, and option B works on that part.
- Teacher x gender x item (the teacher rates girls differently on
  particular items) IS identified within students: it is gender DIF within
  one teacher's ratings, testable with option B. User: this is the most
  relevant question.

Revised proposal:
- Crossed designs: option B screen for rater x group, refit for size.
- Nested designs (one rater per person): rater x group only via the refit,
  with the equal-gap assumption stated in the output. The function detects
  the design from the person x rater structure (`R/facets.R`).
- Rater x group x item: option B in both designs. Open questions:
  - separate common gender DIF (item x gender, all teachers) from the
    teacher-specific part (teacher x item x gender), or report the total;
  - centring is relative to the teacher's mean over items for that gender,
    as DIF relative to the item mean;
  - power: with about 12 students per teacher x gender, per-cell
    estimates will be imprecise. Pooling over teachers or a shrunk refit
    may be needed for anything but large effects.

### Random vs fixed rater, and nested designs in general (2026-12-16)

User question: can a random teacher effect compared with a fixed one solve
the aliasing? No. Random vs fixed changes the pooling, not what the data
identify. Both describe the same observed per-teacher gender gaps (true
gap + bias).
- Random (`(0 + gender | teacher)` or `(1 | teacher:gender)`): shrinks the
  noisy per-teacher gaps (about 12 students per cell) toward the common
  gap. Its SD is the heterogeneity of the gaps, still the joint test.
- Fixed: unpooled per-teacher gaps.
- `loo()` comparison: says whether the gaps vary enough that pooling hurts
  prediction, not whether the variation is bias.

The teacher main effect has the same problem in a nested design. Checked:
`.design_rank_deficiency()` on 4 raters each rating only their own 10
persons (5 items) gives rank deficiency 3, so `.resolve_facet()` already
warns. brms severities in such a design exist only through the person
prior (all classes from one ability distribution). So in nested designs
both severity and rater x group bias rest on assumptions about the
classes. Only within-person questions (rater x group x item) are
identified by the data.

Vignette paragraph (mfrm vignette, after the connectivity paragraph
in "Data and rating design"), inserted 2026-12-16 in .Rmd.orig and .Rmd:

> A common design in which each rater rates only their own persons, such
> as teachers rating their own students, is the extreme case: every rater
> forms a group of their own. A brms model still returns severities for
> such data, because the person prior treats all persons as drawn from one
> distribution. The severities then rest on the assumption that the groups
> have the same mean location, and a severe teacher cannot be told apart
> from a class with lower locations. The same holds for a rater who rates
> one group of persons more severely than another, for example girls more
> severely than boys. In a nested design that bias can only be estimated
> by comparing each rater's gender gap with the other raters', assuming
> that the true gap is the same in every class. A random or a fixed effect
> for the rater does not change this, as both describe the same group
> means. What a nested design does identify is how a rater's ratings vary
> across items within persons: whether a teacher scores girls lower on
> some criteria than on others, given their total scores. Comparisons
> between groups of persons need a link, such as a subsample of persons
> rated by more than one rater.

### Decisions on rater x group x item (2026-12-16)

User accepted the three suggestions:
1. Report the common gender DIF (item x group, shared by all raters)
   separately from the rater-specific part (rater x item x group).
2. Centring: each rater-specific estimate is relative to that rater's mean
   over items for the same group, as DIF is relative to the item mean.
3. Power: expect imprecise per-rater estimates with about 12 persons per
   rater x group. Offer pooling over raters (the common DIF) and the shrunk
   refit for sizes. Include a nested teacher-style design (10 raters,
   about 25 persons each, two groups) in the planned null and power
   simulations.

### Implementation status (2026-12-16)

Built `interaction_statistic()` in `R/interaction_statistic.R` (option B):
`interaction = "item"`, `"group"`, `"item_group"`, the DIF decision rule
on draws of observed minus replicated, ppp and max-T `p_adj`. New helpers
`.cond_block_moments()` (conditional mean and variance of a block sum,
checked against enumeration), `.block_sums()`, `.double_centre()`. Tests in
`tests/testthat/test-interaction.R` (48 pass, mocked brms). Rd generated,
added to `_pkgdown.yml`. No NEWS entry yet.

Changes from the draft:
- `group_var` must have two levels (as `dif_statistic()`). Signs: severity
  for "item", DIF sign (focal higher = positive) for the group contrasts.
- "item" estimates are double-centred (within rater, within item). Without
  it, a random rater effect's shrinkage leaks into all of that rater's
  cells.
- "group" stops when no person has more than one rater, with the nested
  design explanation.

Finding: mean anchoring spreads a single bias. Smoke fit (container,
stanli, 4.7 s; 225 persons, 4 items, 3 raters, each person 2 raters,
bias +1.5 logits severity on c1:R2, 500 draws, 1 s for the statistic):
c1:R2 = 0.98 [0.73, 1.25] "Bias detected", but c1:R1, c1:R3, c2:R2, c4:R2
at about -0.47 to -0.49 "Bias likely" with p_adj .004 to .014. The fitted
main effects absorb part of the bias (1/3 into the item, 1/4 into the
rater), Facets' estimates do the same. `medpolish()` on the table of
estimates recovers c1:R2 = 1.72 and puts the other cells of its row and
column at -0.41 to 0.12. Same problem as the mean anchor in DIF (Wang
2004), where the Gini anchor is the default. Decision pending: robust
anchoring (median polish for "item", Gini as in DIF for the one-way
centrings in "group" and "item_group") vs mean.

### Anchoring comparison (2026-12-16)

User asked for a brief comparison of Gini and median polish. Table-level,
no model fits: `dev/interaction_anchor_compare.R` (1000 reps, container,
2.8 min), results `dev/results/interaction_anchor.rds`, write-up
`dev/interaction-anchor.qmd`/.pdf/.bib. Main results (noise SD 0.15,
6+ raters, biased conditions averaged): false flags mean 8.1%, median
polish 5.6%, Gini 12.7%; recovery 0.71, 0.90, 0.99. Gini's single anchor
adds its noise to every cell (11% to 14% false flags with no bias, fixed
SE rule). One-way: mean up to 62.4% false flags with same-sign effects,
median at most 10.1%, Gini at most 8.9%. 3 raters: no method works well.
Caveat: fixed flag rule, not per-draw intervals; a check on fitted models
is needed. Decision on the default pending.

Median polish literature (user added two PDFs to articles/, 2026-12-16):
- Klawonn et al. (2013), Health Information Science and Systems 1:11.
  Peer-reviewed, applied. Gives the algorithm step by step and the model
  x_ij = g + r_i + c_j + e_ij. A few large residuals with most near zero
  are read as outliers, which is our use (biased cells). Its extensions
  (power transformations, non-additive models) do not apply on the logit
  scale. No properties or simulations.
- Dammer et al. (2023), Front. Syst. Biol. 3:1092341. Batch correction of
  omics data by two-way median centring of log ratios (TAMPOR). Relevant
  only for convergence: median polish does not always converge, citing
  Fink (1988), SIAM J. Sci. Stat. Comput. 9, 932-940 (not in articles/).
  They stop on a Frobenius norm criterion with an iteration cap.
- Checked: medpolish() converged in all of 2000 tables each (3x4, 6x4,
  6x8, 10x8, two biased cells, SD 0.15) with maxiter 10 (R default) and 50.
  Per-draw use still needs a cap and a non-convergence check.
- Fink (1988), SIAM J. Sci. Stat. Comput. 9(5), 932-940, now in
  articles/fink1988.pdf. Each median polish iteration lowers the L1 norm
  of the residuals. Finite convergence is proved only for commensurable
  data (all entries multiples of one number), not for general real data,
  though it is known to converge for real data in practice (citing Siegel,
  1983, JASA 78, 371-374). Median polish does not in general reach the
  least-L1 (least absolute deviations) fit. Fink gives a finite algorithm
  that does. For us: median polish approximates the L1 two-way fit, the
  classic robust choice for a few large residuals. An exact L1 fit (e.g.
  quantreg::rq on row + column factors) is an alternative, but L1
  solutions can be non-unique, which could make per-draw estimates jumpy.

Median anchor in DIF (user question 2026-12-16): already evaluated. The
DIF anchor study (dev/dif-anchor-studies.qmd, Study 1, fitted models,
anchors per draw) had a per-draw median anchor. Unbalanced DIF, Type I
error of DIF-free items, checked from dev/results/dif_anchor_sim.rds:
Gini 0.5% to 2.0%, median 3.8% to 14.8% (11.5% to 14.8% with 6 items).
With 2 of 6 items shifted the same way, the median (mean of the 3rd and
4th values) includes a DIF item. This reverses the one-way ranking of the
table-level comparison, whose fixed-SE flag rule counts Gini's anchor
noise as false flags. Conclusions in dev/interaction-anchor.qmd revised
and re-rendered. For interaction_statistic(): Gini for the one-way
centrings. The two-way choice (median polish vs alternating Gini) needs a
per-draw check on fitted models (simulation, ask first).

### Host simulation: anchors on fitted models (2026-12-16)

Script `dev/interaction_anchor_fit_sim.R` (user said yes). Design in its
header: 4 scenarios (null, one, two_same, two_mixed; bias 1 logit) x n
200/400 x 4/8 raters, 4 items, RSM with 4 categories, each person rated by
two raters, `rating ~ 1 + item + (1 | rater) + (1 | id)`, stanli 4 x 1000.
Anchors on the per-draw observed minus replicated cell statistic: none,
mean, median_draw, median_means, gini_means, true. 100 reps per cell.
Output: per-rep files in dev/results/interaction_anchor_fit/ (ignored),
combined dev/results/interaction_anchor_fit.rds and .log (tracked), dated
copy ignored. .gitignore entries added and checked.

Smoke (container, 1 rep per cell, 4 workers, 2026-12-16): 16 ok. Fit 21 to
166 s (n 400 with 4 raters slowest), statistic 6 to 15 s on 1000 draws.
Divergences 0 to 14 per fit, all with 4 raters, none or 1 to 2 with 8.
Max Rhat up to 1.023. Estimated host cost about 35 core-hours in the
container's speed, so about 3.5 h on 10 workers or less on the host.
One rep per cell is too little to read; the smoke only checks that the
pipeline runs (planted c1:R1 bias recovered at 0.79 to 1.23 across
anchors in one_n400_r8).

Design change (user, 2026-12-16): raters 6 and 12 instead of 4 and 8. 4
raters seemed an unlikely number for 200-400 persons, and 6 is where median
polish started to work in the table-level comparison. 12 gives 17-33
ratings per cell. Smoke re-run (container, 1 rep per cell, 4 workers): 16
ok, fit 18-95 s, statistic 7-15 s, mean 56 s per job, divergences 0-3
(only with 6 raters), max Rhat up to 1.024. Estimate: 1600 jobs x 56 s =
about 25 core-hours at container speed, about 2.5 h on 10 workers.

### plot_facet_map() (2026-12-16)

Built in `R/facet_map.R`, tests `tests/testthat/test-facet-map.R` (14 pass,
model shells with fixed draws, core split out as `.facet_map_core()` like
`.facet_parameters_core()`). Rd generated, added to `_pkgdown.yml`.

Design:
- Horizontal layout like `plot_targeting()` (x = logit), not Facets'
  vertical ruler, for consistency within the package. Panels: person
  histogram (EAP), facet elements and items (points + equal-tailed
  intervals, one strip each, Okabe-Ito orange circles / green triangles),
  rating scale bands (`.targeting_category_panel()`, modal regions).
- Scale: per draw, mean threshold of every item x element combination
  from `.facet_draws()`; item and facet locations centred on their means,
  persons shifted by the same grand mean, so theta - delta - lambda is
  unchanged. Facet locations equal `facet_parameters()` (checked on the
  three vignette fits, max difference 5e-5 from rounding).
- Scale rows: one "Rating scale" row (common thresholds, average item and
  rater); one row per item with `thres(gr = item)`; one row per rater with
  `thres(gr = rater)`, in the element panel's order.
- acat (logit) and bernoulli only. Dichotomous: no scale panel.
- Category labels default to the data values (1-4 in the vignette), not
  0-based as `plot_targeting()`. Open question for the user.
- x axis without expansion in all panels so they line up. Noticed:
  `plot_targeting()` expands the x axis of its two histogram panels by the
  default 5% but not the category panel. Checked on the PHQ-9 PCM
  vignette fit: x range -4.4 to 4.4 in the person and threshold panels,
  -4 to 4 in the category panel, so a location away from 0 sits at
  different horizontal positions in the panels (pre-existing,
  `.targeting_build()`, also used by `plot_targeting_hpcm()`). Not changed,
  reported to the user.
- 2026-12-16, user approved: fixed in `.targeting_build()` (R/brms_plots.R):
  `expand = c(0, 0)` on the x scale of p1, p2 and the thresholds-panel p3,
  and p1 top margin 5 -> 18 pt so the "Mean = , SD = " label is not cut off
  (easyRasch2jmv fixed the same cut-off with a 24 pt margin in
  targeting.b.R, at its enlarged 1.35x text; easyRasch2's RMtargeting still
  has both issues). plot_facet_map p1 margin set to 18 too. Checked: all
  three panels -4 to 4 on the PHQ-9 fit; plot_targeting_hpcm rendered OK.
  test-targeting.R and test-basic.R pass. NEWS bug-fix entry added, plus
  new-feature entries for interaction_statistic and plot_facet_map.
  Vignette figures change: re-knit on host.
- 2026-12-17, user approved: threshold histogram "Mean = , SD = " label
  moved from inside the top of the panel (over the bars) to below the panel
  (y = Inf on the reversed scale, vjust 1.5, bottom margin 0 -> 16 pt),
  mirroring the person label above the top panel. Checked in the bands,
  thresholds and hpcm renders. Tests pass. NEWS bug-fix entry extended.

### Host sim results: anchoring on fitted models (checked 2026-12-17)

`dev/results/interaction_anchor_fit.rds`: 1600 of 1600 replications ok
(16 cells x 100). Summary script (scratch, to become the qmd):
flags "DIF detected" + "DIF likely" count as flagged; error on biased cells
signed by the true bias (two_mixed cancels otherwise).

- Unbiased cells, % flagged per cell:
  - true anchor 4.5-5.7 (the rule is a per-cell 95% interval, no
    multiplicity control; FWER 56-93% even with the true anchor).
  - mean (as built) 4.5-5.5 under null, 6.2-32.0 with bias, worst with 6
    raters and n = 400. Not usable as the default.
  - median_draw (medpolish per draw) 2.2-4.2. median_means 3.1-4.7.
  - gini_means 8.9-12.7, also under null. Bias-scenario coverage 62-80%.
  - none 0.7-17.0.
- Biased cells: power 88-100% for all anchors (lowest at 12 raters,
  n = 200). No wrong-sign flags. Signed error: true +0.10 to +0.23,
  gini +0.08 to +0.27, mean -0.18 to -0.36, median_draw -0.13 to +0.04,
  median_means -0.07 to +0.09. Coverage: median_draw 92-98, true 86-96,
  median_means 84-94, gini 62-80, mean 9-86.
- Unexplained: the true anchor overshoots by 0.1-0.2 logits while
  median polish per draw does not. Not checked yet; must be understood
  before writing it up (one-step T/I nonlinearity? leakage not additive?).
- MCMC: divergences in 420 of 800 fits with 6 raters, 23 of 800 with 12;
  Rhat > 1.05 in 10 fits (max 1.41), min bulk ESS 9. Flag rates of
  true/median/gini anchors do not differ by fit quality; mean/none differ
  but bad fits are concentrated in the 6-rater cells where those anchors
  are worse anyway (confounded).
- Leaning: median polish per draw as the default anchor of
  interaction = "item". This differs from DIF (Gini won there); here the
  anchor is two-way and Gini on posterior means picks single cells.
  Not decided; user to discuss. Multiplicity (p_adj vs per-cell flags) to
  discuss as well.

### Multiplicity options (2026-12-17)

Read Gelman, Hill & Yajima (2012, J Res Educ Effectiveness 5:189-211,
articles/multiple testing/). Main points used: they replace widening
intervals with partial pooling in a multilevel model (abstract p. 189;
the algebra for normal-normal shrinkage of z scores pp. 196-197), and
frame errors as Type S (sign) and Type M (magnitude) rather than Type I,
because exactly zero effects are rare in social science (conclusion
pp. 209-210). They note that structured comparisons (their 2x3x4x5
example, p. 209) should not be treated as fully exchangeable.

Relevance to interaction_statistic():
- Type S: 0 wrong-sign flags in 1600 replications for every anchor.
- Type M: the ROPE level ("detected") is already a magnitude criterion;
  across the whole table it flagged an unbiased cell in 0.2-1.5% of
  replications (true/median anchors), power 24-98% for 1 logit.
- Partial pooling needs the interaction in the model, (1 | rater:item),
  i.e. the option A refit. Option B (no refit) has nothing to pool.
- My concern (not from the paper): rater bias is usually sparse, one or
  two cells. A normal random effect then pulls the real bias towards 0
  and spreads it; heavier-tailed priors may be needed. Must be simulated.
Options: (1) keep per-cell "likely", document; (2) simultaneous max-T
intervals for the no-refit statistic (Hothorn, Bretz & Westfall 2008);
(3) partial pooling in the option A refit. Undecided.

### Decision and implementation (2026-12-17)

User decided: median polish per draw as the anchor for interaction =
"item", simultaneous intervals (solution 1); the Gelman refit route is
tabled for a later version.

Implemented in R/interaction_statistic.R:
- "item": obs minus `.median_polish_offsets(obs - rep, facet, item)` per
  draw (offsets subtracted from obs only, so obs - rep are the medpolish
  residuals; ppp/p_adj use these obs). `.double_centre()` is no longer
  used by the package, kept for the dev scripts and its test.
- New `adjust = c("simultaneous", "none")` for all three interactions
  (item_group: common and specific tables adjusted separately). Interval
  = posterior mean +/- c * SD, c = prob quantile of the per-draw max |z|
  (`.simultaneous_interval()`); flags by `.interval_flag()`, the rule of
  `.summarise_dif_draws()`. lower/upper in the summary are the adjusted
  interval. settings$adjust added.
- "group" (one-way over raters) and "item_group" still use mean
  centring. Not evaluated; open.
- Roxygen: anchoring and decision rule rewritten; references Fink (1988)
  for median polish (peer-reviewed, instead of Tukey's 1977 book) and
  Hothorn, Bretz & Westfall (2008).
- Tests: 66 pass (new: medpolish offsets incl. outlier recovery and
  missing cells; simultaneous crit near Sidak for 24 independent
  normals; flag rule equals .summarise_dif_draws(); adjust none vs
  simultaneous on the mock).
- Vignette fit (fit_mfrm_rsm, 4000 draws): 51 s total, median polish
  2.7 s of it. Same flags with both adjustments there (no bias flagged).

Host script dev/interaction_multiplicity_sim.R rewritten for this: no
refits; methods median (package path, checked identical to
interaction_statistic() on one fit: estimates, lower, flags) and true,
each with none/simultaneous; saves ppp and p_adj. One job in the
container: 31 s (fit 23 s, statistic 8 s). Expected host run ~1.5-2.5 h
on 10 workers. Output dev/results/interaction_multiplicity.rds (+ log)
tracked; per-rep dir, smoke and dated copies gitignored.

### Multiplicity sim results (checked 2026-12-18)

`dev/results/interaction_multiplicity.rds`: 1600/1600 ok. Same fits as the
anchor sim (443 with divergences, 10 with Rhat > 1.05). 0 wrong-sign flags.

- median + none (per-cell): unbiased cells flagged 2.2-4.2%, tables with
  any false flag 41-83%, "detected" in 0-2% of tables. Power 88-100%
  ("detected" 24-90%). Signed error -0.13 to +0.04, coverage 92-98%.
- median + simultaneous: 0 false flags in any condition, coverage 100%,
  but power 5-97% (12 raters, n = 200: 5-9%). Critical value 3.9-4.0
  against 3.04-3.25 for the true anchor (Sidak 3.07 for 24 cells, 3.27
  for 48). Cause, checked on simulated normal draws: median polish
  residual draws are heavy-tailed (kurtosis 5.3 vs 3), so the max |z|
  quantile jumps (3.96 vs 3.05 for the raw draws). The interval is
  mean +/- c*SD, so heavy tails widen it twice.
- true + simultaneous: unbiased cells 0-0.5%, tables with any false flag
  1-10% (above 5% in some cells), power 55-100%.
- p_adj (tables with any p_adj < .05 among unbiased cells): median
  5-16%, true 1-10%. Not calibrated with median polish.
- Conclusion: median polish per draw + simultaneous is not usable as
  built. Options: anchor on posterior means (linear shift, keeps the
  draws' shape), or per-cell flags with documentation. To discuss.

### Pooling sim script (2026-12-18)

User: include the Gelman route after all. New host script
dev/interaction_pooling_sim.R (output interaction_pooling.rds + log
tracked; per-rep dir, smoke and dated copies gitignored), same seeds as
the anchor and multiplicity sims. Methods median_draw (as built),
median_means (option 1), true, refit_normal ((1 | cell)), refit_student
((1 | gr(cell, dist = "student"))), each none/simultaneous through
.interaction_summary(). Saves sd and df of the cell effect.

One job checked in the container (one_n400_r12, rep 1), 3.6 min:
- main fit 39 s, normal refit 56 s (0 divergences, Rhat 1.014), Student-t
  refit 110 s (9 divergences, Rhat 1.10, min bulk ESS 36).
- Critical values (median over unbiased cells): median_draw 3.92,
  median_means 3.32, true 3.24 (Sidak 3.27 for 48 cells), refit_normal
  3.73, refit_student 4.16.
- The biased cell (truth 1): median_means 0.96, detected with both
  adjustments; true 1.12; refit_normal 0.21 (sd_cell 0.12), refit_student
  0.33 (df 17): both shrink the single bias almost away and do not flag
  it. One replication only.
Package default still median_draw + simultaneous (shown too conservative);
not changed until these results are in.
- 2026-12-18: pilot mode added (PILOT_CELLS, PILOT_REPS env vars; same
  per-rep folder as the full run, combined interaction_pooling_pilot.rds,
  gitignored) and dev/interaction_pooling_summary.R (quick tables, not the
  write-up). Tested with one job (one_n200_r6, 1.8 min), then deleted.

### Pooling pilot (host, 2026-12-18): 6 conditions x 2 reps = 12 jobs

dev/results/interaction_pooling_pilot.rds (gitignored; reps also in the
full-run folder). Only 2 tables per condition, so each % is 0/50/100.
- Refits shrink the 1-logit bias to about 0.14-0.47 (signed error -0.53
  to -0.86), never "detected"; with 12 raters never flagged at all, with
  6 raters only per-cell "likely". sd_cell 0.13-0.26 (null 0.07).
  Student-t barely better (-0.29 to -0.85) and samples badly: 8 of 12
  fits with divergences, Rhat up to 1.37, min bulk ESS 9, median 131 s.
  Refits flag no unbiased cell either way.
- median_means simultaneous: crit 3.03-3.28, same as the true anchor
  (3.04-3.28); median_draw 3.89-3.99. median_means simultaneous flags the
  bias wherever true simultaneous does (6 raters both n, 12 raters n=400;
  both miss at 12 raters n=200); median_draw simultaneous misses at
  12 raters n=400 (0/2) and two_mixed (1/4).
- Simultaneous: 0 false flags for every method. Per-cell: 0-11% of
  unbiased cells. 0 wrong-sign flags.
- Main-model diagnostics on the host: Rhat > 1.01 in 11 of 12 fits (max
  1.02), divergences in 4.
Pattern of the single container job persists.

### Median-means sim script (2026-12-18)

User: drop both refits, keep it simple. New host script
dev/interaction_median_means_sim.R (from the multiplicity script): main
fit only, methods median_means and true, each none/simultaneous, same
seeds. Median polish per draw is not recomputed (in
interaction_multiplicity.rds, same seeds). Output
interaction_median_means.rds + log tracked; per-rep dir, smoke and dated
copies gitignored. One job checked (two_mixed_n400_r6, 1.2 min in the
container): crit 3.06 vs true 3.14; both biased cells flagged "likely"
(0.72, -0.73) where the true anchor gave "detected" (0.87, -0.95).
dev/interaction_pooling_sim.R kept as a record of the dropped design;
its pilot reps stay in dev/results/interaction_pooling/ (gitignored).
Summary script renamed to dev/interaction_sim_summary.R, takes the rds
name and reads all three outputs.

### Median-means sim results (2026-12-19)

1600 reps, 0 errors, 1600 main fits (median 40 s). Divergences in 443
fits, Rhat > 1.01 in 1499, max 1.41, min ESS 9 (same fits as the
multiplicity run). Per-draw median rows taken from
interaction_multiplicity.rds (same seeds).
- crit (simultaneous): median_means 3.05-3.07 (6 raters), 3.24-3.27
  (12 raters), same as true anchor. Per-draw median 3.89-3.99.
- Unbiased cells, simultaneous: median_means 0.1-0.6% per cell, tables
  with any flag 6-13% (true 1-10%, per-draw median 0%). Above nominal
  5% at 6 raters (8-13%), offsets treated as fixed.
- Unbiased cells, per cell (none): median_means 3.1-4.7%, true 4.5-5.7%.
- Biased cells, simultaneous power: median_means 54-100%, true 55-100%,
  per-draw median 5-96%. "Detected": median_means 49-96%, true 55-98%.
- Error signed by truth: median_means -0.07 to +0.09, true +0.10 to
  +0.23 (the one-step overshoot). Coverage simultaneous 98-100%.
- 0 wrong-sign flags.
Conclusion: posterior-means offsets fix the conservatism of per-draw
median polish and match the true-anchor benchmark. Pending: switch the
package "item" anchor (user approval), results qmd.

### Anchor switched + results qmd (2026-12-19)

User approved. interaction_statistic("item") now anchors by median polish
of the posterior means of obs - rep: one offset vector
(.median_polish_offsets(matrix(colMeans(obs - rep), 1), ...)) swept from
every draw of obs. Roxygen and code comment updated, Rd regenerated. New
test: re-polishing the mean table of the output gives zero offsets.
test-interaction.R 67 pass. Note: 100 replications per design cell (16
cells), Monte Carlo SE of 5% is 2.2 percentage points. The true-anchor
estimates in interaction_multiplicity.rds and interaction_median_means.rds
are identical (same fits).
Results written up in dev/interaction-multiplicity.qmd (+ .bib, Typst
PDF), reading both rds files.

### interaction-anchor.qmd updated (2026-12-19)

Tukey 1977 (book) replaced by Fink 1988 in text and bib. New section
"Fitted models" from interaction_anchor_fit.rds (6 anchors, per-cell
intervals, two figures, appendix table), subtitle and conclusions updated.
The anchor_fit, multiplicity and median_means runs gave identical fits
(same seeds, identical diag and true-anchor estimates).

### p_adj recomputed + group-interaction sim script (2026-12-19)

p_adj: with the median-means anchor the old p_adj (.ppp_maxt of the
anchored observed mean against the unanchored replicated draws) flagged
>= 1 unbiased cell in 16.5-17.2% of tables (true anchor 4.9-5.6%), from
interaction_median_means.rds. User approved: p_adj is now the single-step
max-T adjusted p-value of the estimate against zero from the observed
minus replicated draws (.maxt_padj, sharing .maxt_draws with
.simultaneous_interval), so p_adj < 1 - prob iff the simultaneous interval
excludes 0, whatever `adjust` is. ppp unchanged (5.2-5.7% per cell).
Roxygen updated (also states the item-table simulation error rates and
that group interactions are not yet evaluated). New test: .maxt_padj
agrees with the simultaneous interval. test-interaction.R 69 pass.

dif_statistic() multiplicity (from dif_anchor_sim.rds, Gini, fixed
model): DIF-free items flagged 0.9-3.0%, tests with >= 1 false flag 6-10%
with DIF present and 16-19% with no DIF (6 or 10 items). Held until the
group sim is done; the anchor choice (Gini) needs no new comparison.

Group sim: dev/interaction_group_sim.R. Design as the item runs plus a
random 50/50 person group (focal theta +0.3), differential severity of
+1 logit (focal higher ratings) for R1 (one), R1 and R2 (two_same), R1 +1
and R2 -1 (two_mixed). Anchors: mean (as built), median_means, gini_draw
(dif_statistic style, anchor rater 0 in every draw, excluded from rates),
true; each none/simultaneous. Seeds offset by 50000 from the item runs.
Gitignore entries added (per-rep dir, smoke, dated). Summary script
skips is_anchor rows and prints how often the Gini anchor is a biased
rater. Container smoke (16 jobs, 4 workers): all ok, signs right, median
fit 60 s; Gini never picked a biased rater. Smoke output deleted.
Host run: about 2-3 h on 10 cores.

### Group sim results (2026-12-19): artificial differential severity

1600 reps, 0 errors, median fit 65 s; divergences in 472 fits, Rhat >
1.01 in 1514, max 1.22, min ESS 14. Vignettes re-knit by the user the
same morning.
- No differential severity: per-row false flags mean/true 4.1-6.2%,
  median_means 5.8-6.9%, gini_draw 2.4-3.6%. Simultaneous: tables with a
  flag 4-7% (true/mean), 8-9% (median_means), 0-4% (gini).
- With differential severity, every anchor including the TRUE anchor
  flags unbiased raters far above 5% (true, per-row, 6 raters: 16-47%).
  Per rater (true anchor, n = 400, one): R1 +1.17, its co-raters R2 and R6
  -0.28/-0.27 (flagged 42%/38%), the rest about +0.18 after centring.
  two_mixed: R1/R2 overestimated (+1.43/-1.44), R3/R6 +-0.48 (flagged
  86-93%). two_same: R1/R2 shrunk to about 0.75 (12 raters 0.55-0.61).
- Cause: the statistic is score-conditional and per element (T_j / I_jj).
  With two raters per person and the total score fixed, S_R1 + S_R2 = r,
  so R1's differential severity appears with the opposite sign in the
  co-rater's score. This is artificial DIF (Andrich & Hagquist, 2012,
  JEBS 37(3):387-416, in articles/DIF/), here artificial differential
  severity. No anchor over raters can remove it, because it is local to
  the co-rater graph.
- Possible fix (proposal, not implemented): a joint Newton step,
  I^{-1} T with the full conditional information matrix over elements
  (off-diagonals = conditional covariances of block scores within
  persons), generalized inverse / anchor for the common constant. In a
  connected design this identifies the contrasts up to a constant.
  The same diagonal approximation may explain the +0.1-0.2 true-anchor
  overshoot in the item runs (hypothesis).
- 3 wrong-sign flags.

### Joint-step prototype vs fixed-effects refit (2026-12-19)

User approved prototyping. dev/interaction_joint_proto.R (container,
4 workers, output gitignored): 10 datasets from the group sim seeds
(null/one/two_same/two_mixed at n = 400, 6 raters, 2 reps each; one and
two_mixed at 12 raters, 1 rep). Per draw (500): per-element step (as
built, "diag"), joint step ginv(I) T with the full conditional
information matrix ("joint"; off-diagonals from Var of merged blocks,
checked: Cov = -V for two-rater persons, rows of I sum to 0), and a
refit rating ~ 1 + item + rater:foc + (1 | rater) + (1 | id) ("refit",
fixed rater x focal coefficients). Anchors as the group sim. A first run
failed on a draws_matrix subsetting bug in the refit branch, fixed.
Results (6 raters, true anchor, mean over 2 reps):
- one: R1 diag 1.19, joint 0.83, refit 1.08. Co-raters R2/R6 diag
  -0.57/-0.27, joint -0.35/-0.01, refit -0.11/-0.04.
- two_mixed: R1/R2 diag 1.23/-1.31, joint 0.86/-0.81, refit 1.02/-0.72.
  R3/R6 diag 0.52/-0.31, joint 0.13/0.04, refit 0.16/0.06.
- Unbiased raters flagged (per-row, true anchor, all 10 datasets): diag
  15/59, joint 3/59, refit 7/59. Mean |estimate|: 0.28, 0.19, 0.14.
- Biased raters, mean signed error: diag +0.17, joint -0.09, refit +0.05
  (true anchor); joint -0.11 to -0.21 with the other anchors.
- Time per dataset: joint statistic about 2 min (500 draws, 6 raters),
  refit about 1.5 min, in the container.
Reading: the joint step removes most but not all of the co-rater spread
and shrinks the biased raters (one Newton step from zero). The refit
recovers both. Small: 10 datasets. dif_statistic() already refits by
default, so a refit route for "group" matches it and TAM.

### Refit route for interaction = "group" (2026-12-19)

User decision: refit. Implemented in R/interaction_statistic.R:
.interaction_group_refit() calls dif_statistic() with the facet as
item_var (difgroup + sum-to-zero contrasts difc1..difc(R-1), same priors
as DIF, refit via update()), anchor "mean" there, then .group_anchor()
applies the interaction_statistic anchor: new arg anchor = c("gini",
"median", "mean") (group only; default gini PROVISIONAL until the refit
sim), refit = TRUE (FALSE returns refit_formula/refit_data/refit_prior),
`...` to update() (error if given for the other interactions). Checks:
variables present, two group levels, one group per person, at least one
person rated by >1 element (else stop, "cannot be separated"), every
element rates persons in both groups (else stop). Output for group:
summary (facet, n_reference, n_focal, estimate, sd, lower, upper, pd,
rope_percentage, flag, p_adj; no ppp; Gini anchor row flag "Anchor" with
pd/ROPE/p_adj NA, as dif_statistic), impact + impact_draws (anchor
offset added), draws, refit_model, refit_formula, settings (anchor,
anchor_element). Refactor: .draws_summary() (interval, flag, p_adj)
shared by .interaction_summary() (adds ppp). Old conditional group branch
and its layer removed. Roxygen: description, @param anchor/refit/...,
@return, "group" item (artificial DIF, up to 47% in the sim), nested
designs, refs Andrich & Hagquist 2012 and Strobl et al. 2021. NEWS
bullet updated. Tests: refit = FALSE formula/data, missing group var,
rater without focal persons, `...` misuse, .group_anchor(), summary via
mocked dif_statistic(), nested stop. test-interaction.R 90 pass.
End-to-end in the container (two_mixed_n400_r6 rep 1): R1 +1.03
detected, R2 -0.59 likely, R3 +0.47 likely, Gini anchor R4.
Refit sim: dev/interaction_group_refit_sim.R (same seeds as the group
sim; refit compiled once per worker and rater count, then
update(newdata, recompile = FALSE); anchors mean/median/gini/true x
none/simultaneous via .draws_summary). Gitignore entries added.
Refit sim smoke (container, 16 jobs, 4 workers): 16 ok; every biased
rater flagged with the right sign (true anchor, per-row; 0.71-1.39);
main and refit median 51-52 s each. Smoke output deleted. Host run
estimated 4-6 h on 10 cores (two fits per replication).

### Refit group sim results (2026-12-20)

1600 reps, 0 errors. Main fit median 61 s, refit 55 s. Divergences in
472 main and 527 refit fits, Rhat > 1.01 in 1514 / 1470, max 1.22 /
1.11, min ESS 14 / 25. Summary script label "gini" added (was NA).
Gini anchor was a biased rater in 0-7% of fits (7% two_mixed r12 n200).
Unbiased raters (Gini anchor row excluded), ranges over design cells:
- per-row, with bias / null: true 2.4-7.7% / 3.3-8.2%, gini 0.8-5.3% /
  2.4-5.0%, median 4.2-12.0% / 4.7-9.5%, mean 4.0-68.8% / 3.3-8.2%.
- simultaneous, tables with >= 1 false flag, with bias / null: true
  1-8% / 5-12%, gini 0-5% / 3%, median 2-22% / 7-15%, mean 0-93% /
  5-12%. The 12% is null r12 n200 (per-row 8.2%, about 33 persons per
  rater): the refit itself is somewhat liberal in the smallest cell.
- Biased raters, simultaneous power: true 50-100% (mean 86), gini
  31-100% (74), median 62-100% (90), mean 60-100% (87). Error: true
  -0.06 to +0.18, gini -0.03 to +0.23, median -0.10 to +0.14, mean
  -0.31 to +0.08 (two_same 6 raters).
- 0 wrong-sign flags.
Compared with the conditional route (same datasets), gini simultaneous
false tables (with bias present) fell from up to 66% to at most 5%; the
true anchor from up to 97% to at most 8%. (Corrected: an earlier note
here said 42% for gini.)
Reading: Gini keeps false flags at or below 5% of tables everywhere, at
a cost in power (lowest 31% at 12 raters, n = 200, two_mixed) and an
overestimate up to +0.23 with 12 raters and 200 persons. Median has more
power but up to 22% false tables with 6 raters (one_r6_n200). Mean fails
with same-sign bias.

### Gini kept + group qmd (2026-12-20)

User: keep Gini as the default anchor for "group". Help page Decision
rule now states the refit results (Gini <= 5% false tables, 31-100%
power; median up to 22%, mean up to 93%). Rd regenerated.
dev/interaction-group.qmd (+ .bib, Typst PDF) reads interaction_group.rds
(conditional), interaction_joint_proto.rds and
interaction_group_refit.rds: conditional artifact (fig per-rater means),
prototype, refit type I (sqrt axis) and power figures, fit diagnostics,
four appendix tables. interaction_joint_proto.rds is now tracked (removed
from .gitignore) because the qmd reads it.

### Audit of the interaction studies (2026-12-27)

The state before the changes, which are listed in the next section.
All inline numbers in the three qmds were recomputed from the saved rds, no
missing or duplicated rows, 1600 fits per run.

1. **Defect in `interaction = "group"` (refit).** With no differential
   severity, the estimates follow rater severity: slope of estimate on
   severity (true anchor) -0.19 (6 raters, n = 200), -0.11 (6, 400), -0.56
   (12, 200), -0.28 (12, 400). The conditional version had none. The two most
   lenient and two most severe raters were flagged in 15.0% (12, 200, per-rater
   intervals), the others in 4.9%. Probable cause: `(1 | rater)` is shrunk and
   the group indicator is 0/1, so what the shrinkage leaves out in the
   reference group is taken up by the rater x focal contrasts. Paired check on
   8 datasets (null, 12 raters, n = 200, 2 chains): slope -0.41 as built,
   +0.11 with the indicator coded -0.5/0.5, +0.08 with fixed rater effects.
   In the simulation R1 and R2 are the most lenient raters, so both are
   shifted up; in two_mixed the signed errors cancel (12, 200: R1 +0.19, R2
   -0.31), which hid it. Polytomous dif_statistic() has no shrunken main
   effect and shows no such trend in dif_anchor_sim. Dichotomous models with
   `(1 | item)` have the same structure, not checked.
2. **The +0.1-0.2 overestimate for `"item"` is explained.** Exact large-sample
   calculation (no MCMC): true anchor 1.145 for a bias of 1, and the same
   factor for a bias of 0.1, so it is not Newton overshoot. It is close to
   K / (K - 1), K = ratings per person (1.32, 1.19, 1.10 for K = 4, 6, 12):
   the artificial bias of the other cells, since the statistic treats each
   cell separately. Median polish has the same limit (1.144); its small error
   in the simulation is an effect of sample size.
3. **Table-level false flags of median polish (6-13%)** are not from too
   narrow intervals: posterior SD / empirical SD is 1.15-1.25. The polished
   estimates have heavy tails (kurtosis 4.7-5.0, true anchor 2.9-3.1). Pure
   normal noise gives the same (9-10% of tables).
4. **`"item_group"`** (approximate large-sample calculation, 6 raters, 4
   items): DIF of 1 in one item for all raters gives 0.81 and -0.27 in the
   three others (mean centring). DIF in one cell only gives 0.62, and -0.21 in
   that rater's other items.
5. No simulation of the interactions has a halo, in the data or the model.
6. Prose to correct. interaction-anchor.qmd: median polish on the means is
   closest to the true anchor in false flags but not in error (0.01, true 0.14,
   Gini 0.15); the ranking differs from the table level (with 6 raters the mean
   flags more than Gini); DIF ranges are now Gini 0.7-2.7%, median 3.8-14.8%.
   interaction-multiplicity.qmd: kurtosis 5.3 is from simulated normal noise,
   not a check fit; all 16 design cells are above 5%, not most; the
   conclusions give Bias detected for 6 raters only (0-2%), 12 raters reach 6%;
   the reasons for the false flags and the overestimate (points 2, 3).
   interaction-group.qmd: the TAM/ConQuest sentence has no source; Rhat > 1.01
   in about 93% of fits and the concentration of divergences in 6 raters are
   not reported; point 1.

### Changes after the audit (2026-12-27, user approved)

- `"group"`: `.fixed_main_effect()` (R/brms_dif.R) replaces `(1 | facet)` with fixed facet
  effects (`contr_sum_zero`) in the refit. Also `(1 | gr(facet))` and
  `(1 | facet/x)`. Random slopes over the facet are kept, with a message.
  Priors of the removed term are dropped. End-to-end check on one dataset ok.
- `"item_group"` removed (code, `common` and `common_draws`, help, vignette,
  README, NEWS, tests). The block and group helpers are in
  dev/interaction_conditional_helpers.R, sourced by the older dev scripts. The
  simplified `.interaction_draw()` gives results identical to the old one.
- Help page: the overestimate K / (K - 1), the two-item limit, the reason for
  fixed effects. The simulation rates for `"group"` were removed (random
  rater effect). To be added from the new run.
- The three qmds corrected and rendered. Large-sample calculation in
  dev/interaction_item_exact.R.
- Host scripts, smoke-tested, main block verified to give the datasets of the
  earlier run: dev/interaction_severity_sim.R (44 conditions: fixed against
  centred, 30% focal, halo) and dev/interaction_item_halo_sim.R (16
  conditions). 100 replications each.
- After the runs: update interaction-group.qmd and interaction-multiplicity.qmd,
  the help page and vignette rates, then the book chapter.

### Results of interaction_severity_sim.R (host run 2026-12-27)

4400 fits, 0 errors, no divergences with fixed rater effects, largest Rhat 1.04.
Written up in dev/interaction-group.qmd, rates in the help page and vignette.

- The trend over rater severity is gone: slopes -0.03, -0.06, -0.02, 0.04
  (random effect: -0.19, -0.56, -0.11, -0.28; order 6/200, 12/200, 6/400,
  12/400). Pooled over three independent sets of datasets with 12 raters and 200
  persons: -0.06 (SE 0.02), at most 0.03 logits for the extreme raters.
- The fixed rater effects had flat priors in this run. The package has set
  normal(0, 5) since 2026-12-29. The estimates change by at most 0.002 logits in
  eight refitted datasets, so the study was not rerun
  (dev/code-review/code-review-2026-12-29.md).
- A centred indicator with a random rater effect is not enough: with 30% focal
  persons its slopes were 0.09 and 0.28, against 0.01 and -0.01 with fixed effects.
- Gini, simultaneous: false flag in 0-6% of the tables (no halo). Power with 12
  raters and 200 persons 15-19% (true anchor 28-42%). The earlier 31-57% was
  raised by the trend.
- Halo SD 0.6 without the halo term: 4-17% of the tables with a false flag
  (Gini), with the term 0-7%.

### Results of interaction_item_halo_sim.R (host run 2026-12-27)

1600 fits, 0 errors. 11 fits (all 6 raters) with Rhat above 1.05, maximum 1.45. Removing
them does not change the ranges. Written up in dev/interaction-multiplicity.qmd.

- Median polish on the posterior means, simultaneous: false flag in 4-11% of the
  tables with the halo term, 4-8% without. Bias of 1 logit flagged in 55-100% and
  52-99%, mean error -0.01 to 0.08 and -0.11 to -0.03.
- Most of the halo cancels in the rater x item bias, which is a comparison within
  a rater's ratings of the same person. It does not in the "group" interaction.

Help page, vignette and book chapter count a rater with differential severity that is
chosen as the Gini anchor as not found (power 15-18% with 12 raters and 200 persons).
dev/interaction-group.qmd leaves the anchor out of the rates (15-19%).
Book chapter drafted 2026-12-27: rasch_book/chapters/bayes-mfrm-interaction.qmd.
