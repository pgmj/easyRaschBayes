# plot_information(): design notes (2026-12-24)

Test information, SEM or conditional reliability across the latent scale,
with credible bands. Counterpart to `RMreliabilityCurve()` in easyRasch2
(same names for `statistic`, same ratio form of the reliability). The default
is `"information"` here and `"sem"` there. Code: `R/information_plot.R`.

## Choices

- **Computed per draw**, then summarised at 161 points. All draws by default
  (about 1 s for 4000 draws, 9 items, 4 categories).
- **Median and equal-tailed interval**, not mean and HDCI. Quantiles follow
  monotone transformations, so SEM is 1/sqrt(information) for the curve and
  the band.
- **Scale**: shifted by one constant, the grand posterior mean of the
  thresholds, as in `plot_targeting()` and `item_parameters()`. The person
  mean is fixed at 0 in the model, so the band includes the uncertainty about
  where the items are relative to the persons. Centring each draw instead
  removes this. PHQ-9 (n = 600): median band width 0.28 instead of 0.51 for
  the information. The constant was kept so that the curve is on the same
  scale as the person locations and the other plots. Documented in the help
  page.
- **Reliability** uses the person SD of the same draw.
- **`items`** selects a short form. The shift is still based on all items, so
  the curves can be compared.
- **Stops** for other links and families (`.non_rasch_reason()`), for the
  hurdle model (two latent variables), and for repeated person x item
  combinations (many-facet designs, where the information depends on the
  number of ratings).
- No benchmark argument. easyRasch2 has one without a default value.

## Checks

- Item information equals `.pcm_item_info()` and P(1 - P) (unit tests).
- PHQ-9 at theta = -4, -2, 0, 2, 4: 0.63, 2.70, 6.28, 3.35, 0.42.
  `RMreliabilityCurve()` (CML): 0.64, 2.67, 6.31, 3.35, 0.41.
- SEM at the WLE of sum scores 5, 13 and 21 agrees with `wle_se` from
  `person_parameters()` to within 0.001.

## Short scales (2026-12-24)

Question: does the problem in Milanzi et al. (2015) also occur here? Two parts.

- **Negative reliability: no.** It comes from their eq. 12,
  1 - mean(SEM^2) / sigma^2 (Lord), not from the information itself. We use
  sigma^2 / (sigma^2 + SEM^2), which is between 0 and 1 in every draw. It is
  also what a normal prior implies: 1 - PSD^2 / sigma^2 with
  PSD^2 = 1 / (information + 1 / sigma^2).
- **1 / sqrt(information) is an approximation for many items: yes**, the same
  as with CML. The posterior draws add the item parameter uncertainty only.

Exact calculation over all sum scores (`dev/information_exact_check.R`), item
parameters and sigma known. SEM against the true SD of the WLE:

| Items | theta | SEM | SD of the WLE | Mean posterior SD |
|---|---|---|---|---|
| PHQ-9, first 2 | 0 | 0.85 | 0.87 | 0.76 |
| PHQ-9, first 2 | 2 | 1.27 | 0.66 | 0.85 |
| PHQ-9, first 4 | 2 | 1.03 | 0.68 | 0.75 |
| PHQ-9, all 9 | 0 | 0.40 | 0.40 | 0.39 |
| PHQ-9, all 9 | 2 | 0.55 | 0.57 | 0.51 |
| PHQ-9, all 9 | 3 | 0.90 | 0.65 | 0.63 |

The WLE is bounded, so its SD is small far out, where its bias is large.

Reliability, 1 - mean(PSD^2) / sigma^2, against the two formulas:

| Items | sigma | Exact | Mean of our curve | Eq. 12 |
|---|---|---|---|---|
| PHQ-9, first 2 | 1.32 | .631 | .621 | .259 |
| PHQ-9, all 9 | 1.32 | .881 | .877 | .846 |
| 6 dichotomous | 0.5 | .204 | .204 | -2.900 |
| 24 dichotomous | 0.5 | .522 | .522 | .084 |

The vignette shows the test information (user decision), with the caveats.

## Not done

- Item information curves, and several item sets in one figure.
- Hurdle PCM and many-facet versions.
- Coverage of the bands has not been studied by simulation.
