# Rasch Partial Credit Model with easyRaschBayes

## Overview

This vignette shows a Rasch analysis of a polytomous questionnaire with
`easyRaschBayes`, using the partial credit model (PCM) fitted with
`brms`. The data are the PHQ-9 depression screener, included in the
package as `phq9`.

The functions work with Bayesian Rasch models fitted with `brms`: the
partial credit model (`acat` family with `thres(gr = item)`), the rating
scale model, the dichotomous Rasch model (`bernoulli` family), and a
hurdle partial credit model for data with many zero responses (see the
[hurdle PCM
vignette](https://pgmj.github.io/easyRaschBayes/dev/articles/hpcm-rasch-analysis.md)).
A code example for the dichotomous model is available
[here](https://pgmj.github.io/reliability.html#rasch-dichotomous-model),
and more detail on Rasch models in `brms` is in Bürkner
([2021](#ref-burkner_bayesian_2021)).

The frequentist counterpart is
[`easyRasch2`](https://pgmj.github.io/easyRasch2/), which uses
conditional maximum likelihood and simulation-based critical values. Its
[Get Started
vignette](https://pgmj.github.io/easyRasch2/articles/easyRasch2.html)
analyses the same `phq9` data, so the two can be read side by side.
Several functions here follow their `easyRasch2` counterparts, for
example
[`plot_icc()`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_icc.md)
(`RMitemICCPlot()`) and
[`plot_targeting()`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_targeting.md)
(`RMtargeting()`). Each function has documentation and example code, see
`?function_name`.

The sections follow the four requirements of a Rasch model ([Christensen
et al. 2013](#ref-christensen_rasch_2013); [Christensen et al.
2021](#ref-christensen_psychometric_2021)):

1.  **Unidimensionality** — the items measure a single latent variable.
2.  **Local independence** — given the latent variable, item responses
    are independent of each other.
3.  **Ordered response categories** — moving up the latent variable
    increases the probability of higher categories.
4.  **Invariance (no differential item functioning)** — item parameters
    are the same across relevant groups and variables, here gender and
    age.

They are followed by descriptors that are usually reported alongside the
four requirements:

- Targeting — how well person and item locations overlap on the latent
  variable.
- Reliability — how precisely the scale separates respondents.
- Item and person parameters — item thresholds, person locations, and a
  table from sum score to person location.

``` r

library(easyRaschBayes)
library(brms)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
```

## Data

`phq9` holds 600 respondents to the PHQ-9 ([Kroenke et al.
2001](#ref-kroenke_phq9_2001)) in the U.S. National Health and Nutrition
Examination Survey (NHANES, September 2024 release), with complete
responses on all nine items. Respondents with a sum score of zero were
reduced by hand, so symptom levels are much higher than in the NHANES
population. See
[`?phq9`](https://pgmj.github.io/easyRaschBayes/dev/reference/phq9.md),
and the `phq9_nhanes` data for a random sample. Each item is scored 0
(“Not at all”), 1 (“Several days”), 2 (“More than half the days”) and 3
(“Nearly every day”).

``` r

data(phq9)
items <- phq9[, 1:9]

item_desc <- c(
  q1 = "Little interest or pleasure in doing things",
  q2 = "Feeling down, depressed, or hopeless",
  q3 = "Trouble falling or staying asleep, or sleeping too much",
  q4 = "Feeling tired or having little energy",
  q5 = "Poor appetite or overeating",
  q6 = "Feeling bad about yourself, or that you are a failure",
  q7 = "Trouble concentrating on things",
  q8 = "Moving or speaking slowly, or being fidgety or restless",
  q9 = "Thoughts that you would be better off dead, or of hurting yourself"
)
resp_labels <- c("Not at all", "Several days", "More than half the days",
                 "Nearly every day")

summary(rowSums(items))
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>    0.00   10.00   16.00   15.41   21.00   27.00
table(phq9$gender, useNA = "ifany")
#> 
#> Female   Male   <NA> 
#>    426    143     31
```

| item | description                                                        |
|:-----|:-------------------------------------------------------------------|
| q1   | Little interest or pleasure in doing things                        |
| q2   | Feeling down, depressed, or hopeless                               |
| q3   | Trouble falling or staying asleep, or sleeping too much            |
| q4   | Feeling tired or having little energy                              |
| q5   | Poor appetite or overeating                                        |
| q6   | Feeling bad about yourself, or that you are a failure              |
| q7   | Trouble concentrating on things                                    |
| q8   | Moving or speaking slowly, or being fidgety or restless            |
| q9   | Thoughts that you would be better off dead, or of hurting yourself |

### Descriptive plots

Before fitting a model it is good to look at the response distributions.
The plotting functions take wide data, one column per item.

``` r

plot_stackedbars(items)
```

![\*\*Figure 1.\*\* \*Response distribution per
item\*](figures/pcm-data-viz-1.png)

**Figure 1.** *Response distribution per item*

[`plot_tile()`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_tile.md)
and
[`plot_bars()`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_bars.md)
show the same data in other forms.

### Long format

`brms` needs long data, one row per person and item. The `acat` family
expects response categories starting at 1, so we add 1 to every
response. The functions in this package score the responses from 0 again
in their output.

``` r

df_pcm <- phq9 %>%
  rownames_to_column("id") %>%
  select(id, gender, starts_with("q")) %>%
  pivot_longer(starts_with("q"), names_to = "item",
               values_to = "response") %>%
  mutate(response = response + 1)

head(df_pcm)
#> # A tibble: 6 × 4
#>   id    gender item  response
#>   <chr> <fct>  <chr>    <dbl>
#> 1 1     Female q1           4
#> 2 1     Female q2           4
#> 3 1     Female q3           4
#> 4 1     Female q4           4
#> 5 1     Female q5           4
#> 6 1     Female q6           4
```

## Fitting the PCM

The model is fitted once and saved. The chunk below shows the call,
which is not run when the vignette is built. The saved model is loaded
instead.

``` r

prior_pcm <- prior("normal(0, 3)", class = "Intercept") +
  prior("normal(0, 3)", class = "sd", group = "id")
```

``` r

fit_pcm <- brm(
  response | thres(gr = item) ~ 1 + (1 | id),
  data   = df_pcm,
  family = acat,
  prior  = prior_pcm,
  chains = 4, cores = 4, iter = 2000
)
saveRDS(fit_pcm, "fits/fit_pcm_phq9.rds")
```

``` r

fit_pcm <- readRDS("fits/fit_pcm_phq9.rds")
```

`thres(gr = item)` gives each item its own thresholds, which makes this
a partial credit model. `(1 | id)` is the person location.

For a rating scale model, where all items share the same distances
between thresholds and differ only in location, drop `thres(gr = item)`
and add an item effect instead. The thresholds are then common to all
items, and each item’s location is shifted by its coefficient:

``` r

fit_rsm <- brm(
  response ~ 1 + item + (1 | id),
  data   = df_pcm,
  family = acat,
  prior  = prior("normal(0, 3)", class = "Intercept") +
    prior("normal(0, 3)", class = "b") +
    prior("normal(0, 3)", class = "sd", group = "id"),
  chains = 4, cores = 4, iter = 2000
)
```

The functions in this package accept this model in the same way.
[`loo_compare()`](https://mc-stan.org/loo/reference/loo_compare.html)
can then be used to compare it with the partial credit model.

### A faster backend (optional)

`brms` 2.24.0 added `backend = "stanli"`, which samples without
compiling the Stan model and needs no C++ toolchain. stanli is not on
CRAN. Install it once:

``` r

install.packages("stanli", repos = "https://seantalts.r-universe.dev")
stanli::stanli_install()  # downloads the prebuilt Stan runtime
```

Then add `backend = "stanli"` to any
[`brm()`](https://paulbuerkner.com/brms/reference/brm.html) call:

``` r

fit_pcm <- brm(
  response | thres(gr = item) ~ 1 + (1 | id),
  data = df_pcm, family = acat, prior = prior_pcm,
  chains = 4, cores = 4, iter = 2000,
  backend = "stanli"
)
```

The functions in this package work the same with either backend. The
draws differ between backends even with the same `seed`, so results
agree only up to Monte Carlo error. stanli may print informational
messages from Stan during warmup. `show_messages = FALSE` in
[`brm()`](https://paulbuerkner.com/brms/reference/brm.html) hides them,
and the `brms` warnings about divergences, Rhat and ESS still appear.

## Priors and convergence

Before the results are interpreted, we check that the sampler has
converged and that the priors are reasonable for the scale. Winter et
al. ([2025](#ref-winter_tutorial_2025)) describe these steps as parts of
a Bayesian workflow for item response models.

### Convergence

The table shows the five item thresholds with the lowest effective
sample size, and the standard deviation (SD) of the person locations.

``` r

pars <- c(grep("^b_Intercept", variables(fit_pcm), value = TRUE),
          "sd_id__Intercept")

estimates <- posterior::summarise_draws(
  as_draws_df(fit_pcm, variable = pars),
  "mean", "sd", "mcse_mean", "rhat", "ess_bulk", "ess_tail"
)

estimates %>%
  arrange(variable != "sd_id__Intercept", ess_bulk) %>%
  head(6) %>%
  knitr::kable(digits = 3)
```

| variable            |   mean |    sd | mcse_mean |  rhat | ess_bulk | ess_tail |
|:--------------------|-------:|------:|----------:|------:|---------:|---------:|
| sd_id\_\_Intercept  |  1.315 | 0.054 |     0.002 | 1.000 | 1054.510 | 1970.254 |
| b_Intercept\[q3,3\] | -0.222 | 0.124 |     0.004 | 1.002 | 1146.514 | 1924.168 |
| b_Intercept\[q1,2\] |  0.181 | 0.129 |     0.004 | 1.002 | 1177.535 | 2615.504 |
| b_Intercept\[q8,1\] |  0.462 | 0.123 |     0.004 | 1.002 | 1205.962 | 1760.605 |
| b_Intercept\[q9,1\] |  0.302 | 0.123 |     0.004 | 1.001 | 1222.544 | 2747.571 |
| b_Intercept\[q7,3\] |  0.094 | 0.125 |     0.004 | 1.001 | 1262.031 | 2814.136 |

``` r


# Largest Rhat of all parameters, including the person locations
max(rhat(fit_pcm), na.rm = TRUE)
#> [1] 1.005907

# Number of divergent transitions
sum(subset(nuts_params(fit_pcm), Parameter == "divergent__")$Value)
#> [1] 0
```

- `rhat` compares the chains with each other, and is close to 1 when
  they agree ([Vehtari et al. 2021](#ref-vehtari_rank_2021)).
- `ess_bulk` and `ess_tail` are the effective numbers of independent
  draws for the center and the tails of the posterior distribution.
- `mcse_mean` is the Monte Carlo standard error of the posterior mean,
  in logits. It should be small compared with `sd`, the posterior
  standard deviation. More iterations reduce it.
- Divergent transitions mean that the sampler had problems with parts of
  the posterior distribution, and the estimates may then be biased.

Here all Rhat values are close to 1, there are no divergent transitions,
and the Monte Carlo errors are below 0.004 logits, much smaller than the
posterior standard deviations.
[`brm()`](https://paulbuerkner.com/brms/reference/brm.html) gives a
warning when it finds problems of this kind. `plot(fit_pcm)` shows the
chains.

### Prior sensitivity

The next question is whether the priors affect the estimates. The
`priorsense` package ([Kallioinen et al.
2026](#ref-kallioinen_priorsense_2026)) answers it without refitting the
model. It makes the prior slightly stronger or weaker and calculates how
the posterior distribution changes, by reweighting the existing draws
([Kallioinen et al. 2024](#ref-kallioinen_detecting_2024)). The same is
done for the likelihood. Install it with
`install.packages("priorsense")`.

``` r

sensitivity <- priorsense::powerscale_sensitivity(fit_pcm, variable = pars)

sensitivity %>%
  as.data.frame() %>%
  arrange(desc(prior)) %>%
  head(6) %>%
  knitr::kable(digits = 3)
```

| variable            | prior | likelihood | diagnosis |
|:--------------------|------:|-----------:|:----------|
| b_Intercept\[q4,1\] | 0.018 |      0.355 | \-        |
| b_Intercept\[q1,1\] | 0.014 |      0.316 | \-        |
| b_Intercept\[q2,1\] | 0.013 |      0.328 | \-        |
| sd_id\_\_Intercept  | 0.012 |      0.885 | \-        |
| b_Intercept\[q6,1\] | 0.011 |      0.330 | \-        |
| b_Intercept\[q7,1\] | 0.011 |      0.338 | \-        |

The table shows the six parameters that are most sensitive to the prior.
A high value for `prior` means that the estimate depends on the prior.
If `likelihood` is high as well, the prior and the data may disagree. If
`prior` is high and `likelihood` is low, the data say little about the
parameter, which can happen when few respondents use a category.
`diagnosis` flags values above 0.05, which the authors describe as a
guide and not a strict limit.

It is easier to judge the size of the effect in logits. Here the prior
is made half as strong and twice as strong. For a normal prior this is
the same as changing its standard deviation, from 3 to about 4.2 and
2.1.

``` r

scaled_mean <- function(alpha) {
  scaled <- priorsense::powerscale(fit_pcm, component = "prior",
                                   alpha = alpha, variable = pars)
  posterior::summarise_draws(scaled, "mean")$mean
}

estimates %>%
  transmute(variable, mean, sd,
            change_weaker   = scaled_mean(0.5) - mean,
            change_stronger = scaled_mean(2) - mean) %>%
  arrange(desc(abs(change_stronger))) %>%
  head(6) %>%
  knitr::kable(digits = 3)
```

| variable            |   mean |    sd | change_weaker | change_stronger |
|:--------------------|-------:|------:|--------------:|----------------:|
| b_Intercept\[q4,1\] | -2.902 | 0.250 |        -0.014 |           0.028 |
| b_Intercept\[q1,1\] | -2.392 | 0.174 |        -0.008 |           0.015 |
| b_Intercept\[q2,1\] | -2.224 | 0.175 |        -0.007 |           0.014 |
| b_Intercept\[q3,1\] | -1.892 | 0.175 |        -0.007 |           0.013 |
| b_Intercept\[q7,1\] | -1.717 | 0.167 |        -0.006 |           0.013 |
| b_Intercept\[q6,1\] | -1.712 | 0.166 |        -0.006 |           0.012 |

No parameter is flagged, and the largest change is 0.03 logits, for the
first threshold of `q4`. That is small compared with its posterior
standard deviation of 0.25. This threshold is the one furthest from 0,
where the prior is centered, and few respondents chose the lowest
category. The priors have little influence on these results.

Three things to know when using this check:

- Only the priors set in
  [`brm()`](https://paulbuerkner.com/brms/reference/brm.html) are
  changed. The normal distribution of person locations is part of the
  model and is not changed, so the check does not show how much the EAP
  person locations are shrunk towards the mean.
- The prior becomes wider or narrower but keeps its center. To see the
  effect of a prior with another center or shape, refit the model with
  that prior.
- The check should not be used to adjust the priors until nothing is
  flagged. A prior that is based on earlier knowledge is meant to affect
  the results.

With small samples or rarely used response categories the priors matter
more. Report the priors and the result of this check together with the
estimates.

## 1. Unidimensionality

### Item fit: conditional infit

[`infit_statistic()`](https://pgmj.github.io/easyRaschBayes/dev/reference/infit_statistic.md)
computes infit (and optionally outfit, see Müller
([2020](#ref-muller_item_2020))) mean squares for each item, conditional
on each person’s total score, as in
[`iarm::out_infit()`](https://rdrr.io/pkg/iarm/man/out_infit.html). For
the same item parameters the observed values are the same as iarm’s. The
function compares them with data replicated from the model, also
conditional on the total score.

The `ndraws_use` argument limits the number of posterior draws used,
which makes exploration faster. For final results, use all draws
(`ndraws_use = NULL`, the default).

``` r

fit_stats <- infit_statistic(fit_pcm, ndraws_use = 500)

infit_results <- infit_post(fit_stats)
infit_results$summary
#> # A tibble: 9 × 4
#>   item  infit_obs infit_rep infit_ppp
#>   <chr>     <dbl>     <dbl>     <dbl>
#> 1 q1        0.95      1.00      0.162
#> 2 q2        0.784     0.998     0    
#> 3 q3        1.24      1         1    
#> 4 q4        0.833     1         0.01 
#> 5 q5        1.08      0.999     0.88 
#> 6 q6        0.904     1.00      0.056
#> 7 q7        0.995     1         0.48 
#> 8 q8        1.27      1.00      0.998
#> 9 q9        1.33      1.00      1
infit_results$plot
```

![\*\*Figure 2.\*\* \*Observed and replicated
infit\*](figures/pcm-infit-1.png)

**Figure 2.** *Observed and replicated infit*

`infit_obs` is the observed infit and `infit_rep` the infit of
replicated data. Values above 1 mean more variation in the responses
than the model expects (underfit), which can indicate
multidimensionality. Values below 1 mean less (overfit), which can come
with local dependence. `infit_ppp` is the proportion of posterior draws
where the observed infit exceeds the replicated one. Values near 0.5
indicate good fit, values near 1 underfit, and values near 0 overfit.

The ppp flags misfit less often than its nominal level, because the item
parameters are estimated from the same data. In simulations under a
fitting model it rarely came close to 0 or 1, so misfit can go
undetected. We therefore also use the item-restscore association below,
whose ppp was close to uniform in the same simulations ([simulation
study](https://pgmj.github.io/rasch_book/chapters/bayes-item-fit.html)).
The ppp is not a measure of the size of misfit.

Three items underfit: `q9` (thoughts of self-harm, infit about 1.33),
`q8` (moving slowly or restless, 1.27) and `q3` (sleep, 1.24), all with
`infit_ppp` near 1. Two overfit: `q2` (feeling down, 0.78) and `q4`
(feeling tired, 0.83). Since the ppp flags misfit less often than its
nominal level, values this close to 0 or 1 are clear signals, but they
should not be read item by item. Infit is relative to the other items.
An item in a strongly dependent pair usually overfits, and that makes
the remaining items look more underfit than they would otherwise. `q2`
is part of the strongest dependent pair (see local dependence below), so
fit should be checked again after the dependence is dealt with, for
example by removing one item of the pair.

### Item-restscore association

[`item_restscore_statistic()`](https://pgmj.github.io/easyRaschBayes/dev/reference/item_restscore_statistic.md)
computes Goodman-Kruskal’s gamma between each item and the rest score
(the total score minus the item), and compares it with the gamma
expected under the model given the total scores ([Kreiner
2011](#ref-kreiner_note_2011)). The expected value differs between
items, since it depends on item locations and targeting. An observed
gamma above the expected value means the item discriminates more than
the model implies, and below it less. `ppp` is a posterior predictive
p-value from data replicated conditional on each person’s total score.
Values near 1 mean a stronger association than expected, and near 0 a
weaker one. `p_adj` is two-sided and adjusted for the number of items,
so small values flag a departure in either direction.

``` r

rest_stats <- item_restscore_statistic(fit_pcm, ndraws_use = 500)

rest_results <- item_restscore_post(rest_stats)
rest_results$summary
#> # A tibble: 9 × 6
#>   item  gamma_obs gamma_exp gamma_diff   ppp p_adj
#>   <chr>     <dbl>     <dbl>      <dbl> <dbl> <dbl>
#> 1 q1        0.658     0.62       0.039 0.938 0.7  
#> 2 q2        0.725     0.624      0.101 1     0    
#> 3 q3        0.569     0.629     -0.06  0     0.048
#> 4 q4        0.712     0.617      0.095 1     0    
#> 5 q5        0.62      0.623     -0.003 0.392 1    
#> 6 q6        0.69      0.627      0.063 0.992 0.058
#> 7 q7        0.642     0.624      0.019 0.774 0.996
#> 8 q8        0.55      0.635     -0.085 0     0    
#> 9 q9        0.59      0.638     -0.048 0.02  0.25
rest_results$plot
```

![\*\*Figure 3.\*\* \*Observed and expected item-restscore
gamma\*](figures/pcm-restscore-1.png)

**Figure 3.** *Observed and expected item-restscore gamma*

Item-restscore agrees with infit for four of the five items. `q2` and
`q4` have a stronger association with the rest score than expected
(`p_adj` near 0), and `q8` and `q3` a weaker one. `q9` has a weaker
association than expected as well (`ppp` 0.02), but after adjustment for
the number of items it is not flagged (`p_adj` 0.25). `q6` leans towards
overfit (`ppp` 0.99, `p_adj` 0.06).

### Conditional item characteristic curves

[`plot_icc()`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_icc.md)
compares the model-expected item score with the observed mean item score
in class intervals of the total score. Persons with the minimum or
maximum total score are left out. By default the respondents are split
into `class_intervals = 5` groups of about equal size
(`method = "quantile"`). Other options are equal-width groups
(`"width"`), one group per total score (`"score"`), or groups set by
hand (`"manual"` with `score_breaks`). Tied total scores can give fewer
quantile groups than requested, and the caption states the grouping that
was used.

``` r

plot_icc(fit_pcm)
```

![\*\*Figure 4.\*\* \*Conditional item characteristic
curves\*](figures/pcm-icc-1.png)

**Figure 4.** *Conditional item characteristic curves*

The curves show the same items. The observed points of `q8` and `q9` are
flatter than the model curve, above it in the middle and below it at the
top, which is what underfit looks like. `q2` and `q4` are slightly
steeper than the curve.

### Residual PCA

[`plot_residual_pca()`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_residual_pca.md)
runs a principal components analysis of the person-item residuals and
plots the loadings on the first residual contrast against the item
locations, with the uncertainty of both.

``` r

pca <- plot_residual_pca(fit_pcm, ndraws_use = 500)
pca$eigenvalue
#> # A tibble: 1 × 6
#>   eigenvalue_obs eigenvalue_rep eigenvalue_diff   ppp var_explained_obs
#>            <dbl>          <dbl>           <dbl> <dbl>             <dbl>
#> 1           1.66           1.24           0.424     1             0.181
#> # ℹ 1 more variable: var_explained_rep <dbl>
pca$plot
```

![\*\*Figure 5.\*\* \*Loadings on the first residual contrast and item
locations\*](figures/pcm-pca-1.png)

**Figure 5.** *Loadings on the first residual contrast and item
locations*

`ppp` in `pca$eigenvalue` is the proportion of draws where the observed
largest eigenvalue exceeds the replicated one. Values near 1 suggest
more structure in the residuals than the model implies. Items with
loadings of opposite sign on the first contrast are candidates for a
second dimension.

The observed first eigenvalue (1.66) is larger than the replicated one
(1.24) in every draw. The loadings separate `q3`, `q5` and `q4` (sleep,
appetite and tiredness) from `q9`, `q2`, `q6` and `q1` (self-harm
thoughts, feeling down, feeling bad about yourself and little interest).
The somatic items share something the model does not capture, and so do
the mood items.

## 2. Local independence

[`q3_statistic()`](https://pgmj.github.io/easyRaschBayes/dev/reference/q3_statistic.md)
computes Yen’s Q3 ([Yen 1984](#ref-yen_scaling_1984)), the correlation
between the residuals of each pair of items. Given the latent variable,
residuals should be uncorrelated, and pairs with higher correlations
than the model replicates suggest local dependence ([Levy et al.
2009](#ref-levy_posterior_2009)). As for infit and item-restscore, the
residuals are taken from the expected responses given each person’s
total score. Given the total score, a person’s residuals sum to zero, so
Q3 centres on about -1/(k-1), here -0.125, rather than on 0
([Christensen et al. 2017](#ref-christensen2017)). The replicated values
have the same centre, so `q3_diff` (observed minus replicated) is the
quantity to read. `q3_ppp` near 1 flags a pair, and `q3_p_adj` adjusts
for the 36 pairs, with small values flagging a pair. The dashed line in
the plot is the mean replicated Q3.

``` r

q3_stats <- q3_statistic(fit_pcm, ndraws_use = 500)

q3_results <- q3_post(q3_stats)
q3_results$summary
#> # A tibble: 36 × 8
#>    item_pair item_1 item_2 q3_obs q3_rep q3_diff q3_ppp q3_p_adj
#>    <chr>     <chr>  <chr>   <dbl>  <dbl>   <dbl>  <dbl>    <dbl>
#>  1 q1 : q2   q1     q2      0.239 -0.121   0.361  1        0    
#>  2 q3 : q5   q3     q5      0.075 -0.139   0.214  1        0    
#>  3 q3 : q4   q3     q4      0.062 -0.128   0.19   1        0    
#>  4 q7 : q8   q7     q8      0.066 -0.115   0.181  1        0    
#>  5 q2 : q9   q2     q9      0.049 -0.123   0.171  1        0    
#>  6 q2 : q6   q2     q6      0.016 -0.132   0.148  1        0.006
#>  7 q4 : q5   q4     q5     -0.01  -0.123   0.113  0.996    0.11 
#>  8 q6 : q9   q6     q9     -0.003 -0.115   0.112  1        0.072
#>  9 q8 : q9   q8     q9     -0.109 -0.196   0.086  0.958    0.744
#> 10 q1 : q4   q1     q4     -0.023 -0.105   0.082  0.984    0.568
#> # ℹ 26 more rows
q3_results$plot
```

![\*\*Figure 6.\*\* \*Q3 residual correlations\*](figures/pcm-q3-1.png)

**Figure 6.** *Q3 residual correlations*

In the plot, the grey distributions are the replicated Q3 and the points
are the observed Q3. The observed values vary little across draws,
because the residuals given the total score depend only on the item
parameters, which 600 persons estimate precisely. The replicated values
also vary through the sampling of new responses, so they are wider. Each
pair has its own expected value, so the grey distributions are not all
centred on the dashed line.

The largest difference by far is for `q1` and `q2`, the two core
symptoms of depression (little interest and feeling down), with an
observed Q3 of 0.24 against about -0.12 replicated. Next, with
differences of about 0.15 to 0.2, are `q3` with `q5` and with `q4`, `q7`
with `q8`, `q2` with `q9`, and `q2` with `q6`. All six have `q3_p_adj`
below .05, and they match the two groups in the residual PCA. `q4` with
`q5` and `q6` with `q9` follow at about 0.11, with `q3_ppp` near 1 but
`q3_p_adj` above .05.

Pairs with lower residual correlations than replicated are also worth a
look. When items form two groups, items within a group have residual
correlations above the replicated ones and items from different groups
below. Here the lowest pairs, about 0.12 to 0.21 below the replicated
values, are mostly one somatic and one mood item: `q4` with `q9`, `q2`
with `q8`, `q2` with `q5`, `q5` with `q9` and `q3` with `q9`. Together
with the positive pairs and the residual PCA, this points to a somatic
and a mood dimension rather than to dependence between single pairs of
items.

## 3. Ordered response categories

[`plot_ipf()`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_ipf.md)
shows the probability of each response category across the latent
variable, with the uncertainty as a shaded band. Where two adjacent
curves cross is the threshold between them. A category whose curve is
never the highest is never the most likely response at any location.

``` r

plot_ipf(fit_pcm, theta_range = c(-5, 5))
```

![\*\*Figure 7.\*\* \*Item category probability
functions\*](figures/pcm-ipf-1.png)

**Figure 7.** *Item category probability functions*

[`item_parameters()`](https://pgmj.github.io/easyRaschBayes/dev/reference/item_parameters.md)
reports the thresholds, and whether they are in order:

``` r

ipar <- item_parameters(fit_pcm)
knitr::kable(ipar$locations_wide, digits = 2)
```

| item |    t1 |    t2 |    t3 | location |
|:-----|------:|------:|------:|---------:|
| q4   | -2.46 | -0.55 | -0.09 |    -1.03 |
| q3   | -1.45 |  0.01 |  0.22 |    -0.41 |
| q6   | -1.27 | -0.08 |  0.32 |    -0.34 |
| q2   | -1.78 |  0.28 |  0.51 |    -0.33 |
| q7   | -1.27 |  0.02 |  0.54 |    -0.24 |
| q5   | -1.09 | -0.07 |  0.68 |    -0.16 |
| q1   | -1.95 |  0.62 |  0.96 |    -0.12 |
| q9   |  0.74 |  1.63 |  1.31 |     1.23 |
| q8   |  0.90 |  1.60 |  1.71 |     1.40 |

``` r

ipar$threshold_order
#> # A tibble: 9 × 4
#>   item  n_thresholds ordered prob_disordered
#>   <chr>        <int> <lgl>             <dbl>
#> 1 q1               3 TRUE             0.0525
#> 2 q2               3 TRUE             0.125 
#> 3 q3               3 TRUE             0.162 
#> 4 q4               3 TRUE             0.0118
#> 5 q5               3 TRUE             0     
#> 6 q6               3 TRUE             0.0243
#> 7 q7               3 TRUE             0.0048
#> 8 q8               3 TRUE             0.336 
#> 9 q9               3 FALSE            0.880
```

The thresholds are in order for all items except `q9`, where the
posterior probability that they are disordered is 0.88. Thresholds 2 and
3 of `q9` are disordered, so “More than half the days” is never the most
likely response to that item. Together with `q8`, it is the item fewest
people endorse at all.

### Calibration of the response categories

Threshold order describes the estimates, not the responses.
[`plot_calibration()`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_calibration.md)
checks the predicted probabilities of the events “response in category k
or higher”, one panel per item and event ([Säilynoja et al.
2025](#ref-sailynoja_recommendations_2025)). The observed 0/1 events are
smoothed against the predicted probabilities with isotonic regression
(PAV), which gives the conditional event probability. A calibrated item
gives a curve close to the diagonal. The grey band shows where the
curves of data simulated from the model fall. The bars at the bottom of
each panel show how the predicted probabilities are distributed. Where
they are low or missing, the curve rests on few responses.

By default the predictions are leave-one-out (LOO) predictions.
In-sample predictions use each response in the estimate of its own
person’s location, and in simulations they made correct models look
miscalibrated (curves steeper than the diagonal), while an item with low
discrimination looked best. With LOO the curves of correct models were
close to the diagonal. See
[`?plot_calibration`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_calibration.md)
for the numbers, and the [simulation
study](https://pgmj.github.io/rasch_book/chapters/bayes-pav-calibration.html).

``` r

plot_calibration(fit_pcm, ndraws_use = 500)
#> 32 of 5400 responses have Pareto k above 0.63, so their LOO predictions are unreliable. They are flagged in the pareto_k column of output = "data".
```

![\*\*Figure 8.\*\* \*PAV-adjusted calibration of the response category
events, LOO predictions\*](figures/pcm-calibration-1.png)

**Figure 8.** *PAV-adjusted calibration of the response category events,
LOO predictions*

A curve flatter than the diagonal means that the model’s predictions are
too extreme for that event, as for an item that discriminates less than
the model assumes. A curve steeper than the diagonal means the opposite.
The curves of `q8` and `q9` are below the diagonal at high predictions
for the two upper events, so persons with high locations use the top
categories of these items less often than predicted. `q3` is above the
diagonal at low predictions for the lowest event. These three items are
the ones that underfit by infit. The curves of `q2` and `q4` are steeper
than the diagonal for the lowest event, which agrees with their overfit.
As with infit, misfit is relative: items that discriminate less make the
others look steeper. An item can depart because of its categories or
because it discriminates less than the others, so read this plot
together with item fit.

`by = "pooled"` gives one panel per event with all items together, and
`output = "data"` returns the curves, the band and the share of
responses outside it. The band is pointwise, so some points of a correct
model fall outside it. Read the shape of the curve rather than single
points.

The message about Pareto k concerns the LOO predictions. With 500 draws,
fewer than 1% of the responses have k above the cutoff. About half of
them are responses to `q8` and `q9`, at most 2% of either item’s
responses. Leaving them out changes those two curves by about 0.01 on
average.

## 4. Invariance: differential item functioning

### DIF by gender

[`dif_statistic()`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_statistic.md)
refits the model with item-specific differences between two groups, here
women and men, and summarises the posterior of each item’s DIF. A
difference in the latent means of the groups (impact) is estimated
separately. DIF and impact can only be separated relative to an anchor.
By default this is the single item chosen with the Gini criterion
([Strobl et al. 2021](#ref-strobl_anchor_2021)), the point where most
items’ DIF overlaps, so DIF is relative to that item. Positive DIF means
that the second group (here `"Male"`) gives higher responses to the item
than the first group at the same level of depression, that is, reports
the symptom more often or as more frequent. The 31 respondents without
gender are left out.

``` r

df_dif <- df_pcm %>% filter(!is.na(gender))

dif <- dif_statistic(fit_pcm, group_var = gender, data = df_dif, rope = 0,
                     cores = 4, refresh = 0, seed = 2024)
saveRDS(dif, "fits/dif_gender_phq9.rds")
```

The DIF model takes a few minutes to fit, so as for the main model, the
saved result is loaded here.

``` r

dif <- readRDS("fits/dif_gender_phq9.rds")
```

``` r

dif$impact
#> # A tibble: 1 × 4
#>   estimate    sd  lower upper
#>      <dbl> <dbl>  <dbl> <dbl>
#> 1  -0.0505 0.176 -0.401 0.283
dif$summary
#> # A tibble: 9 × 9
#>   item  dif_estimate dif_sd dif_lower dif_upper     pd rope_percentage flag     
#>   <chr>        <dbl>  <dbl>     <dbl>     <dbl>  <dbl>           <dbl> <chr>    
#> 1 q1         0.318    0.188   -0.0541     0.682  0.955              NA Inconclu…
#> 2 q2         0.534    0.183    0.189      0.903  0.998              NA DIF like…
#> 3 q3         0.174    0.181   -0.191      0.537  0.836              NA Inconclu…
#> 4 q4        -0.139    0.192   -0.508      0.242  0.767              NA Inconclu…
#> 5 q5        -0.219    0.179   -0.580      0.131  0.886              NA Inconclu…
#> 6 q6         0        0        0          0     NA                  NA Anchor   
#> 7 q7         0.00919  0.183   -0.350      0.385  0.511              NA Inconclu…
#> 8 q8         0.0802   0.189   -0.293      0.446  0.664              NA Inconclu…
#> 9 q9         0.470    0.183    0.107      0.835  0.995              NA DIF like…
#> # ℹ 1 more variable: anchor <lgl>
dif$plot
```

![\*\*Figure 9.\*\* \*DIF by gender\*](figures/pcm-dif-1.png)

**Figure 9.** *DIF by gender*

The anchor criterion shows which items the groups could be aligned at.
Each peak is an item, and the highest is the anchor. Several peaks of
similar height would mean that different sets of items agree with each
other.

``` r

dif$anchor_criterion
#> # A tibble: 9 × 4
#>   item      dif  gini gini_pick_percentage
#>   <chr>   <dbl> <dbl>                <dbl>
#> 1 q1     0.182  0.329                 9.57
#> 2 q2     0.397  0.351                 4.78
#> 3 q3     0.0378 0.325                10.4 
#> 4 q4    -0.275  0.428                12.2 
#> 5 q5    -0.356  0.392                 9.15
#> 6 q6    -0.136  0.466                17.0 
#> 7 q7    -0.127  0.465                16.6 
#> 8 q8    -0.0563 0.404                14.0 
#> 9 q9     0.334  0.369                 6.18
dif$anchor_plot
```

![\*\*Figure 10.\*\* \*Gini anchor
criterion\*](figures/pcm-dif-anchor-1.png)

**Figure 10.** *Gini anchor criterion*

Here the criterion is highest at `q6` and almost as high at `q7` (0.466
and 0.465), and the two items have almost the same DIF relative to the
mean of all items (-0.14 and -0.13). No item has the highest criterion
in more than 17% of the posterior draws, so the anchor point is not
sharply determined.
[`dif_reanchor()`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_reanchor.md)
applies another anchor to the same posterior draws without refitting the
model. How the choice of anchor affects the results is described in a
[simulation
study](https://pgmj.github.io/rasch_book/chapters/bayes-dif.html). Here
both items are used:

``` r

dif_q67 <- dif_reanchor(dif, anchor_items = c("q6", "q7"))
dif_q67$summary
#> # A tibble: 9 × 9
#>   item  dif_estimate dif_sd dif_lower dif_upper    pd rope_percentage flag      
#>   <chr>        <dbl>  <dbl>     <dbl>     <dbl> <dbl>           <dbl> <chr>     
#> 1 q1         0.313   0.164    -0.0106    0.637  0.972              NA Inconclus…
#> 2 q2         0.529   0.159     0.225     0.851  1.000              NA DIF likely
#> 3 q3         0.170   0.157    -0.148     0.472  0.864              NA Inconclus…
#> 4 q4        -0.143   0.170    -0.478     0.196  0.805              NA Inconclus…
#> 5 q5        -0.224   0.156    -0.531     0.0792 0.921              NA Inconclus…
#> 6 q6        -0.00459 0.0914   -0.192     0.175  0.511              NA Inconclus…
#> 7 q7         0.00459 0.0914   -0.175     0.192  0.511              NA Inconclus…
#> 8 q8         0.0756  0.163    -0.240     0.393  0.683              NA Inconclus…
#> 9 q9         0.466   0.159     0.158     0.776  0.998              NA DIF likely
#> # ℹ 1 more variable: anchor <lgl>
dif_q67$impact
#> # A tibble: 1 × 4
#>   estimate    sd  lower upper
#>      <dbl> <dbl>  <dbl> <dbl>
#> 1  -0.0459 0.152 -0.351 0.250
```

`rope = 0` reports the posteriors without a region of practical
equivalence. Whether a DIF of a given size matters depends on how the
scores are used, for example through its effect on person locations, so
there is no general cut-off.

The conditional item characteristic curves can be split by group, with
the partial gamma for each item, which measures the association between
item response and group within total-score strata:

``` r

plot_icc(fit_pcm, dif_var = gender, dif_data = df_pcm)
```

![\*\*Figure 11.\*\* \*Conditional ICCs by
gender\*](figures/pcm-dif-icc-1.png)

**Figure 11.** *Conditional ICCs by gender*

The difference in latent means between men and women (impact) is small
and uncertain, about -0.05 logits with an interval from -0.40 to 0.28.
Relative to the anchor, men report `q2` (feeling down) more often than
women with the same level of depression, a difference of about 0.53
logits. The same holds for `q9` (thoughts of being better off dead or of
self-harm), by about 0.47 logits. For both items the interval excludes
zero and the probability of direction is above 0.99, so the sign is
clear, while the size is not: the intervals are about 0.7 logits wide.
Men also tend to report `q1` (little interest) more often and `q5`
(appetite) less often than women with the same level of depression, by
about 0.3 and 0.2 logits, but with intervals that include zero. With
`q6` and `q7` together as anchor, the estimates move by less than 0.01
logits and the intervals get somewhat narrower, so the conclusions do
not depend on which of the two is the anchor. The partial gamma in the
curves points the same way for `q2` (0.41) and `q5` (-0.29). Whether
differences of this size matter can be judged by their effect on the
person locations, for example by comparing the persons’ locations with
and without the items.

### DIF by age

For a numeric variable such as age, `covariate_var` replaces
`group_var`, and age does not have to be cut into groups. DIF and impact
are assumed to change linearly with age. Both are reported as the
difference in logits between persons at two ages, set with
`covariate_values`. Here these are 25 and 55 years, which are close to
the default, the 10th and 90th percentiles (21 and 54 years). Values
further apart give larger estimates from the same data, so choose them
for their meaning and before seeing the results. Positive DIF means that
persons aged 55 give higher responses to the item than persons aged 25
at the same level of depression.

`df_pcm` does not include age, so the data are prepared again with it.
All respondents have a value for age.

``` r

df_age <- phq9 %>%
  rownames_to_column("id") %>%
  select(id, age, starts_with("q")) %>%
  pivot_longer(starts_with("q"), names_to = "item",
               values_to = "response") %>%
  mutate(response = response + 1)
```

``` r

dif_age <- dif_statistic(fit_pcm, covariate_var = age, data = df_age,
                         covariate_values = c(25, 55), rope = 0,
                         cores = 4, refresh = 0, seed = 2024)
saveRDS(dif_age, "fits/dif_age_phq9.rds")
```

``` r

dif_age <- readRDS("fits/dif_age_phq9.rds")
```

``` r

dif_age$impact
#> # A tibble: 1 × 4
#>   estimate    sd  lower upper
#>      <dbl> <dbl>  <dbl> <dbl>
#> 1   -0.102 0.182 -0.452 0.252
dif_age$summary
#> # A tibble: 9 × 9
#>   item  dif_estimate dif_sd dif_lower dif_upper     pd rope_percentage flag     
#>   <chr>        <dbl>  <dbl>     <dbl>     <dbl>  <dbl>           <dbl> <chr>    
#> 1 q1          0.0305  0.188    -0.340   0.401    0.565              NA Inconclu…
#> 2 q2         -0.189   0.176    -0.539   0.161    0.855              NA Inconclu…
#> 3 q3         -0.201   0.183    -0.560   0.156    0.864              NA Inconclu…
#> 4 q4         -0.368   0.187    -0.739  -0.00936  0.978              NA DIF like…
#> 5 q5         -0.168   0.180    -0.513   0.177    0.822              NA Inconclu…
#> 6 q6         -0.461   0.185    -0.829  -0.0921   0.994              NA DIF like…
#> 7 q7          0       0         0       0       NA                  NA Anchor   
#> 8 q8         -0.0459  0.191    -0.415   0.319    0.591              NA Inconclu…
#> 9 q9         -0.452   0.184    -0.817  -0.0998   0.994              NA DIF like…
#> # ℹ 1 more variable: anchor <lgl>
dif_age$anchor_criterion
#> # A tibble: 9 × 4
#>   item       dif  gini gini_pick_percentage
#>   <chr>    <dbl> <dbl>                <dbl>
#> 1 q1     0.237   0.418                11.0 
#> 2 q2     0.0172  0.391                12.9 
#> 3 q3     0.00470 0.372                13.0 
#> 4 q4    -0.162   0.360                11.2 
#> 5 q5     0.0384  0.399                13.2 
#> 6 q6    -0.255   0.387                 6.9 
#> 7 q7     0.206   0.439                11.2 
#> 8 q8     0.160   0.431                12.4 
#> 9 q9    -0.246   0.392                 8.35
dif_age$plot
```

![\*\*Figure 12.\*\* \*DIF by age\*](figures/pcm-dif-age-1.png)

**Figure 12.** *DIF by age*

The output has the same parts as for gender, so `dif_age$anchor_plot`
and
[`dif_reanchor()`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_reanchor.md)
can be used in the same way.

The difference in latent means between the two ages is small and
uncertain, about -0.10 logits with an interval from -0.45 to 0.25.
Relative to the anchor `q7`, persons aged 55 report `q6` and `q9` less
often than persons aged 25 with the same level of depression, by about
0.46 and 0.45 logits, and `q4` by about 0.37 logits. The intervals of
the three items exclude zero, but only just for `q4`. This is weak
evidence of DIF, for two reasons:

- **The number of items.** The intervals are not adjusted for testing
  several items. In a simulation with 400 persons and 8 items, 3 to 4%
  of the items without DIF had an interval that excluded zero (see
  [`?dif_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_statistic.md)).
  When no item had DIF, this happened for at least one item in about one
  dataset of five ([simulation
  study](https://pgmj.github.io/rasch_book/chapters/bayes-dif.html)).
- **The anchor.** No item has the highest Gini criterion in more than
  14% of the posterior draws, so the anchor is uncertain. The DIF of
  `q7` is above the mean of all items, which makes the estimates of
  `q4`, `q6` and `q9` larger than they are relative to that mean (-0.16,
  -0.26 and -0.25, column `dif` in `anchor_criterion`).

The result is a reason to look at `q6` and `q9` in other data, not to
change the scale.

DIF that rises and then falls with age can be missed, since the model is
linear.
[`plot_residual_covariate()`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_residual_covariate.md)
checks this. It shows the observed minus the expected item scores,
smoothed over age. Applied to the DIF model, the curves should be close
to 0. A remaining bend in an item’s curve means that a linear change
with age does not describe its DIF well.

``` r

plot_residual_covariate(dif_age$dif_model, age, data = df_age)
#> 14 of 5400 responses have Pareto k above 0.67, so their LOO predictions are unreliable.
```

![\*\*Figure 13.\*\* \*Item residuals by age, from the model with linear
DIF by age\*](figures/pcm-dif-age-residuals-1.png)

**Figure 13.** *Item residuals by age, from the model with linear DIF by
age*

The band covers one item at a time: without DIF, the whole curve of an
item stays inside its band in about 95% of datasets. With nine items,
some curve can therefore leave its band without DIF. In the same
simulation, with no DIF in any item, this happened for at least one of
the 8 items in about one dataset of three. When one item had DIF that
rose and then fell, by 0.8 logits, the linear estimate found it in 2% of
the datasets and the curve in 82% (see
[`?plot_residual_covariate`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_residual_covariate.md)).
Read the shape and size of a departure, not only whether the band is
crossed.

Here the curve of `q3` leaves the band between about 19 and 24 years,
where the observed scores are higher than expected, and slightly around
age 33, where they are lower. The curve rises again after that, so the
DIF of `q3` may not be linear in age. The largest residual is about 0.2
score points, at age 18. The curve of `q9` is at the edge of its band in
the early 50s, and the other curves stay inside. One or two curves
outside can occur without DIF, so this is weak evidence, and a reason to
look at `q3` in other data.

The same plot for `fit_pcm`, the model without DIF, shows where along
the age range an item departs from the Rasch model.

## Targeting

[`plot_targeting()`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_targeting.md)
shows person locations above the item thresholds on the same logit
scale. The top panel is the distribution of person locations (EAP by
default, `person_estimate = "wle"` for WLE). The bottom panel draws each
item as a bar split into the ranges where each response category is the
most likely response, with the threshold credible intervals below. A
category that is never the most likely response, or disordered
thresholds, are marked in red with the posterior probability of that.
`panel = "thresholds"` gives a simpler threshold plot.

``` r

plot_targeting(fit_pcm, category_labels = resp_labels)
```

![\*\*Figure 14.\*\* \*Person-item
targeting\*](figures/pcm-targeting-1.png)

**Figure 14.** *Person-item targeting*

The person locations (mean 0.45, SD 1.23) overlap the thresholds well.
This sample was selected to have few respondents without symptoms, see
[`?phq9`](https://pgmj.github.io/easyRaschBayes/dev/reference/phq9.md).
The two hardest items, `q8` and `q9`, are located above most persons. On
`q9`, category 2 collapses, as found above, and the arrow gives the
distance between the disordered thresholds and the probability that the
category is never the most likely response.

## Reliability

[`RMUreliability()`](https://pgmj.github.io/easyRaschBayes/dev/reference/RMUreliability.md)
gives a Bayesian reliability estimate based on relative measurement
uncertainty (RMU, [Bignardi et al. 2026](#ref-bignardi_general_2025)).
It takes a matrix of person location draws, persons by draws, and
returns the posterior mean with a 95% highest density continuous
interval.

``` r

person_draws <- fit_pcm %>%
  as_draws_df() %>%
  as_tibble() %>%
  select(starts_with("r_id")) %>%
  t()
RMUreliability(person_draws)
#>   rmu_estimate hdci_lowerbound hdci_upperbound .width .point .interval
#> 1    0.8806776       0.8660591       0.8950511   0.95   mean      hdci
```

RMU ranges from 0 to 1, with higher values meaning more reliable person
locations, and can be read like other reliability coefficients. Here it
is 0.88, with an interval from 0.87 to 0.90.

### Precision across the scale

RMU is one value for the whole sample, but a scale does not measure
equally well everywhere.
[`plot_information()`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_information.md)
shows the test information at each location. Higher information means
more precise measurement.

``` r

plot_information(fit_pcm)
```

![\*\*Figure 15.\*\* \*Test information across the latent
scale\*](figures/pcm-information-1.png)

**Figure 15.** *Test information across the latent scale*

The information is highest, about 6.3, close to 0 on the scale, where
many of the respondents are located. It is lower towards both ends, for
example 2.7 at -2 and 3.3 at 2, so respondents with few or with severe
symptoms are measured with less precision. The band shows the
uncertainty of the curve itself, which comes from the estimated item
parameters, and is narrow here.

The standard error of measurement (SEM) in logits is 1 /
\sqrt{\text{information}}, which is about 0.40 at 0, 0.61 at -2 and 0.55
at 2. `statistic = "sem"` shows it across the scale, and
`statistic = "reliability"` shows the conditional reliability.

Three things to keep in mind when reading these curves:

- **Short scales.** The SEM is an approximation that improves with the
  number of items. With few items, and for locations far from the item
  thresholds, it can be clearly wrong. Bayesian estimation does not
  change this. The credible band shows the uncertainty of the item
  parameters, not the error of the approximation.
- **Reliability.** Information is sometimes converted to one reliability
  coefficient as 1 - mean(SEM²) / variance of the person locations. With
  few items or a homogeneous sample, this coefficient can be negative
  ([Milanzi et al. 2015](#ref-milanzi_reliability_2015)).
  `statistic = "reliability"` uses another formula, which is always
  between 0 and 1. For one value for the sample, use
  [`RMUreliability()`](https://pgmj.github.io/easyRaschBayes/dev/reference/RMUreliability.md),
  which does not use the test information.
- **Local dependence**, as found above, makes the information look
  higher than it is.

## Item and person parameters

``` r

knitr::kable(ipar$summary, digits = 2)
```

| item | threshold | location |   se | hdci_lower | hdci_upper | n_eff |
|:-----|----------:|---------:|-----:|-----------:|-----------:|------:|
| q1   |         1 |    -1.95 | 0.17 |      -2.29 |      -1.60 |  2860 |
| q1   |         2 |     0.62 | 0.13 |       0.37 |       0.88 |  1178 |
| q1   |         3 |     0.96 | 0.14 |       0.68 |       1.22 |  1834 |
| q2   |         1 |    -1.78 | 0.18 |      -2.11 |      -1.43 |  3081 |
| q2   |         2 |     0.28 | 0.14 |       0.02 |       0.55 |  1289 |
| q2   |         3 |     0.51 | 0.13 |       0.25 |       0.75 |  1393 |
| q3   |         1 |    -1.45 | 0.18 |      -1.81 |      -1.13 |  2611 |
| q3   |         2 |     0.01 | 0.14 |      -0.26 |       0.29 |  1973 |
| q3   |         3 |     0.22 | 0.12 |      -0.02 |       0.46 |  1147 |
| q4   |         1 |    -2.46 | 0.25 |      -2.99 |      -1.99 |  4220 |
| q4   |         2 |    -0.55 | 0.15 |      -0.85 |      -0.25 |  1532 |
| q4   |         3 |    -0.09 | 0.12 |      -0.33 |       0.15 |  1385 |
| q5   |         1 |    -1.09 | 0.16 |      -1.40 |      -0.78 |  2156 |
| q5   |         2 |    -0.07 | 0.13 |      -0.32 |       0.19 |  1824 |
| q5   |         3 |     0.68 | 0.13 |       0.42 |       0.93 |  1460 |
| q6   |         1 |    -1.27 | 0.17 |      -1.58 |      -0.93 |  2441 |
| q6   |         2 |    -0.08 | 0.14 |      -0.33 |       0.21 |  1481 |
| q6   |         3 |     0.32 | 0.13 |       0.07 |       0.57 |  1402 |
| q7   |         1 |    -1.27 | 0.17 |      -1.59 |      -0.94 |  2594 |
| q7   |         2 |     0.02 | 0.14 |      -0.24 |       0.29 |  1712 |
| q7   |         3 |     0.54 | 0.13 |       0.29 |       0.78 |  1262 |
| q8   |         1 |     0.90 | 0.12 |       0.66 |       1.15 |  1206 |
| q8   |         2 |     1.60 | 0.16 |       1.27 |       1.90 |  2093 |
| q8   |         3 |     1.71 | 0.19 |       1.34 |       2.09 |  2838 |
| q9   |         1 |     0.74 | 0.12 |       0.49 |       0.98 |  1223 |
| q9   |         2 |     1.63 | 0.16 |       1.31 |       1.94 |  1852 |
| q9   |         3 |     1.31 | 0.18 |       0.96 |       1.65 |  3054 |

[`person_parameters()`](https://pgmj.github.io/easyRaschBayes/dev/reference/person_parameters.md)
returns EAP and WLE estimates for each person. `score_table` maps each
total score to a WLE, for persons who answered every item.

``` r

ppar <- person_parameters(fit_pcm)
knitr::kable(ppar$score_table, digits = 2)
```

| sum_score |   n |   eap | eap_se |   wle | wle_se |
|----------:|----:|------:|-------:|------:|-------:|
|         0 |   8 | -2.96 |   0.72 | -4.43 |   1.53 |
|         1 |   4 | -2.51 |   0.64 | -3.21 |   0.91 |
|         2 |   5 | -2.16 |   0.59 | -2.58 |   0.73 |
|         3 |   8 | -1.84 |   0.54 | -2.13 |   0.63 |
|         4 |  11 | -1.58 |   0.51 | -1.78 |   0.57 |
|         5 |  13 | -1.34 |   0.48 | -1.48 |   0.52 |
|         6 |  11 | -1.13 |   0.46 | -1.23 |   0.49 |
|         7 |  25 | -0.93 |   0.44 | -1.01 |   0.46 |
|         8 |  20 | -0.75 |   0.43 | -0.81 |   0.44 |
|         9 |  36 | -0.57 |   0.41 | -0.62 |   0.43 |
|        10 |  16 | -0.41 |   0.40 | -0.45 |   0.42 |
|        11 |  27 | -0.25 |   0.40 | -0.29 |   0.41 |
|        12 |  22 | -0.10 |   0.39 | -0.13 |   0.40 |
|        13 |  24 |  0.05 |   0.39 |  0.03 |   0.40 |
|        14 |  32 |  0.20 |   0.39 |  0.18 |   0.40 |
|        15 |  35 |  0.35 |   0.39 |  0.33 |   0.40 |
|        16 |  31 |  0.50 |   0.39 |  0.49 |   0.40 |
|        17 |  24 |  0.65 |   0.39 |  0.64 |   0.40 |
|        18 |  35 |  0.80 |   0.40 |  0.80 |   0.41 |
|        19 |  29 |  0.96 |   0.41 |  0.97 |   0.42 |
|        20 |  26 |  1.13 |   0.42 |  1.14 |   0.43 |
|        21 |  22 |  1.30 |   0.43 |  1.32 |   0.44 |
|        22 |  23 |  1.49 |   0.45 |  1.51 |   0.46 |
|        23 |  27 |  1.70 |   0.47 |  1.73 |   0.49 |
|        24 |  28 |  1.93 |   0.51 |  1.97 |   0.54 |
|        25 |  23 |  2.21 |   0.56 |  2.28 |   0.62 |
|        26 |  15 |  2.56 |   0.63 |  2.73 |   0.78 |
|        27 |  20 |  3.01 |   0.73 |  3.70 |   1.32 |

``` r

hist(ppar$person_estimates$eap, col = "lightblue", main = "",
     xlab = "Person location (EAP)")
```

![\*\*Figure 16.\*\* \*Distribution of person locations
(EAP)\*](figures/pcm-ppar-1.png)

**Figure 16.** *Distribution of person locations (EAP)*

## References

Bignardi, Giacomo, Rogier Kievit, and Paul-Christian Bürkner. 2026. *A
General Method for Estimating Reliability Using Bayesian Measurement
Uncertainty*. OSF. <https://osf.io/preprints/psyarxiv/h54k8>.

Bürkner, Paul-Christian. 2021. “Bayesian Item Response Modeling in R
with Brms and Stan.” *Journal of Statistical Software* 100: 1–54.
<https://doi.org/10.18637/jss.v100.i05>.

Christensen, Karl Bang, Jonathan D. Comins, Michael R. Krogsgaard, et
al. 2021. “Psychometric Validation of PROM Instruments.” *Scandinavian
Journal of Medicine & Science in Sports* 31 (6): 1225–38.
<https://doi.org/10.1111/sms.13908>.

Christensen, Karl Bang, Svend Kreiner, and Mounir Mesbah, eds. 2013.
*Rasch Models in Health*. Applied Mathematics Series. ISTE ; John Wiley
& Sons.

Christensen, Karl Bang, Guido Makransky, and Mike Horton. 2017.
“Critical Values for Yen’s Q3: Identification of Local Dependence in the
Rasch Model Using Residual Correlations.” *Applied Psychological
Measurement* 41 (3): 178–94. <https://doi.org/10.1177/0146621616677520>.

Kallioinen, Noa, Topi Paananen, Paul-Christian Bürkner, and Aki Vehtari.
2024. “Detecting and Diagnosing Prior and Likelihood Sensitivity with
Power-Scaling.” *Statistics and Computing* 34: 57.
<https://doi.org/10.1007/s11222-023-10366-5>.

Kallioinen, Noa, Topi Paananen, Paul-Christian Bürkner, and Aki Vehtari.
2026. “Priorsense: Efficient Prior and Likelihood Sensitivity Checks for
Bayesian Models in R.” *Journal of Open Source Software* 11 (123).
<https://doi.org/10.21105/joss.11036>.

Kreiner, Svend. 2011. “A Note on Item–Restscore Association in Rasch
Models.” *Applied Psychological Measurement* 35 (7): 557–61.
<https://doi.org/10.1177/0146621611410227>.

Kroenke, Kurt, Robert L. Spitzer, and Janet B. W. Williams. 2001. “The
PHQ-9: Validity of a Brief Depression Severity Measure.” *Journal of
General Internal Medicine* 16 (9): 606–13.
<https://doi.org/10.1046/j.1525-1497.2001.016009606.x>.

Levy, Roy, Robert J. Mislevy, and Sandip Sinharay. 2009. “Posterior
Predictive Model Checking for Multidimensionality in Item Response
Theory.” *Applied Psychological Measurement* 33 (7): 519–37.
<https://doi.org/10.1177/0146621608329504>.

Milanzi, Elasma, Geert Molenberghs, Ariel Alonso, Geert Verbeke, and
Paul De Boeck. 2015. “Reliability Measures in Item Response Theory:
Manifest Versus Latent Correlation Functions.” *British Journal of
Mathematical and Statistical Psychology* 68 (1): 43–64.
<https://doi.org/10.1111/bmsp.12033>.

Müller, Marianne. 2020. “Item Fit Statistics for Rasch Analysis: Can We
Trust Them?” *Journal of Statistical Distributions and Applications* 7
(1): 5. <https://doi.org/10.1186/s40488-020-00108-7>.

Säilynoja, Teemu, Andrew R. Johnson, Osvaldo A. Martin, and Aki Vehtari.
2025. *Recommendations for Visual Predictive Checks in Bayesian
Workflow*. arXiv. <https://doi.org/10.48550/arXiv.2503.01509>.

Strobl, Carolin, Julia Kopf, Lucas Kohler, Timo von Oertzen, and Achim
Zeileis. 2021. “Anchor Point Selection: Scale Alignment Based on an
Inequality Criterion.” *Applied Psychological Measurement* 45 (3):
214–30. <https://doi.org/10.1177/0146621621990743>.

Vehtari, Aki, Andrew Gelman, Daniel Simpson, Bob Carpenter, and
Paul-Christian Bürkner. 2021. “Rank-Normalization, Folding, and
Localization: An Improved \widehat{R} for Assessing Convergence of MCMC
(with Discussion).” *Bayesian Analysis* 16 (2): 667–718.
<https://doi.org/10.1214/20-BA1221>.

Winter, Sonja D., Colleen L. Eddy, Wenxi Yang, and Wes Bonifay. 2025. “A
Tutorial on Bayesian Item Response Theory: An Illustration Using the
Teacher Stress Inventory-Short Form.” *Journal of School Psychology*
109: 101427. <https://doi.org/10.1016/j.jsp.2024.101427>.

Yen, Wendy M. 1984. “Effects of Local Item Dependence on the Fit and
Equating Performance of the Three-Parameter Logistic Model.” *Applied
Psychological Measurement* 8 (2): 125–45.
<https://doi.org/10.1177/014662168400800201>.
