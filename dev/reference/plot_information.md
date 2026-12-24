# Test Information Curve with Credible Band

Shows how precisely the items measure at each point of the latent scale:
the test information, the standard error of measurement (SEM), or the
conditional reliability. The curve is calculated in each posterior draw,
so the band shows the uncertainty in the item parameters.

## Usage

``` r
plot_information(
  model,
  item_var = item,
  person_var = id,
  statistic = c("information", "sem", "reliability"),
  items = NULL,
  center = TRUE,
  prob = 0.95,
  xlim = NULL,
  show_persons = TRUE,
  ndraws_use = NULL,
  output = c("ggplot", "data")
)
```

## Arguments

- model:

  A fitted
  [`brmsfit`](https://paulbuerkner.com/brms/reference/brmsfit-class.html)
  object with `family = acat` (partial credit or rating scale model) or
  `family = bernoulli()` (dichotomous Rasch model), with the logit link.
  Models with a discrimination parameter (`disc`) are not supported.

- item_var:

  An unquoted variable name identifying the item grouping variable in
  the model data. Default is `item`.

- person_var:

  An unquoted variable name identifying the person grouping variable in
  the model data. Default is `id`.

- statistic:

  What the vertical axis shows: `"information"` (the default), `"sem"`
  (standard error of measurement, in logits) or `"reliability"`
  (conditional reliability, see Details).

- items:

  Optional character vector of item names. The curve is then based on
  these items only, on the same scale as for all items. Use it to
  compare a short form with the full scale. Default is all items.

- center:

  Logical. If `TRUE` (the default), the scale is shifted so that the
  mean of all item thresholds is zero, as in
  [`plot_targeting`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_targeting.md)
  and
  [`item_parameters`](https://pgmj.github.io/easyRaschBayes/dev/reference/item_parameters.md).

- prob:

  Width of the pointwise credible band. Default is 0.95.

- xlim:

  Numeric vector of length 2, the range of the latent scale. If `NULL`
  (the default), -4 to 4, extended to whole logits when persons are
  located outside it.

- show_persons:

  Logical. If `TRUE` (the default), the distribution of person locations
  (EAP) is drawn in grey at the bottom. It is left out when practically
  no persons are located within `xlim`.

- ndraws_use:

  Optional positive integer. Number of posterior draws to use. If `NULL`
  (the default), all draws are used.

- output:

  `"ggplot"` (the default) returns the plot. `"data"` returns the curve.

## Value

With `output = "ggplot"`, a
[`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html) object.
With `output = "data"`, a tibble with one row per point on the latent
scale (161 points):

- theta:

  Location on the latent scale, in logits.

- estimate:

  Posterior median of the chosen `statistic`.

- lower, upper:

  Limits of the `prob` credible interval.

## Details

**Information and SEM.** The information of an item at location
\\\theta\\ is the variance of the item score at that location, and the
test information \\I(\theta)\\ is the sum over items. The standard error
of measurement is \\SEM(\theta) = 1 / \sqrt{I(\theta)}\\.

**Short scales.** The SEM is an approximation that improves with the
number of items. With few items, and for persons far from the item
thresholds, it can be clearly wrong, usually too high for persons far
from the thresholds. Bayesian estimation does not change this: the
formula is the same in every posterior draw, and the band shows the
uncertainty of the item parameters, not the error of the approximation.
The SEM is also not the posterior SD of a person's location (the
`eap_se` from
[`person_parameters`](https://pgmj.github.io/easyRaschBayes/dev/reference/person_parameters.md)).
That SD also uses the person distribution, and is usually smaller, most
clearly with few items.

**Conditional reliability** is \$\$\rho(\theta) =
\frac{\sigma^2}{\sigma^2 + SEM(\theta)^2}\$\$ where \\\sigma\\ is the
standard deviation of the person distribution in the same posterior
draw. It is always between 0 and 1. Another common formula, \\1 - SEM^2
/ \sigma^2\\, is negative when the SEM is larger than \\\sigma\\, which
happens with few items or a homogeneous sample. Milanzi et al. (2015)
found negative reliability with the version of it that uses the mean of
\\SEM^2\\ over persons. Both formulas are about locations on the logit
scale, not about sum scores. Information and SEM depend on the items
only. The reliability also depends on how much the persons in the sample
differ. For one reliability value for the sample, see
[`RMUreliability`](https://pgmj.github.io/easyRaschBayes/dev/reference/RMUreliability.md).

**The band** is pointwise. It shows how uncertain the curve is, given
the model. It is not the uncertainty of a person's location, which is
what the SEM describes. A narrow band can therefore go together with low
precision. The mean of the person distribution is fixed in the model, so
the band includes the uncertainty about where the items are located
relative to the persons. This part is smaller in larger samples. The
median and equal-tailed intervals are used, so that the results for
information and SEM agree with each other.

**All items answered.** The curve applies to a person who answers all
items (or all of `items`). Persons with missing responses are measured
with less precision. Designs in which a person has several responses to
the same item, such as ratings by several raters, are not supported. In
a model with DIF terms, the curve applies to persons for whom these
terms are zero.

**Local dependence** makes the information too high, since dependent
items are counted as if each gave separate information. Check
[`q3_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/q3_statistic.md)
first.

## References

Milanzi, E., Molenberghs, G., Alonso, A., Verbeke, G., & De Boeck, P.
(2015). Reliability measures in item response theory: Manifest versus
latent correlation functions. *British Journal of Mathematical and
Statistical Psychology, 68*(1), 43-64.
[doi:10.1111/bmsp.12033](https://doi.org/10.1111/bmsp.12033)

## See also

[`plot_targeting`](https://pgmj.github.io/easyRaschBayes/dev/reference/plot_targeting.md),
[`RMUreliability`](https://pgmj.github.io/easyRaschBayes/dev/reference/RMUreliability.md),
[`item_parameters`](https://pgmj.github.io/easyRaschBayes/dev/reference/item_parameters.md),
[`person_parameters`](https://pgmj.github.io/easyRaschBayes/dev/reference/person_parameters.md).

## Examples

``` r
# \donttest{
library(brms)
library(dplyr)
library(tidyr)
library(tibble)

df_pcm <- phq9[1:200, 1:9] %>%
  mutate(across(everything(), ~ .x + 1)) %>%
  rownames_to_column("id") %>%
  pivot_longer(!id, names_to = "item", values_to = "response")

fit_pcm <- brm(
  response | thres(gr = item) ~ 1 + (1 | id),
  data   = df_pcm,
  family = acat,
  chains = 4,
  cores  = 1, # use more cores if you have
  iter   = 500 # use at least 2000
)

plot_information(fit_pcm)

# Standard error of measurement, in logits
plot_information(fit_pcm, statistic = "sem")

# The first two items only
plot_information(fit_pcm, items = c("q1", "q2"))
# }
```
