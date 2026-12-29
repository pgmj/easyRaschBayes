# cran-comments.md

## R CMD check results

TODO: fill in after the final checks.

## Test environments

TODO: fill in after the final checks (local macOS and Ubuntu, R-hub,
win-devel).

## Notes

* Update version 0.4.0 -> 0.5.0.

* Requires 'brms' >= 2.24.0. The hurdle partial credit model now runs with
  'brms' from CRAN.

* The results of `dif_statistic()` change: it has a new default anchor, and
  uniform and dichotomous DIF are estimated with item x group effects. A random
  item intercept is replaced by fixed item effects in the DIF model. NEWS.md
  lists this under "Changes to results".

* New functions for many-facet Rasch models, differential item functioning by
  a numeric variable, calibration plots, test information and sum scores, and
  a new vignette on many-facet models.

* Several bug fixes, listed in NEWS.md.

## Downstream dependencies

There are currently no downstream dependencies for this package.
