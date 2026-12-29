# cran-comments.md

## R CMD check results

0 errors | 0 warnings | 0 notes locally.

win-devel gave 1 NOTE: a 404 for the URL of the new many-facet vignette in
README.md. The page was not yet published when that check ran.

## Test environments

* Local: macOS 26.7.4, R 4.6.2
* win-devel: Windows, R-devel
* TODO: Ubuntu 24.04 (container check running)
* TODO: R-hub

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
