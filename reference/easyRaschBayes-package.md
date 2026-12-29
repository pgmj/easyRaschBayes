# easyRaschBayes: Bayesian Rasch Analysis Using 'brms'

Reproduces classic Rasch psychometric analysis features using Bayesian
item response theory models fitted with 'brms' following Bürkner (2021)
[doi:10.18637/jss.v100.i05](https://doi.org/10.18637/jss.v100.i05) and
Bürkner (2020)
[doi:10.3390/jintelligence8010005](https://doi.org/10.3390/jintelligence8010005)
. Supports dichotomous and polytomous Rasch models, a hurdle partial
credit model, and many-facet Rasch models with a third facet such as
raters. Features include posterior predictive item fit, including infit
and item-restscore associations conditional on the total score, person
fit, differential item functioning, local dependence assessment via Q3
residual correlations, dimensionality assessment with residual principal
components analysis, person-item targeting plots, item category
probability curves, and reliability using relative measurement
uncertainty following Bignardi et al. (2025)
[doi:10.31234/osf.io/h54k8_v1](https://doi.org/10.31234/osf.io/h54k8_v1)
.

## See also

Useful links:

- <https://github.com/pgmj/easyRaschBayes>

- <https://pgmj.github.io/easyRaschBayes/>

- Report bugs at <https://github.com/pgmj/easyRaschBayes/issues>

## Author

**Maintainer**: Magnus Johansson <pgmj@pm.me>
([ORCID](https://orcid.org/0000-0003-1669-592X))

Authors:

- Magnus Johansson <pgmj@pm.me>
  ([ORCID](https://orcid.org/0000-0003-1669-592X))

Other contributors:

- Giacomo Bignardi ([ORCID](https://orcid.org/0000-0002-1153-0838)) (RMU
  reliability code) \[contributor\]

- Kristoffer Magnusson ([ORCID](https://orcid.org/0000-0003-0713-0556))
  (hurdle_acat custom brms family) \[contributor\]
