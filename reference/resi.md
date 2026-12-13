# Robust Effect Size Index (RESI) point and interval estimation for models

This function will estimate the robust effect size (RESI) from Vandekar,
Tao, & Blume (2020) and its confidence interval in various ways for a
fitted model object. The overall RESI is estimated via a Wald test. RESI
is (optionally) estimated for each factor in coefficients-style table.
RESI is (optionally) estimated for each variable/interaction in an
Anova-style table for models with existing Anova methods. CIs can be
calculated using either non-parametric or Bayesian bootstrapping.

## Usage

``` r
resi(model.full, ...)

# Default S3 method
resi(
  model.full,
  model.reduced = NULL,
  data,
  anova = TRUE,
  coefficients = TRUE,
  overall = TRUE,
  nboot = 1000,
  boot.method = "nonparam",
  vcovfunc = sandwich::vcovHC,
  alpha = 0.05,
  store.boot = FALSE,
  Anova.args = list(),
  vcov.args = list(),
  unbiased = TRUE,
  parallel = c("no", "multicore", "snow"),
  ncpus = getOption("boot.ncpus", 1L),
  long = FALSE,
  clvar = NULL,
  ci.method = c("boot", "qf", "cf", "normal"),
  resi.vcovfunc = NULL,
  resi.vcov.args = NULL,
  ci.vcov.type = "HC3",
  ...
)

# S3 method for class 'glm'
resi(
  model.full,
  model.reduced = NULL,
  data,
  anova = TRUE,
  coefficients = TRUE,
  overall = TRUE,
  nboot = 1000,
  vcovfunc = sandwich::vcovHC,
  alpha = 0.05,
  store.boot = FALSE,
  Anova.args = list(),
  vcov.args = list(),
  unbiased = TRUE,
  parallel = c("no", "multicore", "snow"),
  ncpus = getOption("boot.ncpus", 1L),
  ci.method = "qf",
  resi.vcovfunc = NULL,
  resi.vcov.args = NULL,
  ci.vcov.type = "HC3",
  ...
)

# S3 method for class 'lm'
resi(
  model.full,
  model.reduced = NULL,
  data,
  anova = TRUE,
  coefficients = TRUE,
  overall = TRUE,
  nboot = 1000,
  boot.method = "nonparam",
  vcovfunc = sandwich::vcovHC,
  alpha = 0.05,
  store.boot = FALSE,
  Anova.args = list(),
  vcov.args = list(),
  unbiased = TRUE,
  parallel = c("no", "multicore", "snow"),
  ncpus = getOption("boot.ncpus", 1L),
  ci.method = "qf",
  resi.vcovfunc = NULL,
  resi.vcov.args = NULL,
  ci.vcov.type = "HC3",
  ...
)

# S3 method for class 'lmrob'
resi(
  model.full,
  model.reduced = NULL,
  data,
  anova = TRUE,
  coefficients = TRUE,
  overall = TRUE,
  nboot = 1000,
  boot.method = "nonparam",
  vcovfunc = stats::vcov,
  alpha = 0.05,
  store.boot = FALSE,
  Anova.args = list(),
  vcov.args = list(),
  unbiased = TRUE,
  parallel = c("no", "multicore", "snow"),
  ncpus = getOption("boot.ncpus", 1L),
  ci.method = "boot",
  ...
)

# S3 method for class 'glmrob'
resi(
  model.full,
  model.reduced = NULL,
  data,
  anova = TRUE,
  coefficients = TRUE,
  overall = TRUE,
  nboot = 1000,
  vcovfunc = stats::vcov,
  alpha = 0.05,
  store.boot = FALSE,
  Anova.args = list(),
  vcov.args = list(),
  unbiased = TRUE,
  parallel = c("no", "multicore", "snow"),
  ncpus = getOption("boot.ncpus", 1L),
  ci.method = "boot",
  ...
)

# S3 method for class 'nls'
resi(
  model.full,
  model.reduced = NULL,
  data,
  coefficients = TRUE,
  overall = TRUE,
  nboot = 1000,
  boot.method = "nonparam",
  anova = FALSE,
  vcovfunc = r_nlshc,
  alpha = 0.05,
  store.boot = FALSE,
  vcov.args = list(),
  unbiased = TRUE,
  parallel = c("no", "multicore", "snow"),
  ncpus = getOption("boot.ncpus", 1L),
  ...
)

# S3 method for class 'survreg'
resi(
  model.full,
  model.reduced = NULL,
  data,
  anova = TRUE,
  coefficients = TRUE,
  overall = TRUE,
  nboot = 1000,
  vcovfunc = vcov,
  alpha = 0.05,
  store.boot = FALSE,
  Anova.args = list(),
  unbiased = TRUE,
  parallel = c("no", "multicore", "snow"),
  ncpus = getOption("boot.ncpus", 1L),
  ...
)

# S3 method for class 'coxph'
resi(
  model.full,
  model.reduced = NULL,
  data,
  anova = TRUE,
  coefficients = TRUE,
  overall = TRUE,
  nboot = 1000,
  vcovfunc = vcov,
  alpha = 0.05,
  store.boot = FALSE,
  Anova.args = list(),
  unbiased = TRUE,
  parallel = c("no", "multicore", "snow"),
  ncpus = getOption("boot.ncpus", 1L),
  ...
)

# S3 method for class 'hurdle'
resi(
  model.full,
  model.reduced = NULL,
  data,
  coefficients = TRUE,
  overall = TRUE,
  nboot = 1000,
  vcovfunc = sandwich::sandwich,
  anova = FALSE,
  alpha = 0.05,
  store.boot = FALSE,
  vcov.args = list(),
  unbiased = TRUE,
  parallel = c("no", "multicore", "snow"),
  ncpus = getOption("boot.ncpus", 1L),
  ...
)

# S3 method for class 'zeroinfl'
resi(
  model.full,
  model.reduced = NULL,
  data,
  coefficients = TRUE,
  overall = TRUE,
  nboot = 1000,
  vcovfunc = sandwich::sandwich,
  anova = FALSE,
  alpha = 0.05,
  store.boot = FALSE,
  vcov.args = list(),
  unbiased = TRUE,
  parallel = c("no", "multicore", "snow"),
  ncpus = getOption("boot.ncpus", 1L),
  ...
)

# S3 method for class 'geeglm'
resi(
  model.full,
  model.reduced = NULL,
  data,
  anova = TRUE,
  coefficients = TRUE,
  overall = TRUE,
  nboot = 1000,
  alpha = 0.05,
  store.boot = FALSE,
  unbiased = TRUE,
  parallel = c("no", "multicore", "snow"),
  ncpus = getOption("boot.ncpus", 1L),
  cs = FALSE,
  ...
)

# S3 method for class 'glmgee'
resi(
  model.full,
  model.reduced = NULL,
  data,
  anova = FALSE,
  coefficients = TRUE,
  overall = TRUE,
  nboot = 1000,
  alpha = 0.05,
  store.boot = FALSE,
  unbiased = TRUE,
  parallel = c("no", "multicore", "snow"),
  ncpus = getOption("boot.ncpus", 1L),
  cs = FALSE,
  ...
)

# S3 method for class 'gee'
resi(
  model.full,
  data,
  nboot = 1000,
  alpha = 0.05,
  store.boot = FALSE,
  unbiased = TRUE,
  parallel = c("no", "multicore", "snow"),
  ncpus = getOption("boot.ncpus", 1L),
  cs = FALSE,
  ...
)

# S3 method for class 'lme'
resi(
  model.full,
  alpha = 0.05,
  nboot = 1000,
  anova = TRUE,
  vcovfunc = clubSandwich::vcovCR,
  vcov.args = list(),
  ci.method = c("qf", "normal", "cf", "none"),
  ci.design = TRUE,
  ci.vcov.type = c("CR2", "CR0"),
  ...
)

# S3 method for class 'lmerMod'
resi(
  model.full,
  alpha = 0.05,
  nboot = 1000,
  anova = TRUE,
  vcovfunc = clubSandwich::vcovCR,
  vcov.args = list(),
  ci.method = c("qf", "normal", "cf", "none"),
  ci.design = TRUE,
  ci.vcov.type = c("CR2", "CR0"),
  ...
)

# S3 method for class 'glmmTMB'
resi(
  model.full,
  alpha = 0.05,
  nboot = 1000,
  anova = TRUE,
  vcovfunc = clubSandwich::vcovCR,
  vcov.args = list(),
  ...
)

# S3 method for class 'gam'
resi(
  model.full,
  alpha = 0.05,
  anova = TRUE,
  coefficients = TRUE,
  vcovfunc = stats::vcov,
  vcov.args = list(),
  ci.method = c("qf", "normal", "cf", "none"),
  unbiased = TRUE,
  resi.vcovfunc = NULL,
  resi.vcov.args = NULL,
  ci.vcov.type = "HC3",
  ...
)
```

## Arguments

- model.full:

  `lm, glm, nls, survreg, coxph, hurdle, zeroinfl, gee, geeglm` or `lme`
  model object.

- ...:

  Ignored.

- model.reduced:

  Fitted model object of same type as model.full. By default \`NULL\`;
  the same model as the full model but only having intercept.

- data:

  Data.frame or object coercible to data.frame of model.full data
  (required for some model types).

- anova:

  Logical, whether to produce an Anova table with the RESI columns
  added. By default = \`TRUE\`.

- coefficients:

  Logical, whether to produce a coefficients (summary) table with the
  RESI columns added. By default = \`TRUE\`.

- overall:

  Logical, whether to produce an overall Wald test comparing full to
  reduced model with RESI columns added. By default = \`TRUE\`.

- nboot:

  Numeric, the number of bootstrap replicates. Used only when
  \`ci.method = "boot"\`. By default, 1000.

- boot.method:

  String, which type of bootstrap to use: \`nonparam\` = non-parametric
  bootstrap (default); \`bayes\` = Bayesian bootstrap.

- vcovfunc:

  Covariance estimator for the reported tests (standard errors, test
  statistics, p-values). By default,
  [vcovHC](https://zeileis.codeberg.page/sandwich/reference/vcovHC.html)
  (HC3). See the Covariance estimators section.

- alpha:

  Numeric, significance level of the constructed CIs. By default, 0.05.

- store.boot:

  Logical, whether to store all the bootstrapped estimates. By default,
  \`FALSE\`.

- Anova.args:

  List, additional arguments to be passed to
  [Anova](https://rdrr.io/pkg/car/man/Anova.html) function.

- vcov.args:

  List, additional arguments to be passed to vcovfunc.

- unbiased:

  Logical, whether to use the unbiased or alternative T/Z statistic to
  RESI conversion. By default, \`TRUE\`. See details.

- parallel:

  See documentation for [boot](https://rdrr.io/pkg/boot/man/boot.html).

- ncpus:

  See documentation for [boot](https://rdrr.io/pkg/boot/man/boot.html).

- long:

  Logical, whether the data is longitudinal/clustered. By default,
  \`FALSE\`.

- clvar:

  Character, the name of the cluster/id variable if data is clustered.
  By default, \`NULL\`.

- ci.method:

  Character, the method used to compute confidence intervals. One of
  \`"boot"\` (bootstrap), \`"qf"\` (quadratic-form inversion, default
  for lm and glm), \`"normal"\` (normal approximation), or \`"cf"\`
  (Cornish-Fisher inversion). See \`resi_pe_asymptotic\` for details on
  the asymptotic methods.

- resi.vcovfunc:

  Covariance estimator defining the RESI point estimate. By default
  (\`NULL\`), the unadjusted version of \`vcovfunc\`: HC0 for
  [vcovHC](https://zeileis.codeberg.page/sandwich/reference/vcovHC.html),
  CR0 for
  [vcovCR](http://jepusto.github.io/clubSandwich/reference/vcovCR.md),
  otherwise \`vcovfunc\` itself. See the Covariance estimators section.

- resi.vcov.args:

  List, additional arguments to be passed to the RESI covariance
  estimator. By default (\`NULL\`), derived from \`vcov.args\` as
  described for \`resi.vcovfunc\`; if supplied, it replaces them (e.g.
  \`list(type = "HC3")\` reproduces the RESI estimates of earlier
  package versions).

- ci.vcov.type:

  Character, small-sample adjustment of the residuals (lm, glm: HC type,
  default \`"HC3"\`, see
  [`resi_pe_asymptotic`](https://statimagcoll.github.io/RESI/reference/resi_pe_asymptotic.md))
  or cluster scores (\`lmerMod\`, \`lme\`: \`"CR2"\` (default) or
  \`"CR0"\`) used to estimate the variance of the RESI estimate for
  asymptotic confidence intervals.

- cs:

  Logical; for GEE models (\`geeglm\`, \`glmgee\`, \`gee\`), also report
  the cross-sectional RESI (\`CS-RESI\`) and its bootstrap CI (\`CS\`
  columns). By default, \`FALSE\`. See the Clustered data section.

- ci.design:

  Logical; for \`lmerMod\` and \`lme\` CIs, include the variability of
  the cluster-level design.

## Value

Returns a list that includes function arguments, RESI point estimates,
and confidence intervals in coefficients/anova-style tables

## Details

The RESI, denoted as S, is applicable across many model types. It is a
unitless index and can be easily be compared across models. The RESI can
also be converted to Cohen's *d*
([`S2d`](https://statimagcoll.github.io/RESI/reference/S2d.md)) under
model homoskedasticity.

This function computes the RESI point estimates and bootstrapped
confidence intervals based on Chi-square, F, T, or Z statistics. The
robust (sandwich) variance is used by default, allowing for consistency
under model-misspecification. The RESI is related to the non-centrality
parameter of the test statistic. The RESI estimate is consistent for all
four (Chi-square, F, T, and Z) types of statistics used. The Chi-square
and F-based calculations rely on asymptotic theory, so they may be
biased in small samples. When possible, the T and Z statistics are used.
There are two formulas for both the T and Z statistic conversion. The
first (default, unbiased = TRUE) are based on solving the expected value
of the T or Z statistic for the RESI. The alternative is based on
squaring the T or Z statistic and using the F or Chi-square statistic
conversion. Both of these methods are consistent, but the alternative
exhibits a notable amount of finite sample bias. The alternative may be
appealing because its absolute value will be equal to the RESI based on
the F or Chi-square statistic. The RESI based on the Chi-Square and F
statistics is always greater than or equal to 0. The type of statistic
used is listed with the output. See
[`f2S`](https://statimagcoll.github.io/RESI/reference/f2S.md),
[`chisq2S`](https://statimagcoll.github.io/RESI/reference/chisq2S.md),
[`t2S`](https://statimagcoll.github.io/RESI/reference/t2S.md), and
[`z2S`](https://statimagcoll.github.io/RESI/reference/z2S.md) for more
details on the formulas.

For most `lm` and `nls` model types, there is a Bayesian bootstrap
option available as an alternative to the default, standard
non-parametric bootstrap. The interpretation of a Bayesian bootstrapped
interval is similar to that of a credible interval.

Certain model types require the data used for the model be entered as an
argument. These are: `nls, survreg,` and `coxph`. Additionally, if a
model includes certain functions (splines, factor, I), the data needs to
be provided.

If running into convergence issues with nls models, it is advised to
refit the nls model with starting values equal to the estimates provided
by the model and then try rerunning `resi`.

## Methods (by class)

- `resi(default)`: RESI point and interval estimation for models

- `resi(glm)`: RESI point and interval estimation for models

- `resi(lm)`: RESI point and interval estimation for lm models

- `resi(lmrob)`: RESI point and interval estimation for lmrob models
  (robustbase)

- `resi(glmrob)`: RESI point and interval estimation for glmrob models
  (robustbase)

- `resi(nls)`: RESI point and interval estimation for nls models

- `resi(survreg)`: RESI point and interval estimation for survreg models

- `resi(coxph)`: RESI point and interval estimation for coxph models

- `resi(hurdle)`: RESI point and interval estimation for hurdle models

- `resi(zeroinfl)`: RESI point and interval estimation for zeroinfl
  models

- `resi(geeglm)`: RESI point and interval estimation for GEE models

- `resi(glmgee)`: RESI point and interval estimation for GEE models in
  glmtoolbox

- `resi(gee)`: RESI point and interval estimation for GEE models

- `resi(lme)`: RESI point and asymptotic interval estimation for LME
  (nlme) models whose random effects are nested in an outermost cluster;
  identical method and arguments to the \`lmerMod\` method. Supported
  fits have independent homoscedastic within-group errors (no
  \`weights\` or \`correlation\`) and pdSymm/pdLogChol/pdDiag/pdIdent
  random-effect covariances; other fits return point estimates only,
  with a warning.

- `resi(lmerMod)`: RESI point and asymptotic interval estimation for
  lmerMod models whose random effects are nested in an outermost
  cluster. CIs use cluster-level influence functions (\`ci.method\` one
  of \`"qf"\` (default), \`"normal"\`, \`"cf"\`; coefficients get the
  signed normal CI for \`"qf"\`). Use \`vcovfunc = stats::vcov\` for
  model-based or \`clubSandwich::vcovCR\` (default) for cluster-robust
  intervals. Cluster-robust RESI estimates use CR0 and their CIs use
  CR2-adjusted cluster scores (\`ci.vcov.type\`) with t / F references
  with g - 1 denominator degrees of freedom (g = number of clusters);
  see the Covariance estimators section. \`ci.design = TRUE\` (default)
  treats the cluster covariate profiles as sampled; \`FALSE\` gives
  intervals conditional on the observed design. \`ci.method = "none"\`
  returns point estimates only. ANOVA CIs are for the joint Wald test of
  each term's columns (Type II without interactions).

- `resi(glmmTMB)`: RESI point and interval estimation for glmmTMB
  models - Gaussian only

- `resi(gam)`: RESI point and asymptotic interval estimation for
  generalized additive models
  ([`mgcv::gam`](https://rdrr.io/pkg/mgcv/man/gam.html) and
  [`mgcv::bam`](https://rdrr.io/pkg/mgcv/man/bam.html)). Tests come from
  [`mgcv::summary.gam`](https://rdrr.io/pkg/mgcv/man/summary.gam.html)
  with `vcovfunc` (default model-based `Vp`). The RESI and its CI come
  from the fixed-basis refit described in
  [`resi_pe`](https://statimagcoll.github.io/RESI/reference/resi_pe.md),
  with the lm/glm covariance roles (`resi.vcovfunc`, `resi.vcov.args`:
  HC0 by default; `ci.vcov.type`: HC3 by default) and `ci.method`
  `"qf"`, `"normal"` or `"cf"` as in
  [`resi_pe_asymptotic`](https://statimagcoll.github.io/RESI/reference/resi_pe_asymptotic.md).
  `gam` and `bam` fits with the same smooths give the same RESI, but
  `bam` parameterizes each smooth's basis differently; the `"normal"` CI
  is invariant to this, while multi-df `"qf"` bounds can differ slightly
  (by about 0.01 or less in our checks).

## Covariance estimators

The covariance plays three roles, each with its own argument:

|  |  |  |
|----|----|----|
| **Role** | **Argument** | **Default: lm, glm; lmerMod, lme** |
| Tests: standard errors, test statistics, p-values | \`vcovfunc\`, \`vcov.args\` | HC3; CR3 ([vcovCR](http://jepusto.github.io/clubSandwich/reference/vcovCR.md)) |
| RESI point estimate | \`resi.vcovfunc\`, \`resi.vcov.args\` | unadjusted \`vcovfunc\`: HC0; CR0 |
| Variance of the RESI estimate (asymptotic CIs) | \`ci.vcov.type\` | \`"HC3"\`; \`"CR2"\` |

HC3 (CR2/CR3 for clustered fits) is preferred for uncertainty (tests and
CIs) because it corrects the finite-sample downward bias of the sandwich
at high-leverage points or clusters. The RESI, however, is a parameter
defined by the population (unadjusted) sandwich; the small-sample
inflation makes the point estimate biased low, so the RESI uses HC0
(CR0). The CI is centered at this estimate. As a result, the RESI column
is not a transformation of the reported test statistic when the two
covariances differ. With \`vcovfunc = stats::vcov\`, the RESI is
model-based as well. Bootstrap CIs resample the RESI point estimate. For
glm in small samples (about n \<= 100) with quasi-separation, the HC0
point estimate can be very large and unstable; check the fit, or use
\`resi.vcov.args = list(type = "HC3")\`. For mixed models with few
clusters (about 15), the CR0 RESI estimate is biased upward (about +25
while its CIs keep nominal coverage. If the point estimate matters most,
use \`resi.vcovfunc = stats::vcov\` (model-based) or \`resi.vcov.args =
list(type = "CR2")\` (about half the bias, but CIs undercover slightly).

## Clustered data

For clustered data, the RESI is scaled by the number of independent
units. For GEE models
([geeglm](https://rdrr.io/pkg/geepack/man/geeglm.html),
[glmgee](https://rdrr.io/pkg/glmtoolbox/man/glmgee.html),
[`gee::gee`](https://rdrr.io/pkg/gee/man/gee.html)), the \`RESI\` column
is scaled by the number of clusters (the \`id\` variable). It is the
effect size per cluster and equals the mixed-model RESI at \`level = 1\`
when the clusters are the same. For mixed models (\`lmerMod\`, \`lme\`),
each term is scaled by a term-specific count: terms that are constant
within the outermost cluster use the number of clusters, and other terms
use the number of units at \`level\`.

Earlier versions reported a longitudinal (L-RESI) and a cross-sectional
(CS-RESI) effect size for GEE and mixed models. These were replaced by
this level-based scaling. The \`RESI\` column for GEE is the former
L-RESI. The CS-RESI targets a different quantity: the effect size in a
hypothetical study with one random measurement per cluster. It is not a
choice of \`level\`. It is available for GEE models with \`cs = TRUE\`.

## References

Vandekar S, Tao R, Blume J. A Robust Effect Size Index. *Psychometrika*.
2020 Mar;85(1):232-246. doi: 10.1007/s11336-020-09698-2.

Kang, K., Armstrong, K., Avery, S., McHugo, M., Heckers, S., & Vandekar,
S. (2021). Accurate confidence interval estimation for non-centrality
parameters and effect size indices. *arXiv preprint arXiv:2111.05966*.

Jones, M., Kang, K., Vandekar, S. (2025). *Journal of Statistical
Software*. RESI: An R Package for Robust Effect
Sizes.\<doi:10.18637/jss.v112.i03\>

## See also

[`resi_pe`](https://statimagcoll.github.io/RESI/reference/resi_pe.md),
[vcovHC](https://zeileis.codeberg.page/sandwich/reference/vcovHC.html),
[`f2S`](https://statimagcoll.github.io/RESI/reference/f2S.md),
[`chisq2S`](https://statimagcoll.github.io/RESI/reference/chisq2S.md),
[`z2S`](https://statimagcoll.github.io/RESI/reference/z2S.md),
[`t2S`](https://statimagcoll.github.io/RESI/reference/t2S.md)

## Examples

``` r
## for timing purposes, a small number of bootstrap replicates is used in the
## examples. Run them with a higher or default `nboot` argument for better performance

## RESI on a linear model
# fit linear model
mod = lm(charges ~ region * age + bmi + sex, data = RESI::insurance)

# run resi on fitted model with desired number of bootstrap replicates
# store bootstrap results for calculating different CIs later
resi_obj = resi(mod, nboot = 50, store.boot = TRUE)
# print output
resi_obj
#> 
#> Analysis of effect sizes based on RESI:
#> Confidence level =  0.05
#> Call:  lm(formula = charges ~ region * age + bmi + sex, data = RESI::insurance)
#> 
#> Coefficient Table 
#>                       Estimate Std. Error t value Pr(>|t|)    RESI    2.5%
#> (Intercept)         -5359.4352  2175.9439 -2.4630   0.0139 -0.0679 -0.1213
#> regionnorthwest     -2339.4433  2395.1507 -0.9767   0.3289 -0.0269 -0.0810
#> regionsoutheast     -3230.8512  2643.1099 -1.2224   0.2218 -0.0337 -0.0877
#> regionsouthwest      -232.4839  2574.2823 -0.0903   0.9281 -0.0025 -0.0566
#> age                   220.3325    40.2091  5.4797   0.0000  0.1512  0.0929
#> bmi                   323.7725    58.0849  5.5741   0.0000  0.1537  0.1085
#> sexmale              1328.0215   621.7421  2.1360   0.0329  0.0588  0.0047
#> regionnorthwest:age    34.9040    57.2364  0.6098   0.5421  0.0168 -0.0373
#> regionsoutheast:age    83.6359    63.3258  1.3207   0.1868  0.0364 -0.0177
#> regionsouthwest:age   -33.6290    61.4065 -0.5476   0.5840 -0.0151 -0.0695
#>                       97.5%
#> (Intercept)         -0.0146
#> regionnorthwest      0.0271
#> regionsoutheast      0.0202
#> regionsouthwest      0.0516
#> age                  0.2097
#> bmi                  0.1990
#> sexmale              0.1130
#> regionnorthwest:age  0.0709
#> regionsoutheast:age  0.0906
#> regionsouthwest:age  0.0392
#> 
#> 
#> Analysis of Deviance Table (Type II tests)
#> 
#> Response: charges
#>            Df        F Pr(>F)   RESI   2.5%  97.5%
#> region      3   1.5959 0.1886 0.0373 0.0000 0.1057
#> age         1 117.7046 0.0000 0.2980 0.2405 0.3586
#> bmi         1  31.0708 0.0000 0.1512 0.1085 0.1990
#> sex         1   4.5624 0.0329 0.0521 0.0000 0.1130
#> region:age  3   1.1167 0.3412 0.0175 0.0000 0.0936
#> 
#> Overall RESI comparing model to intercept-only model:
#> 
#>   Res.Df Df       F Pr(>F)   RESI
#> 1   1328  9 20.2486      0 0.3631
#> 
#> Notes:
#> 1. The RESI was calculated using a robust covariance estimator.
#> 2. Confidence intervals were constructed using the quadratic form method.
#> 

# fit a reduced model for comparison
mod_red = lm(charges ~ bmi, data = RESI::insurance)

# running resi and including the reduced model will provide almost the exact same
# output as not including a reduced model. The difference is that the "overall"
# portion of the output will compare the full model to the reduced model.
# The "summary" and "anova" RESI estimates will be the same. (The bootstrapped
# confidence intervals may differ.)
resi(model.full = mod, model.reduced = mod_red, nboot = 10)
#> 
#> Analysis of effect sizes based on RESI:
#> Confidence level =  0.05
#> Full Model:lm(formula = charges ~ region * age + bmi + sex, data = RESI::insurance)
#> Reduced Model:lm(formula = charges ~ bmi, data = RESI::insurance)
#> 
#> 
#> Coefficient Table 
#>                       Estimate Std. Error t value Pr(>|t|)    RESI    2.5%
#> (Intercept)         -5359.4352  2175.9439 -2.4630   0.0139 -0.0679 -0.1213
#> regionnorthwest     -2339.4433  2395.1507 -0.9767   0.3289 -0.0269 -0.0810
#> regionsoutheast     -3230.8512  2643.1099 -1.2224   0.2218 -0.0337 -0.0877
#> regionsouthwest      -232.4839  2574.2823 -0.0903   0.9281 -0.0025 -0.0566
#> age                   220.3325    40.2091  5.4797   0.0000  0.1512  0.0929
#> bmi                   323.7725    58.0849  5.5741   0.0000  0.1537  0.1085
#> sexmale              1328.0215   621.7421  2.1360   0.0329  0.0588  0.0047
#> regionnorthwest:age    34.9040    57.2364  0.6098   0.5421  0.0168 -0.0373
#> regionsoutheast:age    83.6359    63.3258  1.3207   0.1868  0.0364 -0.0177
#> regionsouthwest:age   -33.6290    61.4065 -0.5476   0.5840 -0.0151 -0.0695
#>                       97.5%
#> (Intercept)         -0.0146
#> regionnorthwest      0.0271
#> regionsoutheast      0.0202
#> regionsouthwest      0.0516
#> age                  0.2097
#> bmi                  0.1990
#> sexmale              0.1130
#> regionnorthwest:age  0.0709
#> regionsoutheast:age  0.0906
#> regionsouthwest:age  0.0392
#> 
#> 
#> Analysis of Deviance Table (Type II tests)
#> 
#> Response: charges
#>            Df        F Pr(>F)   RESI   2.5%  97.5%
#> region      3   1.5959 0.1886 0.0373 0.0000 0.1057
#> age         1 117.7046 0.0000 0.2980 0.2405 0.3586
#> bmi         1  31.0708 0.0000 0.1512 0.1085 0.1990
#> sex         1   4.5624 0.0329 0.0521 0.0000 0.1130
#> region:age  3   1.1167 0.3412 0.0175 0.0000 0.0936
#> 
#> Overall RESI comparing full model to reduced model:
#> 
#>   Res.Df Df       F Pr(>F)   RESI
#> 1   1328  8 15.9113      0 0.3014
#> 
#> Notes:
#> 1. The RESI was calculated using a robust covariance estimator.
#> 2. Confidence intervals were constructed using the quadratic form method.
#> 

# used stored bootstrap results to get a different alpha-level confidence interval
summary(resi_obj, alpha = c(0.01, 0.1))
#> 
#> Analysis of effect sizes based on RESI:
#> Confidence level =  0.01 0.1
#> Call:  lm(formula = charges ~ region * age + bmi + sex, data = RESI::insurance)
#> 
#> Coefficient Table 
#>                       Estimate Std. Error t value Pr(>|t|)    RESI    0.5%
#> (Intercept)         -5359.4352  2175.9439 -2.4630   0.0139 -0.0679 -0.1381
#> regionnorthwest     -2339.4433  2395.1507 -0.9767   0.3289 -0.0269 -0.0980
#> regionsoutheast     -3230.8512  2643.1099 -1.2224   0.2218 -0.0337 -0.1046
#> regionsouthwest      -232.4839  2574.2823 -0.0903   0.9281 -0.0025 -0.0736
#> age                   220.3325    40.2091  5.4797   0.0000  0.1512  0.0745
#> bmi                   323.7725    58.0849  5.5741   0.0000  0.1537  0.0943
#> sexmale              1328.0215   621.7421  2.1360   0.0329  0.0588 -0.0123
#> regionnorthwest:age    34.9040    57.2364  0.6098   0.5421  0.0168 -0.0543
#> regionsoutheast:age    83.6359    63.3258  1.3207   0.1868  0.0364 -0.0347
#> regionsouthwest:age   -33.6290    61.4065 -0.5476   0.5840 -0.0151 -0.0865
#>                      99.5%      5%     95%
#> (Intercept)         0.0021 -0.1127 -0.0232
#> regionnorthwest     0.0441 -0.0723  0.0184
#> regionsoutheast     0.0372 -0.0790  0.0115
#> regionsouthwest     0.0686 -0.0479  0.0429
#> age                 0.2281  0.1022  0.2003
#> bmi                 0.2132  0.1158  0.1918
#> sexmale             0.1300  0.0134  0.1043
#> regionnorthwest:age 0.0879 -0.0286  0.0622
#> regionsoutheast:age 0.1076 -0.0090  0.0819
#> regionsouthwest:age 0.0563 -0.0607  0.0305
car::Anova(resi_obj, alpha = c(0.01, 0.1))
#>            Df        F  Pr(>F)     RESI     0.5%   99.5%       5%     95%
#> region      3   1.5959 0.18856 0.037299 0.000000 0.12391 0.000000 0.09632
#> age         1 117.7046 0.00000 0.298040 0.221910 0.37712 0.249961 0.34907
#> bmi         1  31.0708 0.00000 0.151211 0.094314 0.21324 0.115806 0.19175
#> sex         1   4.5624 0.03286 0.052051 0.000000 0.13000 0.011939 0.10428
#> region:age  3   1.1167 0.34115 0.017534 0.000000 0.11184 0.000000 0.08413

# the result of resi, as well as the summary or Anova of a `resi` object can be plotted
# if the resi object was created with the store.boot = `TRUE` option, any alpha
# can be specified
plot(resi_obj, alpha = 0.01)

# if the variable names on the y-axis are too long, you can reduce their size with
# the ycex.axis argument (or use regular common solutions like changing the margins)
plot(resi_obj, alpha = 0.01, ycex.axis = 0.5)


# for some model types and formula structures, data argument is required
if(requireNamespace("splines")){
  # fit logistic regression model with splines
  mod = glm(smoker ~ splines::ns(age, df = 3) + region, data = RESI::insurance,
    family = "binomial")

  # specify additional arguments to the variance-covariance function via vcov.args
  resi_obj = resi(mod, data = RESI::insurance, alpha = 0.01,
    vcov.args = list(type = "HC0"), nboot = 25)
  summary(resi_obj)
  car::Anova(resi_obj)}
#> Analysis of Deviance Table (Type II tests)
#> 
#> Response: smoker
#>                          Df  Chisq Pr(>Chisq)     RESI 0.5%    99.5%
#> splines::ns(age, df = 3)  3 1.4735    0.68841 0.000000    0 0.089997
#> region                    3 7.2960    0.06304 0.056663    0 0.138308


## RESI on a survival model with alternate Z2S
if(requireNamespace("survival")){
  # fit coxph model on example data from survival package
  # Note: for survival models, you need to specify robust variance in the model
  # creation. resi will ignore the vcovfunc argument for this reason.
  mod.coxph =  survival::coxph(survival::Surv(time, status) ~ age + sex + wt.loss,
   data=survival::lung, robust = TRUE)

  # run resi on the model
  # to use the alternative Z to RESI formula (which is equal in absolute value to the
  # chi-square to RESI (S) formula), specify unbiased = FALSE.
  resi(mod.coxph, data = survival::lung, unbiased = FALSE, nboot = 10)}
#> Loading required namespace: survival
#> 
#> Analysis of effect sizes based on RESI:
#> Confidence level =  0.05
#> Call:  survival::coxph(formula = survival::Surv(time, status) ~ age + 
#>     sex + wt.loss, data = survival::lung, robust = TRUE)
#> 
#> Coefficient Table 
#>         Estimate Std. Error z value Pr(>|z|)    RESI    2.5%   97.5%
#> age       0.0201     0.0101  1.9915   0.0464  0.1177  0.0082  0.3016
#> sex      -0.5210     0.1670 -3.1202   0.0018 -0.2020 -0.3004 -0.0520
#> wt.loss   0.0008     0.0060  0.1264   0.8994  0.0000 -0.0827  0.0835
#> 
#> 
#> Analysis of Deviance Table (Type II tests)
#> 
#> Response: survival::Surv(time, status)
#>         Df  Chisq Pr(>Chisq)   RESI   2.5%  97.5%
#> age      1 3.9662     0.0464 0.1177 0.0082 0.3016
#> sex      1 9.7357     0.0018 0.2020 0.0520 0.3004
#> wt.loss  1 0.0160     0.8994 0.0000 0.0000 0.1021
#> 
#> Overall RESI comparing model to intercept-only model:
#> 
#>      chi2 df      P   RESI   2.5%  97.5%
#> 1 13.7717  3 0.0032 0.2244 0.0994 0.3694
#> 
#> Notes:
#> 1. The RESI was calculated using a robust covariance estimator.
#> 2. Confidence intervals (CIs) constructed using 10 non-parametric bootstraps. 
#> 
```
