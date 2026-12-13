# Robust Effect Size Index (RESI) Point Estimation

This function will estimate the robust effect size (RESI) from Vandekar,
Tao, & Blume (2020). The overall RESI is estimated via a Wald test. RESI
is (optionally) estimated for each factor in coefficients-style table.
RESI is (optionally) estimated for each variable/interaction in an
Anova-style table for models with existing Anova methods. This function
is the building block for the
[`resi`](https://statimagcoll.github.io/RESI/reference/resi.md)
function.

## Usage

``` r
resi_pe(...)

# Default S3 method
resi_pe(
  model.full,
  model.reduced = NULL,
  data,
  anova = TRUE,
  coefficients = TRUE,
  overall = TRUE,
  vcovfunc = sandwich::vcovHC,
  Anova.args = list(),
  vcov.args = list(),
  unbiased = TRUE,
  waldtype = 0,
  resi.vcovfunc = NULL,
  resi.vcov.args = NULL,
  ...
)

# S3 method for class 'glm'
resi_pe(
  model.full,
  model.reduced = NULL,
  data,
  anova = TRUE,
  coefficients = TRUE,
  overall = TRUE,
  vcovfunc = sandwich::vcovHC,
  Anova.args = list(),
  vcov.args = list(),
  unbiased = TRUE,
  waldtype = 0,
  resi.vcovfunc = NULL,
  resi.vcov.args = NULL,
  ...
)

# S3 method for class 'lm'
resi_pe(
  model.full,
  model.reduced = NULL,
  data,
  anova = TRUE,
  coefficients = TRUE,
  vcovfunc = sandwich::vcovHC,
  Anova.args = list(),
  vcov.args = list(),
  unbiased = TRUE,
  overall = TRUE,
  ...
)

# S3 method for class 'nls'
resi_pe(
  model.full,
  model.reduced = NULL,
  data,
  coefficients = TRUE,
  anova = FALSE,
  vcovfunc = r_nlshc,
  vcov.args = list(),
  unbiased = TRUE,
  overall = TRUE,
  ...
)

# S3 method for class 'survreg'
resi_pe(
  model.full,
  model.reduced = NULL,
  data,
  anova = TRUE,
  coefficients = TRUE,
  vcovfunc = vcov,
  Anova.args = list(),
  unbiased = TRUE,
  overall = TRUE,
  ...
)

# S3 method for class 'coxph'
resi_pe(
  model.full,
  model.reduced = NULL,
  data,
  anova = TRUE,
  coefficients = TRUE,
  vcovfunc = vcov,
  Anova.args = list(),
  unbiased = TRUE,
  overall = TRUE,
  ...
)

# S3 method for class 'hurdle'
resi_pe(
  model.full,
  model.reduced = NULL,
  data,
  coefficients = TRUE,
  anova = TRUE,
  vcovfunc = sandwich::sandwich,
  vcov.args = list(),
  unbiased = TRUE,
  overall = TRUE,
  ...
)

# S3 method for class 'zeroinfl'
resi_pe(
  model.full,
  model.reduced = NULL,
  data,
  coefficients = TRUE,
  anova = TRUE,
  vcovfunc = sandwich::sandwich,
  vcov.args = list(),
  unbiased = TRUE,
  overall = TRUE,
  ...
)

# S3 method for class 'lmrob'
resi_pe(
  model.full,
  model.reduced = NULL,
  data,
  anova = TRUE,
  coefficients = TRUE,
  vcovfunc = stats::vcov,
  Anova.args = list(),
  vcov.args = list(),
  unbiased = TRUE,
  overall = TRUE,
  ...
)

# S3 method for class 'glmrob'
resi_pe(
  model.full,
  model.reduced = NULL,
  data,
  anova = TRUE,
  coefficients = TRUE,
  vcovfunc = stats::vcov,
  Anova.args = list(),
  vcov.args = list(),
  unbiased = TRUE,
  overall = TRUE,
  ...
)

# S3 method for class 'geeglm'
resi_pe(
  model.full,
  model.reduced = NULL,
  data,
  anova = TRUE,
  coefficients = TRUE,
  overall = TRUE,
  unbiased = TRUE,
  cs = FALSE,
  ...
)

# S3 method for class 'glmgee'
resi_pe(
  model.full,
  model.reduced = NULL,
  data,
  anova = TRUE,
  coefficients = TRUE,
  overall = TRUE,
  unbiased = TRUE,
  cs = FALSE,
  ...
)

# S3 method for class 'gee'
resi_pe(model.full, data, unbiased = TRUE, cs = FALSE, ...)

# S3 method for class 'glmmTMB'
resi_pe(
  model.full,
  anova = TRUE,
  vcovfunc = clubSandwich::vcovCR,
  Anova.args = list(),
  vcov.args = list(),
  ...
)

# S3 method for class 'emmGrid'
resi_pe(object, model, N = NULL, unbiased = TRUE, ...)

# S3 method for class 'lmerMod'
resi_pe(
  model.full,
  anova = TRUE,
  vcovfunc = clubSandwich::vcovCR,
  Anova.args = list(),
  vcov.args = list(),
  unbiased = TRUE,
  n = NULL,
  level = NULL,
  cluster = NULL,
  include_level = TRUE,
  resi.vcovfunc = NULL,
  resi.vcov.args = NULL,
  ...
)

# S3 method for class 'lme'
resi_pe(
  model.full,
  anova = TRUE,
  vcovfunc = clubSandwich::vcovCR,
  Anova.args = list(),
  vcov.args = list(),
  unbiased = TRUE,
  n = NULL,
  level = NULL,
  cluster = NULL,
  include_level = TRUE,
  resi.vcovfunc = NULL,
  resi.vcov.args = NULL,
  ...
)

# S3 method for class 'gam'
resi_pe(
  model.full,
  data = NULL,
  anova = TRUE,
  coefficients = TRUE,
  unbiased = TRUE,
  vcovfunc = stats::vcov,
  vcov.args = list(),
  resi.vcovfunc = NULL,
  resi.vcov.args = NULL,
  .lm_resi = NULL,
  ...
)
```

## Arguments

- ...:

  Ignored.

- model.full:

  `lm, glm, nls, survreg, coxph, hurdle, zeroinfl, gee, geeglm` or `lme`
  model object.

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

- vcovfunc:

  Covariance estimator for the reported tests. By default,
  sandwich::vcovHC (HC3). The RESI columns use \`resi.vcovfunc\`; see
  the Covariance estimators section of
  [`resi`](https://statimagcoll.github.io/RESI/reference/resi.md).

- Anova.args:

  List, additional arguments to be passed to Anova function.

- vcov.args:

  List, additional arguments to be passed to vcovfunc.

- unbiased:

  Logical, whether to use the unbiased or alternative T/Z statistic to
  RESI conversion. By default, \`TRUE\`. See details.

- waldtype:

  Numeric, indicates which function to use for overall Wald test. 0
  (default) = lmtest::waldtest Chi-square, 1 = lmtest::waldtest F, 2 =
  aod::wald.test

- resi.vcovfunc:

  Covariance estimator for the RESI point estimate. By default
  (\`NULL\`), HC0 when \`vcovfunc\` is sandwich::vcovHC, otherwise
  \`vcovfunc\`. See
  [`resi`](https://statimagcoll.github.io/RESI/reference/resi.md).

- resi.vcov.args:

  List, arguments for the RESI covariance estimator; by default
  (\`NULL\`) derived from \`vcov.args\`. See
  [`resi`](https://statimagcoll.github.io/RESI/reference/resi.md).

- cs:

  Logical; for GEE models, also estimate the cross-sectional RESI
  (\`CS-RESI\`). By default, \`FALSE\`.

- object:

  emmGrid object

- model:

  model used to generate emmeans

- N:

  sample size

- n:

  Optional positive scalar normalizing count applied to every
  coefficient and ANOVA term. If \`NULL\` (default), the count is
  term-specific (Lyu & Welsh, 2022): terms constant within the outermost
  grouping factor (including the intercept) use the number of outermost
  groups, and all other terms use the number of groups at \`level\`. A
  term with a random slope at a coarser grouping factor than this uses
  the number of groups of the coarsest such factor (e.g. the number of
  schools for \`year\` in \`(year \| school)\`), since that variance
  component drives the variance of its coefficient.

- level:

  Random-effect hierarchy level or grouping-factor name whose group
  count normalizes terms that vary within the outermost grouping factor.
  Numeric levels are ordered from outermost to innermost grouping (for
  \`egsingle\`, school is level 1 and student is level 2). If omitted,
  level 1 is used and a message names the grouping factor.

- cluster:

  Optional grouping-factor name or observation-length vector specifying
  the cluster used only by \`vcovfunc\`. \`NULL\` leaves the variance
  function's default unchanged. For \`clubSandwich::vcovCR\`, this is
  commonly the outermost grouping factor; it need not equal the level
  used to infer \`n\`.

- include_level:

  Logical; add \`Variation level\` and \`n level\` columns to
  coefficient and ANOVA tables (default \`TRUE\`). \`Variation level\`
  reports the lowest observed design level at which a term changes; \`n
  level\` reports the grouping factor whose count is the term's \`n\`.
  These can differ (e.g., \`year\` varies by occasion within a student,
  while its default \`n\` counts students). Explicit \`n\` overrides
  retain the design-derived variation label and mark \`n level\` as
  user-specified. Also adds one \`Var prop \<group\>\` column per
  grouping factor (outermost first): the share of the fixed-effect
  design column's (coefficients) or term's (ANOVA; pooled across its
  columns) observation- level sum of squares lying between units of that
  grouping factor within the next-outer one. The remainder, \`1 - sum\`,
  is the share varying within the innermost group. Values are \`NA\` for
  the intercept and for non-nested grouping factors.

- .lm_resi:

  Internal: precomputed fixed-basis RESI tables.

## Value

Returns a list containing RESI point estimates

## Details

The Robust Effect Size Index (RESI) is an effect size measure based on
M-estimators. This function is called by
[`resi`](https://statimagcoll.github.io/RESI/reference/resi.md) a
specified number of times to form bootstrapped confidence intervals.
Called by itself, this function will only calculate point estimates.

The RESI, denoted as S, is applicable across many model types. It is a
unitless index and can be easily be compared across models. The RESI can
also be converted to Cohen's *d*
([`S2d`](https://statimagcoll.github.io/RESI/reference/S2d.md)) under
model homoskedasticity.

The RESI is related to the non-centrality parameter of the test
statistic. The RESI estimate is consistent for all four (Chi-square, F,
T, and Z) types of statistics used. The Chi-square and F-based
calculations rely on asymptotic theory, so they may be biased in small
samples. When possible, the T and Z statistics are used. There are two
formulas for both the T and Z statistic conversion. The first (default,
unbiased = TRUE) are based on solving the expected value of the T or Z
statistic for the RESI. The alternative is based on squaring the T or Z
statistic and using the F or Chi-square statistic conversion. Both of
these methods are consistent, but the alternative exhibits a notable
amount of finite sample bias. The alternative may be appealing because
its absolute value will be equal to the RESI based on the F or
Chi-square statistic. The RESI based on the Chi-Square and F statistics
is always greater than or equal to 0. The type of statistic used is
listed with the output. See
[`f2S`](https://statimagcoll.github.io/RESI/reference/f2S.md),
[`chisq2S`](https://statimagcoll.github.io/RESI/reference/chisq2S.md),
[`t2S`](https://statimagcoll.github.io/RESI/reference/t2S.md), and
[`z2S`](https://statimagcoll.github.io/RESI/reference/z2S.md) for more
details on the formulas.

For GEE models (`geeglm`, `glmgee`, `gee`), the RESI is scaled by the
number of clusters. The cross-sectional RESI (CS-RESI) is added with
\`cs = TRUE\`. See the Clustered data section of
[`resi`](https://statimagcoll.github.io/RESI/reference/resi.md).

For `gam` and `bam` models, the tests (standard errors, statistics,
p-values) are those of
[`mgcv::summary.gam`](https://rdrr.io/pkg/mgcv/man/summary.gam.html)
with the covariance from `vcovfunc` (default: model-based `Vp`; e.g.
`function(object) stats::vcov(object, sandwich = TRUE)`). The RESI
targets the fixed-basis projection of the population smooth functions,
net of the other terms (T2(k)), and is estimated as for `lm`/`glm` from
the unpenalized refit on the same basis: an `lm` (Gaussian, identity
link) or `glm` on the model-matrix columns, one term per parametric term
and per smooth. `resi.vcovfunc`/`resi.vcov.args` are applied to this
refit (default HC0
[vcovHC](https://zeileis.codeberg.page/sandwich/reference/vcovHC.html)).
Fits with extended families, prior weights or offsets, or a
rank-deficient refit, use the RESI of the `summary.gam` statistics
instead ([`t2S`](https://statimagcoll.github.io/RESI/reference/t2S.md)/
[`z2S`](https://statimagcoll.github.io/RESI/reference/z2S.md);
[`f2S`](https://statimagcoll.github.io/RESI/reference/f2S.md)/[`chisq2S`](https://statimagcoll.github.io/RESI/reference/chisq2S.md)
with `Ref.df`), with a warning. Penalized terms without an unpenalized
null space (`bs = "re"`, shrinkage bases, or `select = TRUE`) have RESI
`NA`. The overall test is not computed for these models.

## Methods (by class)

- `resi_pe(default)`: RESI point estimation

- `resi_pe(glm)`: RESI point estimation for generalized linear models

- `resi_pe(lm)`: RESI point estimation for linear models

- `resi_pe(nls)`: RESI point estimation for nonlinear least squares
  models

- `resi_pe(survreg)`: RESI point estimation for survreg

- `resi_pe(coxph)`: RESI point estimation for coxph models

- `resi_pe(hurdle)`: RESI point estimation for hurdle models

- `resi_pe(zeroinfl)`: RESI point estimation for zeroinfl models

- `resi_pe(lmrob)`: RESI point estimation for lmrob objects (robustbase
  package)

- `resi_pe(glmrob)`: RESI point estimation for glmrob objects
  (robustbase package)

- `resi_pe(geeglm)`: RESI point estimation for geeglm object

- `resi_pe(glmgee)`: RESI point estimation for glmgee object

- `resi_pe(gee)`: RESI point estimation for gee object

- `resi_pe(glmmTMB)`: RESI point estimation for glmmTMB object -
  Gaussian only

- `resi_pe(emmGrid)`: RESI point estimation for emmeans object

- `resi_pe(lmerMod)`: Mixed-model RESI point estimation

- `resi_pe(lme)`: Mixed-model RESI point estimation

- `resi_pe(gam)`: RESI point estimation for generalized additive models
  ([`mgcv::gam`](https://rdrr.io/pkg/mgcv/man/gam.html) and
  [`mgcv::bam`](https://rdrr.io/pkg/mgcv/man/bam.html) fits)

## References

Vandekar S, Tao R, Blume J. A Robust Effect Size Index. *Psychometrika*.
2020 Mar;85(1):232-246. doi: 10.1007/s11336-020-09698-2.

## Examples

``` r
# This function produces point estimates for the RESI. The resi function will
# provide the same point estimates but adds confidence intervals. See resi for
# more detailed examples.

## resi_pe for a linear model
# fit linear model
mod <- lm(charges ~ region * age + bmi + sex, data = RESI::insurance)
# run resi_pe on the model
resi_pe(mod)
#> 
#> Analysis of effect sizes based on RESI:
#> Confidence level = 
#> Call:  lm(formula = charges ~ region * age + bmi + sex, data = RESI::insurance)
#> 
#> Coefficient Table 
#>                       Estimate Std. Error t value Pr(>|t|)    RESI
#> (Intercept)         -5359.4352  2175.9439 -2.4630   0.0139 -0.0679
#> regionnorthwest     -2339.4433  2395.1507 -0.9767   0.3289 -0.0269
#> regionsoutheast     -3230.8512  2643.1099 -1.2224   0.2218 -0.0337
#> regionsouthwest      -232.4839  2574.2823 -0.0903   0.9281 -0.0025
#> age                   220.3325    40.2091  5.4797   0.0000  0.1512
#> bmi                   323.7725    58.0849  5.5741   0.0000  0.1537
#> sexmale              1328.0215   621.7421  2.1360   0.0329  0.0588
#> regionnorthwest:age    34.9040    57.2364  0.6098   0.5421  0.0168
#> regionsoutheast:age    83.6359    63.3258  1.3207   0.1868  0.0364
#> regionsouthwest:age   -33.6290    61.4065 -0.5476   0.5840 -0.0151
#> 
#> 
#> Analysis of Deviance Table (Type II tests)
#> 
#> Response: charges
#>            Df        F Pr(>F)   RESI
#> region      3   1.5959 0.1886 0.0373
#> age         1 117.7046 0.0000 0.2980
#> bmi         1  31.0708 0.0000 0.1512
#> sex         1   4.5624 0.0329 0.0521
#> region:age  3   1.1167 0.3412 0.0175
#> 
#> Overall RESI comparing model to intercept-only model:
#> 
#>   Res.Df Df       F Pr(>F)   RESI
#> 1   1328  9 20.2486      0 0.3631
#> 
#> Notes:
#> 1. The RESI was calculated using a robust covariance estimator.

# if you want to have RESI estimates in the coefficient table that are equal in absolute
# value to those in the Anova table (except for those with >1 df and/or included in other
# interaction terms), you can specify unbiased = FALSE to use the alternate conversion.
resi_pe(mod, unbiased = FALSE)
#> 
#> Analysis of effect sizes based on RESI:
#> Confidence level = 
#> Call:  lm(formula = charges ~ region * age + bmi + sex, data = RESI::insurance)
#> 
#> Coefficient Table 
#>                       Estimate Std. Error t value Pr(>|t|)    RESI
#> (Intercept)         -5359.4352  2175.9439 -2.4630   0.0139 -0.0622
#> regionnorthwest     -2339.4433  2395.1507 -0.9767   0.3289  0.0000
#> regionsoutheast     -3230.8512  2643.1099 -1.2224   0.2218 -0.0197
#> regionsouthwest      -232.4839  2574.2823 -0.0903   0.9281  0.0000
#> age                   220.3325    40.2091  5.4797   0.0000  0.1487
#> bmi                   323.7725    58.0849  5.5741   0.0000  0.1512
#> sexmale              1328.0215   621.7421  2.1360   0.0329  0.0521
#> regionnorthwest:age    34.9040    57.2364  0.6098   0.5421  0.0000
#> regionsoutheast:age    83.6359    63.3258  1.3207   0.1868  0.0241
#> regionsouthwest:age   -33.6290    61.4065 -0.5476   0.5840  0.0000
#> 
#> 
#> Analysis of Deviance Table (Type II tests)
#> 
#> Response: charges
#>            Df        F Pr(>F)   RESI
#> region      3   1.5959 0.1886 0.0373
#> age         1 117.7046 0.0000 0.2980
#> bmi         1  31.0708 0.0000 0.1512
#> sex         1   4.5624 0.0329 0.0521
#> region:age  3   1.1167 0.3412 0.0175
#> 
#> Overall RESI comparing model to intercept-only model:
#> 
#>   Res.Df Df       F Pr(>F)   RESI
#> 1   1328  9 20.2486      0 0.3631
#> 
#> Notes:
#> 1. The RESI was calculated using a robust covariance estimator.
```
