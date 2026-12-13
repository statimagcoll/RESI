# Robust Effect Size Index with Asymptotic Confidence Intervals

Computes RESI point estimates and asymptotic confidence intervals using
either a normal approximation (Zhang et al., 2025) or a quadratic-form
(Imhof/Davies) approach.

## Usage

``` r
resi_pe_asymptotic(
  model.full,
  data,
  vcovfunc = sandwich::vcovHC,
  coefficients = TRUE,
  anova = TRUE,
  alpha = 0.05,
  ci.method = c("qf", "normal", "cf"),
  ci.vcov.type = "HC3",
  unbiased = TRUE,
  Anova.args = list(),
  vcov.args = list(),
  resi.vcovfunc = NULL,
  resi.vcov.args = NULL,
  ...
)
```

## Arguments

- model.full:

  Fitted `lm` or `glm` model object.

- data:

  Data frame of model data.

- vcovfunc:

  Covariance estimator for the reported tests (standard errors and test
  statistics). Default
  [`sandwich::vcovHC`](https://zeileis.codeberg.page/sandwich/reference/vcovHC.html)
  (HC3).

- coefficients:

  Logical; include coefficient table. Default `TRUE`.

- anova:

  Logical; include anova table. Default `TRUE`.

- alpha:

  Numeric; significance level. Default `0.05`.

- ci.method:

  Character; `"qf"` (quadratic-form Imhof, default), `"normal"`
  (truncated normal), or `"cf"` (Cornish-Fisher test inversion).

- ci.vcov.type:

  Character; HC leverage weighting used to estimate the variance of the
  RESI estimate (the CI covariance), independently of the point
  estimator. The per-observation influence contributions of the
  coefficients and of the sandwich meat are leverage-adjusted with these
  weights. The robust lm/glm influence function includes the dependence
  of the meat on the estimated coefficients, which is nonzero when the
  mean model is misspecified. Default `"HC3"`. Supported:
  `"HC0"`–`"HC5"`, `"const"`. (Formerly `type`, still accepted with a
  warning.)

- unbiased:

  Logical; use bias-corrected RESI point estimate. Default `TRUE`.

- Anova.args:

  List; additional arguments passed to
  [`car::Anova`](https://rdrr.io/pkg/car/man/Anova.html).

- vcov.args:

  List; additional arguments passed to `vcovfunc`.

- resi.vcovfunc, resi.vcov.args:

  Covariance estimator for the RESI point estimate, and its arguments.
  Default `NULL`: HC0 when `vcovfunc` is
  [`sandwich::vcovHC`](https://zeileis.codeberg.page/sandwich/reference/vcovHC.html),
  otherwise `vcovfunc`. The interval is linearized at this estimator.
  Robust estimators are assumed to have sandwich form with the model's
  usual bread; [`stats::vcov`](https://rdrr.io/r/stats/vcov.html) gives
  the parametric estimator. See the Covariance estimators section of
  [`resi`](https://statimagcoll.github.io/RESI/reference/resi.md).

- ...:

  Ignored.

## Value

A list of class `"resi"` with `coefficients` and/or `anova` tables
containing RESI point estimates and CIs.
