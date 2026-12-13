# Changelog

## RESI (development version)

- Separate covariance roles for `lm`/`glm` (see “Covariance estimators”
  in [`?resi`](https://statimagcoll.github.io/RESI/reference/resi.md)):
  tests use `vcovfunc`/`vcov.args` (default HC3); the RESI point
  estimate uses `resi.vcovfunc`/`resi.vcov.args` (default HC0);
  asymptotic CIs use `ci.vcov.type` (default HC3). The HC3 point
  estimate was biased downward in small samples. To reproduce the
  previous estimates use `resi.vcov.args = list(type = "HC3")`. The
  `type` argument is deprecated.
- Robust `lm`/`glm` CIs include the derivative of the sandwich meat
  through the coefficient estimates. Disable it with
  `options(RESI.ci.meat_beta = FALSE)`.
- [`resi()`](https://statimagcoll.github.io/RESI/reference/resi.md) and
  [`resi_pe()`](https://statimagcoll.github.io/RESI/reference/resi_pe.md)
  for
  [`mgcv::gam`](https://rdrr.io/pkg/mgcv/man/gam.html)/[`mgcv::bam`](https://rdrr.io/pkg/mgcv/man/bam.html)
  estimate the RESI of each parametric term and smooth from an
  unpenalized refit of the model matrix, treating the basis as fixed.
  This is the projection of the population smooth onto the basis, net of
  the other terms. The lm/glm covariance roles apply, and
  `qf`/`normal`/`cf` CIs are available. Tests still come from
  [`mgcv::summary.gam`](https://rdrr.io/pkg/mgcv/man/summary.gam.html).
  Extended families, prior weights, offsets, and terms without an
  unpenalized null space fall back to the `summary.gam` RESI without
  CIs, with a warning.
- Mixed models (`lmerMod`, `lme`) use the same covariance roles. Tests
  use `vcovfunc` (CR3). The RESI estimate uses CR0 cluster-robust
  covariance. CIs use CR2-adjusted cluster scores
  (`ci.vcov.type = "CR2"`) with a t(g - 1) reference.
- The default `ci.method` for `lmerMod`/`lme` is now `"qf"`, matching
  `lm`/`glm`/`gam`. In simulations it gave better ANOVA coverage than
  `"normal"`. Coefficient CIs are unchanged because `"qf"` uses the
  signed normal interval for single coefficients.
- Fixed the fast CR2 covariance for clusters that alone determine a
  coefficient (for example, the only cluster at a level of a
  cluster-level factor). It now uses a generalized inverse root,
  matching `clubSandwich`.
- **Breaking:** GEE models (`geeglm`, `glmgee`, `gee`) report a single
  `RESI` column, the former `L-RESI`, scaled by the number of clusters.
  Its bootstrap CIs use the standard `2.5%`/`97.5%` columns, so
  [`print()`](https://rdrr.io/r/base/print.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), and
  [`anova()`](https://rdrr.io/r/stats/anova.html) work as for other
  models. This matches the mixed-model RESI at `level = 1`. The
  L-/CS-RESI distinction was replaced by level-based scaling (see
  “Clustered data” in
  [`?resi`](https://statimagcoll.github.io/RESI/reference/resi.md)). The
  cross-sectional RESI is opt-in with `cs = TRUE` (`CS-RESI` and `CS` CI
  columns).
- [`resi()`](https://statimagcoll.github.io/RESI/reference/resi.md) for
  `glmgee` works when called inside a function. It previously rebuilt
  its call from unevaluated arguments, so objects outside the global
  environment were not found. The glmgee tests are re-enabled.
- Bootstrap CIs recomputed at a different `alpha` now select the
  matching RESI estimates for coefficient, ANOVA, omnibus, and plotting
  methods, including opt-in CS-RESI columns and GEE fits without an
  overall test.
- New website articles: “RESI for Common Models: A Quick Guide”
  (`articles/resi_models`) and “CI Validation: Updates for lm/glm, Mixed
  Models, and GAMs” (`articles/ci_validation_updates`).

## RESI 1.5.1.9001

- Fixed
  [`resi_pe.lmerMod()`](https://statimagcoll.github.io/RESI/reference/resi_pe.md)
  handling for spline terms like `ns(Days, 3)` by reconstructing the
  auxiliary fixed-effects model data from the original model call and
  replacing deprecated `lme4::nobars` usage with
  [`reformulas::nobars`](https://rdrr.io/pkg/reformulas/man/nobars.html).
- [`resi()`](https://statimagcoll.github.io/RESI/reference/resi.md) now
  uses strict asymptotic CI dispatch for non-bootstrap methods (`qf`,
  `cf`, `normal`) with no automatic fallback to other methods.
- Updated `print.resi()` notes to report the actual CI method used
  (quadratic form, Cornish-Fisher, Gaussian normal, or bootstrap).
- Added regression tests for mixed-model spline handling, strict CI
  method behavior, CI note text, and improved determinism in randomized
  test fixtures.

## RESI 1.5.1

CRAN release: 2026-08-21

### RESI 1.5.1

- Minor bug fixes with website rendering.

### RESI 1.5.0

#### Bug Fixes

- Parametric estimator uses robust CIs (via type=‘HC3’) – this provides
  valid coverage for the expected value of the possibly biased
  estimator.
- Simulation calibration evaluation uses a true value that is consistent
  with the Monte Carlo simulation variance of R (RESI vector).

### RESI 1.4.2

#### New Features

- Added analytic confidence intervals based on quadratic form,
  Cornish-Fisher, and Normal approximations. `qf` is now the default
  confidence interval method for `lm` and `glm`.
- Added support for `robustbase` models (`lmrob` and `glmrob`) via new
  `resi_pe.lmrob`, `resi_pe.glmrob`, `resi.lmrob`, and `resi.glmrob`
  methods. Both default to `vcovfunc = stats::vcov`, which uses the
  model’s built-in robust sandwich variance. `glmrob` redirects
  [`sandwich::vcovHC`](https://zeileis.codeberg.page/sandwich/reference/vcovHC.html)
  to [`stats::vcov`](https://rdrr.io/r/stats/vcov.html) with a warning
  since `vcovHC` does not support `glmrob`
  ([\#12](https://github.com/statimagcoll/RESI/issues/12)).

#### Bug Fixes

- Fixed error when passing a `data` argument containing `NA`s to
  [`resi()`](https://statimagcoll.github.io/RESI/reference/resi.md) for
  GEE models (`geeglm`). Rows with `NA` in any model variable are now
  silently stripped before bootstrapping, matching the complete cases
  used to fit the model and preventing cluster-size mismatches during
  re-fitting ([\#51](https://github.com/statimagcoll/RESI/issues/51)).
- Fixed misleading error in
  [`summary.resi()`](https://statimagcoll.github.io/RESI/reference/summary.resi.md)
  when a different `alpha` level is requested but confidence intervals
  cannot be recomputed. The message now clearly explains that either (a)
  bootstrapping is not supported for the model type, or (b)
  [`resi()`](https://statimagcoll.github.io/RESI/reference/resi.md) was
  not run with `store.boot = TRUE`, and instructs the user to re-run
  [`resi()`](https://statimagcoll.github.io/RESI/reference/resi.md) with
  the desired `alpha` directly
  ([\#53](https://github.com/statimagcoll/RESI/issues/53)).
- Fixed
  [`resi()`](https://statimagcoll.github.io/RESI/reference/resi.md)
  failing to compute the overall Wald test when the model response is a
  computed expression (e.g. `log10(charges)` or `I(charges > 10000)`).
  Previously the intercept-only reduced model could not be fitted inside
  forked parallel workers because
  [`update()`](https://rdrr.io/r/stats/update.html) tried to re-evaluate
  the expression in an environment where the underlying variable was not
  in scope. The fix constructs the reduced-model formula using the
  already-evaluated column name from
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html), avoiding
  any re-evaluation.
- Added an informative error when `vcov.args = list(type = "const")` is
  passed together with `vcovfunc = sandwich::vcovHC`. The message
  explains that `type = "const"` is the OLS sandwich (not robust) and
  directs users to use `vcovfunc = stats::vcov` for parametric variance
  estimation instead
  ([\#50](https://github.com/statimagcoll/RESI/issues/50)).
- `resi_pe` now reports CS-RESI and L-RESI for `lmer`.

### RESI 1.3.2

- Added RESI estimation for `emmeans` objects
- Added support for `glmgee` models from `glmtoolbox`
- Added support for Gaussian models from `glmmTMB`
- Added pdf vignette (`vignette("RESI_paper")`)
- Fixed bug with `geeglm` objects not assigning weights properly with
  missing data
- Documentation fix for Linux systems

### RESI 1.3.0

- Added citation for Journal of Statistical Software paper
  <doi:10.18637/jss.v112.i03>
- Bug fix in cluster bootstrapping: Now correctly assigns the clustered
  IDs in the bootstrap
- Minor documentation updates

### RESI 1.2.4

- Minor bug and documentation fixes
- Website deployed

### RESI 1.2.0

- Implemented `boot` package for bootstrapping
  - `boot.results` element of `resi` object contains full `boot` object
  - Allows parallelization
- Updated `geeglm`/`gee` methods
- Revamped `plot.resi` function
- Added `ggplot` methods
- Added `omnibus` function to extract overall Wald test from `resi`
  object
- Combined `t2S` and `t2S_alt` into `t2S` and `z2S` and `z2S_alt` into
  `z2S`
- Substantially reduced code duplication between methods
- Expanded error checking and messaging
- Fixed error in `resi` when using a model with only one predictor
- Various typo fixes and cleaned up documentation

### RESI 1.1.1

- Minor argument consistency fix

### RESI 1.1.0

- Expanded longitudinal methods
  - `gee` and `geeglm` reporting valid confidence intervals
  - `gee` and `geeglm` report both a longitudinal RESI estimate and a
    cross-sectional RESI estimate
  - `lme` and `lmerMod` reports point estimates for longitudinal RESI
    only (confidence intervals in development)
  - `anova` option added for `geeglm`, `lme`, and `lmerMod`
  - Updated bootstrap sampling to ensure the correct number of clusters
- Error in `f2S` and `t2S_alt` formula corrected (denominator is now n
  instead of the residual degrees of freedom)
- Added bootstrap fail counter on `resi` for `nls` and `geeglm` model
  types
- Changed class of `summary` on a `resi` object to `summary_resi` for
  consistency
- Small typos and inconsistencies fixed

### RESI 1.0.5

- First version
