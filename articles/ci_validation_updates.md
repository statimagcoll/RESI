# Confidence Interval Updates: Simulation Results

## Overview

This article evaluates the confidence intervals (CIs) for the robust
effect size index (RESI) added or changed in the current development
version of RESI. It complements the [asymptotic CI validation
article](https://statimagcoll.github.io/RESI/articles/ci_validation.md),
which evaluated the CI methods for `lm` and `glm` in the previous
version.

The main change is that each robust fit now uses up to three covariance
estimators, each with a separate role:

| Role | Argument | lm/glm | lmerMod/lme | gam/bam |
|----|----|----|----|----|
| Tests (summary/Anova p-values) | `vcovfunc`, `vcov.args` | HC3 | CR3 | mgcv `Vp` |
| RESI point estimate | `resi.vcovfunc`, `resi.vcov.args` | HC0 | CR0 | HC0 |
| CI variance | `ci.vcov.type` | HC3 | CR2 | HC3 |

The RESI is a population parameter defined by the asymptotic
(HC0/CR0-type) sandwich covariance, so the point estimate uses HC0/CR0.
Small-sample-corrected estimators (HC3/CR2) are used for tests and for
the CI standard errors, where they improve coverage. Use
`resi.vcovfunc = stats::vcov` to get the parametric (model-based) RESI.

All results below are from existing simulation runs. Coverage is the
proportion of replicates whose 95% CI contains the population RESI. The
grey band in coverage figures shows the Monte Carlo 95% range around
0.95 for 1000 replicates.

------------------------------------------------------------------------

## Linear and generalized linear models

### Design

These results use the same `insurance` plasmode design as the
[asymptotic CI validation
article](https://statimagcoll.github.io/RESI/articles/ci_validation.md):
1000 bootstrap samples of size $`n`$ from the `insurance` data. The
models are

- `lm`:
  `log10(charges) ~ ns(age, df = 3) * sex + bmi + smoker + region`;
- `glm` (binomial):
  `I(charges > 15000) ~ ns(age, df = 3) * sex + bmi + smoker + region`.

Results use the default quadratic-form (`"qf"`) CI. Robust targets are
computed with the HC0 sandwich on the full data. Two versions are
compared:

- **Previous**: the RESI estimate and CI both used the HC3 covariance.
- **Current**: the RESI estimate uses HC0. The CI uses HC3 and adds the
  variability of the sandwich meat through $`\hat\beta`$
  (`options(RESI.ci.meat_beta = TRUE)`, the default).

Parametric ([`stats::vcov`](https://rdrr.io/r/stats/vcov.html)) results
are unchanged by the update and are not shown.

### Coverage summary

Each line shows the mean coverage across terms; the shaded ribbon shows
the range across terms. The current version is close to nominal from
$`n = 50`$ for `lm`. For `glm`, the two versions agree for
$`n \geq 200`$. At $`n \leq 100`$, logistic fits often show
(quasi-)separation, so both versions are unstable there.

![](ci_validation_updates_files/figure-html/lmglm-summary-1.png)

### Coverage by term

#### lm coefficients

![](ci_validation_updates_files/figure-html/lm-coef-1.png)

#### lm ANOVA

![](ci_validation_updates_files/figure-html/lm-anova-1.png)

#### glm coefficients

![](ci_validation_updates_files/figure-html/glm-coef-1.png)

#### glm ANOVA

![](ci_validation_updates_files/figure-html/glm-anova-1.png)

### Point estimate bias

Bias of the robust RESI estimate relative to the population (HC0) RESI.
The HC3 estimate used previously is biased toward zero for terms with
high-leverage observations, such as `smoker` (bias -0.39 at $`n = 50`$).
The HC0 estimate removes most of this bias, which is the main reason
coverage improved for `lm`. For the multi-df spline terms, the HC0
estimate is biased upward at $`n \leq 200`$ (as is any $`\chi^2`$-based
estimate with several degrees of freedom), but the HC3 CI still covers.
Both versions converge to the target.

#### lm ANOVA

![](ci_validation_updates_files/figure-html/lm-bias-1.png)

#### glm ANOVA (n ≥ 200)

![](ci_validation_updates_files/figure-html/glm-bias-1.png)

------------------------------------------------------------------------

## Linear mixed models

### Design

[`resi()`](https://statimagcoll.github.io/RESI/reference/resi.md) now
provides CIs for [`lme4::lmer`](https://rdrr.io/pkg/lme4/man/lmer.html)
(`lmerMod`) and [`nlme::lme`](https://rdrr.io/pkg/nlme/man/lme.html)
fits. RESI estimates use a term-specific sample size: the number of
clusters for terms that are constant within the outermost cluster, and
the number of units at `level` otherwise ([Lyu and Welsh,
2022](https://doi.org/10.1080/01621459.2021.1928512)). Robust intervals
use cluster-robust (CR2) scores and a $`t`$ (or $`F`$) reference
distribution with $`g - 1`$ degrees of freedom, where $`g`$ is the
number of clusters.

Three hybrid plasmode designs were simulated (1000 replicates per cell).
Outcomes were generated from the full-data fit, with random effects
resampled from the fitted BLUPs:

- **A**:
  [`mlmRev::egsingle`](https://rdrr.io/pkg/mlmRev/man/egsingle.html),
  `math ~ year + female + black + hispanic + size_100 + lowinc_10 + (1 | schoolid/childid)`.
- **B**: as A, with a child-level random slope,
  `(1 | schoolid) + (year | childid:schoolid)`.
- **STAR** (out-of-sample check,
  [`mlmRev::star`](https://rdrr.io/pkg/mlmRev/man/star.html)):
  `math ~ yrs + sx + black + ses + cltype + schtype3 + fl_10 + (1 | sch/sid)`.

The cells cross $`g \in \{15, 100\}`$ schools with $`m \in \{25, 200\}`$
students per school. The target is $`S_m`$, the population RESI for the
simulated per-school sample size. Four covariance choices are compared:

| Label | RESI estimate | CI scores |
|----|----|----|
| **split-CR2 (default)** | CR0 | CR2 |
| CR2-CR2 | CR2 | CR2 |
| earlier draft | CR2 | CR0 |
| model | model-based (`resi.vcovfunc = stats::vcov`) | model-based, normal reference |

### Coverage

Each point is one term. At $`g = 15`$ schools, the default split-CR2
interval keeps coverage near 0.95 (mean 0.94–0.95, minimum 0.91 for the
coefficient and QF ANOVA intervals). CR2-CR2 (minimum 0.88) and the
earlier draft (minimum 0.85) undercover for some terms. At $`g = 100`$,
all robust choices perform about the same. Model-based intervals cover
well here because the simulated data satisfy the model’s assumptions.

#### Coefficients (normal CI)

![](ci_validation_updates_files/figure-html/mixed-coef-1.png)

#### Coefficients (QF CI, default)

![](ci_validation_updates_files/figure-html/mixed-coef-qf-1.png)

#### ANOVA (QF CI, default)

![](ci_validation_updates_files/figure-html/mixed-anova-1.png)

### Point estimate bias

Relative bias, $`(\bar{\hat S} - S_m)/S_m`$, for terms with
$`|S_m| \geq 0.1`$; relative bias is unstable for terms near zero. The
robust CR0 estimate is biased upward when there are few clusters: at
$`g = 15`$ the median across terms is about +9% to +14%, and some terms
exceed +20%. The bias is about +1% at $`g = 100`$. The model-based
estimate is nearly unbiased when the model is correct. If there are few
clusters, consider `resi.vcov.args = list(type = "CR2")` or the
model-based estimate (see
[`?resi`](https://statimagcoll.github.io/RESI/reference/resi.md)).

![](ci_validation_updates_files/figure-html/mixed-bias-1.png)

------------------------------------------------------------------------

## Generalized additive models

### Design

[`resi()`](https://statimagcoll.github.io/RESI/reference/resi.md) for
[`mgcv::gam`](https://rdrr.io/pkg/mgcv/man/gam.html) and
[`mgcv::bam`](https://rdrr.io/pkg/mgcv/man/bam.html) fits refits the
model matrix of the penalized fit as an unpenalized `lm` or `glm`,
treating the spline basis as fixed. It then uses the `lm`/`glm`
machinery above, with the HC0 estimate and the HC3 CI. Each replicate
resamples the `insurance` data with replacement and adds a null
covariate $`z \sim U(0, 1)`$. It then places knots in the sample, fits a
penalized REML `gam`, and calls
[`resi()`](https://statimagcoll.github.io/RESI/reference/resi.md) with
default settings (robust) and with `resi.vcovfunc = stats::vcov`
(model-based). The models use cubic regression splines with basis
dimension $`k`$:

- Gaussian:
  `log10(charges) ~ smoker + sex + region + children + s(age) + s(bmi) + s(age, by = smoker) + s(bmi, by = smoker) + s(z)`;
- Binomial:
  `I(charges > 15000) ~ smoker + sex + region + children + s(age) + s(bmi) + s(z)`.

Targets are the population RESI values from an unpenalized fit to the
full data, with population knots. There are 1000 replicates per sample
size: $`n = 250`$–$`2000`$ for the Gaussian models and
$`n = 500`$–$`4000`$ for the binomial model. The Gaussian $`k = 5`$
setting adds 300 replicates at $`n = 4000`$–$`16000`$ (robust only).

### Coverage

Robust ANOVA coverage is mostly 0.92–0.97, and the null term `s(z)`
covers at 0.93 or higher. The exceptions are:

- `s(bmi)`: 0.77–0.87 in the binomial model, 0.81–0.84 in the Gaussian
  $`k = 5`$ model at $`500 \leq n \leq 2000`$, and 0.85–0.89 with
  $`k = 10`$ at $`n \geq 1000`$. Most of the influence for `s(bmi)`
  comes from a few observations near the boundary knots, so the variance
  estimate converges slowly. With $`k = 5`$, coverage reaches 0.93–0.95
  at $`n \geq 4000`$.
- With $`k = 10`$ at $`n = 250`$, there are 25 or more parameters for
  about 250 observations, and coverage falls to 0.66 for
  `s(bmi):smokeryes` and 0.88 for `smoker` and `s(age)`. It recovers by
  $`n = 500`$–$`1000`$.

Model-based intervals undercover for `smoker` at small $`n`$ because the
outcome is heteroskedastic across smoking groups.

#### Gaussian, k = 5: ANOVA

![](ci_validation_updates_files/figure-html/gam-g5-anova-1.png)

#### Gaussian, k = 5: coefficients

![](ci_validation_updates_files/figure-html/gam-g5-coef-1.png)

#### Gaussian, k = 10: ANOVA

![](ci_validation_updates_files/figure-html/gam-g10-anova-1.png)

#### Binomial, k = 5: ANOVA

![](ci_validation_updates_files/figure-html/gam-b5-anova-1.png)

#### Binomial, k = 5: coefficients

![](ci_validation_updates_files/figure-html/gam-b5-coef-1.png)

### Point estimate bias

Bias of the RESI estimate for the ANOVA terms, $`\bar{\hat S} - S`$.
Each panel has its own y-axis. Robust and model-based estimates have
different targets because they use different covariances. Both converge
to their targets as $`n`$ increases.

#### Gaussian, k = 5

![](ci_validation_updates_files/figure-html/gam-bias-g5-1.png)

#### Gaussian, k = 10

![](ci_validation_updates_files/figure-html/gam-bias-g10-1.png)

#### Binomial, k = 5

![](ci_validation_updates_files/figure-html/gam-bias-b5-1.png)

### gam and bam

`bam` fits use the same knots as `gam`, but a different basis within
each smooth. RESI estimates and normal CIs are identical.
Multi-degree-of-freedom QF bounds can differ in the third decimal place,
because the QF variance depends on the parameterization. The difference
is of order $`1/n`$, which is smaller than the CI width (order
$`n^{-1/2}`$).

------------------------------------------------------------------------

## Session info

    ## R version 4.6.2 (2026-10-29)
    ## Platform: x86_64-pc-linux-gnu
    ## Running under: Ubuntu 26.04.1 LTS
    ## 
    ## Matrix products: default
    ## BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
    ## LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
    ## 
    ## locale:
    ##  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
    ##  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
    ##  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
    ## [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
    ## 
    ## time zone: UTC
    ## tzcode source: system (glibc)
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ## [1] ggplot2_4.0.5
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] vctrs_0.7.4        cli_3.6.6          knitr_1.52         rlang_1.3.0       
    ##  [5] xfun_0.63          otel_0.3.0         generics_0.1.4     S7_1.0.1          
    ##  [9] textshaping_1.1.0  jsonlite_2.0.0     labeling_0.4.3     glue_1.8.1        
    ## [13] htmltools_0.5.9    ragg_1.6.0         sass_0.5.0         scales_1.4.0      
    ## [17] rmarkdown_2.32     grid_4.6.2         tibble_3.3.1       evaluate_1.0.5    
    ## [21] jquerylib_0.1.4    fastmap_1.2.0      yaml_2.3.12        lifecycle_1.0.5   
    ## [25] compiler_4.6.2     dplyr_1.2.1        RColorBrewer_1.1-3 fs_2.1.0          
    ## [29] pkgconfig_2.0.3    farver_2.1.2       systemfonts_1.3.6  digest_0.6.39     
    ## [33] R6_2.6.1           tidyselect_1.2.1   pillar_1.11.1      magrittr_2.0.5    
    ## [37] bslib_0.12.0       withr_3.0.3        tools_4.6.2        gtable_0.3.6      
    ## [41] pkgdown_2.2.1      cachem_1.1.0       desc_1.4.3
