# RESI for Common Models: A Quick Guide

The robust effect size index (RESI) is a unitless effect size for any
model parameter or test ([Vandekar, Tao, and Blume,
2020](https://doi.org/10.1007/s11336-020-09698-2); [Jones et al.,
2025](https://doi.org/10.18637/jss.v112.i03)).
[`resi()`](https://statimagcoll.github.io/RESI/reference/resi.md) adds
RESI estimates and confidence intervals (CIs) to the coefficient and
ANOVA tables of a fitted model.

- **Robust RESI (default, recommended).** It is consistent even when the
  variance model is wrong (for example, under heteroskedasticity or
  misspecified correlation).
- **Parametric RESI.** It assumes the model’s variance is correct. Add
  `resi.vcovfunc = stats::vcov`.

Each section below is self-contained and can be copied as is. The code
uses the recommended settings for each model type. Tables are printed
with [`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html), and
figures are drawn with the package’s
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods. The
[CI validation
article](https://statimagcoll.github.io/RESI/articles/ci_validation_updates.md)
shows simulation results for these settings.

## Linear model (`lm`)

### Computing robust/parametric RESI

``` r

library(RESI)
fit <- lm(charges ~ age + bmi + sex + smoker + region, data = insurance)
rob <- resi(fit)                                  # robust (default)
param <- resi(fit, resi.vcovfunc = stats::vcov)     # parametric
```

### Coefficient and Anova table and figure results

``` r

knitr::kable(summary(rob)$coefficients, digits = 3)
```

|                 |   Estimate | Std. Error | t value | Pr(\>\|t\|) |   RESI |   2.5% |  97.5% |
|:----------------|-----------:|-----------:|--------:|------------:|-------:|-------:|-------:|
| (Intercept)     | -11556.957 |   1050.691 | -10.999 |       0.000 | -0.303 | -0.361 | -0.245 |
| age             |    258.540 |     12.049 |  21.458 |       0.000 |  0.591 |  0.519 |  0.663 |
| bmi             |    340.459 |     31.848 |  10.690 |       0.000 |  0.295 |  0.246 |  0.344 |
| sexmale         |   -111.570 |    335.990 |  -0.332 |       0.740 | -0.009 | -0.063 |  0.045 |
| smoker          |  23862.906 |    577.120 |  41.348 |       0.000 |  1.139 |  1.037 |  1.242 |
| regionnorthwest |   -304.104 |    490.502 |  -0.620 |       0.535 | -0.017 | -0.071 |  0.037 |
| regionsoutheast |  -1039.202 |    507.063 |  -2.049 |       0.041 | -0.056 | -0.110 | -0.002 |
| regionsouthwest |   -916.441 |    462.701 |  -1.981 |       0.048 | -0.054 | -0.108 | -0.001 |

``` r

knitr::kable(anova(rob), digits = 3)
```

|        |  Df |        F | Pr(\>F) |  RESI |  2.5% | 97.5% |
|:-------|----:|---------:|--------:|------:|------:|------:|
| age    |   1 |  460.436 |   0.000 | 0.590 | 0.519 | 0.663 |
| bmi    |   1 |  114.276 |   0.000 | 0.293 | 0.246 | 0.344 |
| sex    |   1 |    0.110 |   0.740 | 0.000 | 0.000 | 0.061 |
| smoker |   1 | 1709.676 |   0.000 | 1.138 | 1.037 | 1.242 |
| region |   3 |    2.006 |   0.111 | 0.048 | 0.000 | 0.112 |

``` r

plot(rob)
```

![](resi_models_files/figure-html/lm-plots-1.png)

``` r

plot(anova(rob))
```

![](resi_models_files/figure-html/lm-plots-2.png)

## Logistic regression (`glm`)

### Computing robust/parametric RESI

``` r

library(RESI)
fit <- glm(I(charges > 15000) ~ age + bmi + sex + smoker + region,
           family = binomial, data = insurance)
rob <- resi(fit)                                  # robust (default)
param <- resi(fit, resi.vcovfunc = stats::vcov)     # parametric
```

### Coefficient and Anova table and figure results

``` r

knitr::kable(summary(rob)$coefficients, digits = 3)
```

|                 | Estimate | Std. Error | z value | Pr(\>\|z\|) |   RESI |   2.5% |  97.5% |
|:----------------|---------:|-----------:|--------:|------------:|-------:|-------:|-------:|
| (Intercept)     |   -4.745 |      0.753 |  -6.300 |       0.000 | -0.174 | -0.218 | -0.129 |
| age             |    0.029 |      0.009 |   3.355 |       0.001 |  0.092 |  0.043 |  0.142 |
| bmi             |    0.042 |      0.018 |   2.343 |       0.019 |  0.065 |  0.011 |  0.119 |
| sexmale         |   -0.013 |      0.216 |  -0.062 |       0.951 | -0.002 | -0.056 |  0.052 |
| smoker          |    6.273 |      0.385 |  16.278 |       0.000 |  0.450 |  0.328 |  0.571 |
| regionnorthwest |    0.016 |      0.316 |   0.051 |       0.959 |  0.001 | -0.053 |  0.055 |
| regionsoutheast |   -0.066 |      0.322 |  -0.204 |       0.838 | -0.006 | -0.060 |  0.049 |
| regionsouthwest |   -0.526 |      0.336 |  -1.566 |       0.117 | -0.043 | -0.097 |  0.011 |

``` r

knitr::kable(anova(rob), digits = 3)
```

|        |  Df |   Chisq | Pr(\>Chisq) |  RESI |  2.5% | 97.5% |
|:-------|----:|--------:|------------:|------:|------:|------:|
| age    |   1 |  11.255 |       0.001 | 0.088 | 0.043 | 0.142 |
| bmi    |   1 |   5.491 |       0.019 | 0.059 | 0.008 | 0.119 |
| sex    |   1 |   0.004 |       0.951 | 0.000 | 0.000 | 0.032 |
| smoker |   1 | 264.988 |       0.000 | 0.449 | 0.328 | 0.571 |
| region |   3 |   3.835 |       0.280 | 0.026 | 0.000 | 0.093 |

``` r

plot(rob)
```

![](resi_models_files/figure-html/glm-plots-1.png)

``` r

plot(anova(rob))
```

![](resi_models_files/figure-html/glm-plots-2.png)

## Linear mixed model (`lmer` or `lme`)

For mixed models, each RESI is scaled by a term-specific sample size. A
term that is constant within a cluster (for example, a subject-level
covariate) uses the number of clusters. Other terms use the number of
units at `level`; `level = 1` gives the effect size per subject. Robust
CIs use cluster-robust (CR2) standard errors with a $`t`$ reference on
$`g - 1`$ degrees of freedom, where $`g`$ is the number of clusters. The
default `ci.method = "qf"` gave the best ANOVA coverage in simulations.

### Computing robust/parametric RESI

``` r

library(RESI)
library(lme4)
fit <- lmer(Reaction ~ Days + (Days | Subject), data = sleepstudy)
rob <- resi(fit, level = 1)                                 # robust (default)
param <- resi(fit, level = 1, resi.vcovfunc = stats::vcov) # parametric
```

The same code works for
[`nlme::lme`](https://rdrr.io/pkg/nlme/man/lme.html):

``` r

library(nlme)
fit_lme <- lme(Reaction ~ Days, random = ~ Days | Subject, data = sleepstudy)
rob_lme <- resi(fit_lme, level = 1)
```

### Coefficient and Anova table and figure results

``` r

knitr::kable(summary(rob)$coefficients, digits = 3)
```

|  | Estimate | Std. Error | t value | Robust.SE | Wald | RESI | 2.5% | 97.5% | Term | n | Variation level | n level | Var prop Subject |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|:---|---:|:---|:---|---:|
| (Intercept) | 251.405 | 6.825 | 36.838 | 7.022 | 1281.669 | 8.935 | 6.377 | 11.492 | (Intercept) | 18 | overall/intercept | Subject | NA |
| Days | 10.467 | 1.546 | 6.771 | 1.591 | 43.306 | 1.642 | 0.870 | 2.415 | Days | 18 | observation within Subject | Subject | 0 |

``` r

knitr::kable(anova(rob), digits = 3)
```

|  | Chisq | Df | Pr(\>Chisq) | RESI | 2.5% | 97.5% | n | Variation level | n level | Var prop Subject |
|:---|---:|---:|---:|---:|---:|---:|---:|:---|:---|---:|
| Days | 43.306 | 1 | 0 | 1.625 | 0.87 | 2.414 | 18 | observation within Subject | Subject | 0 |

``` r

plot(rob)
```

![](resi_models_files/figure-html/lmer-plots-1.png)

``` r

plot(anova(rob))
```

![](resi_models_files/figure-html/lmer-plots-2.png)

## Generalized additive model (`gam` or `bam`)

For `mgcv` fits,
[`resi()`](https://statimagcoll.github.io/RESI/reference/resi.md) treats
the fitted spline basis as fixed and uses the `lm`/`glm` methods above.
The ANOVA table gives one RESI for each smooth term.

### Computing robust/parametric RESI

``` r

library(RESI)
library(mgcv)
fit <- gam(charges ~ s(age) + s(bmi) + sex + smoker + region,
           data = insurance, method = "REML")
rob <- resi(fit)                                  # robust (default)
param <- resi(fit, resi.vcovfunc = stats::vcov)     # parametric
```

The same code works for `bam`:

``` r

fit_bam <- bam(charges ~ s(age) + s(bmi) + sex + smoker + region, data = insurance)
rob_bam <- resi(fit_bam)
```

### Coefficient and Anova table and figure results

``` r

knitr::kable(summary(rob)$coefficients, digits = 3)
```

|                 |  Estimate | Std. Error | t value | Pr(\>\|t\|) |   RESI |   2.5% |  97.5% |
|:----------------|----------:|-----------:|--------:|------------:|-------:|-------:|-------:|
| (Intercept)     |  9014.278 |    384.435 |  23.448 |       0.000 |  0.633 |  0.569 |  0.698 |
| sexmale         |  -122.790 |    331.324 |  -0.371 |       0.711 | -0.011 | -0.065 |  0.044 |
| smoker          | 23884.396 |    411.373 |  58.060 |       0.000 |  1.184 |  1.076 |  1.294 |
| regionnorthwest |  -341.681 |    474.884 |  -0.720 |       0.472 | -0.020 | -0.075 |  0.035 |
| regionsoutheast |  -948.221 |    477.096 |  -1.987 |       0.047 | -0.050 | -0.104 |  0.005 |
| regionsouthwest |  -955.074 |    476.192 |  -2.006 |       0.045 | -0.058 | -0.112 | -0.004 |

``` r

knitr::kable(anova(rob), digits = 3)
```

|        |   edf |    Df |        F | Pr(\>F) |  RESI |  2.5% | 97.5% |
|:-------|------:|------:|---------:|--------:|------:|------:|------:|
| sex    |    NA | 1.000 |    0.137 |   0.711 | 0.000 | 0.000 | 0.064 |
| smoker |    NA | 1.000 | 3370.986 |   0.000 | 1.183 | 1.076 | 1.294 |
| region |    NA | 3.000 |    1.930 |   0.123 | 0.044 | 0.000 | 0.109 |
| s(age) | 2.449 | 3.043 |  157.350 |   0.000 | 0.609 | 0.537 | 0.682 |
| s(bmi) | 4.348 | 5.416 |   29.351 |   0.000 | 0.336 | 0.278 | 0.391 |

``` r

plot(rob)
```

![](resi_models_files/figure-html/gam-plots-1.png)

``` r

plot(anova(rob))
```

![](resi_models_files/figure-html/gam-plots-2.png)

## Generalized estimating equations (`geeglm`)

A GEE is already robust, so there is no parametric version. The RESI is
scaled by the number of clusters (here, subjects), so it equals the
mixed-model RESI with `level = 1`. CIs use a bootstrap that resamples
clusters (`nboot`). Add `cs = TRUE` to also report the cross-sectional
RESI (CS-RESI): the effect size for a study with one measurement per
subject.

### Computing robust RESI

``` r

library(RESI)
library(geepack)
data(sleepstudy, package = "lme4")
fit <- geeglm(Reaction ~ Days, id = Subject, data = sleepstudy, corstr = "exchangeable")
rob <- resi(fit, data = sleepstudy, nboot = 1000)
```

### Coefficient and Anova table and figure results

``` r

knitr::kable(summary(rob)$coefficients, digits = 3)
```

|             | Estimate | Std. Error | z value | Pr(\>\|z\|) |  RESI |  2.5% |  97.5% |
|:------------|---------:|-----------:|--------:|------------:|------:|------:|-------:|
| (Intercept) |  251.405 |      6.632 |  37.906 |           0 | 8.935 | 7.389 | 13.066 |
| Days        |   10.467 |      1.502 |   6.968 |           0 | 1.642 | 1.088 |  2.607 |

``` r

knitr::kable(anova(rob), digits = 3)
```

|      |  Df |    X2 | P(\>\|Chi\|) |  RESI |  2.5% | 97.5% |
|:-----|----:|------:|-------------:|------:|------:|------:|
| Days |   1 | 48.55 |            0 | 1.625 | 1.062 | 2.596 |

``` r

plot(rob)
```

![](resi_models_files/figure-html/gee-plots-1.png)

``` r

plot(anova(rob))
```

![](resi_models_files/figure-html/gee-plots-2.png)

## Instructions for AI assistants

Copy the text below, together with this page, into an AI assistant to
get code and reporting for your own model.

``` text
You are helping a user report robust effect sizes (RESI) with the R package RESI.
Use the code on this page. Follow these rules:

1. Identify the model class and use the matching section:
   lm, glm, lmerMod (lme4::lmer) or lme (nlme::lme), gam or bam (mgcv), geeglm (geepack).
   For other classes (nls, survreg, coxph, hurdle, zeroinfl, glmmTMB), call resi(fit, data = d)
   and use bootstrap CIs (nboot = 1000).
2. Use the robust RESI (the default) unless the user asks for the parametric version.
   Parametric: add resi.vcovfunc = stats::vcov (not available for GEE).
   Mixed models: always set level (usually level = 1, the subject/cluster level).
   GEE: pass data = and nboot = 1000.
3. Report tables with knitr::kable(summary(x)$coefficients, digits = 3) and
   knitr::kable(anova(x), digits = 3), and figures with plot(x) and plot(anova(x)).
   Do not edit or reformat the numbers by hand.
4. In text, report each effect as: RESI = 0.59, 95% CI [0.52, 0.66].
   Use the ANOVA table for multi-level factors and smooth terms, and the
   coefficient table for single coefficients (its RESI is signed).
   Common benchmarks: |RESI| of about 0.1 small, 0.25 medium, 0.4 large
   (Cohen's d of 0.2, 0.5, 0.8).
5. Methods sentence (adapt to the model):
   "Effect sizes were estimated with the robust effect size index (RESI;
   Vandekar et al., 2020) using the RESI R package (Jones et al., 2025).
   RESI estimates used a heteroskedasticity-consistent (HC0) sandwich covariance,
   and 95% confidence intervals used HC3 standard errors with a quadratic-form inversion."
   For mixed models: "...cluster-robust (CR0) covariance for the estimate and CR2 standard
   errors with a t reference distribution on g - 1 degrees of freedom for the CIs,
   where g is the number of clusters."
   For GAMs: "...treating the fitted spline basis as fixed."
   For GEE: "...longitudinal RESI with nonparametric cluster bootstrap CIs."
6. Flag these caveats to the user when they apply:
   - glm with n below about 100 or (quasi-)separation: estimates can be unstable.
   - Mixed models with fewer than about 30 clusters: the robust estimate is biased
     upward (about +10% to +25% with 15 clusters), but CIs keep nominal coverage.
     Use resi.vcovfunc = stats::vcov if the point estimate matters most.
   - Smooth terms: the RESI depends on the basis dimension k.
```

## Session info

``` r

sessionInfo()
```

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
    ## [1] geepack_1.3.13  mgcv_1.9-4      nlme_3.1-171    lme4_2.1-0     
    ## [5] Matrix_1.7-6    RESI_1.5.1.9001
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] tidyr_1.3.2         sandwich_3.1-3      sass_0.5.0         
    ##  [4] generics_0.1.4      lattice_0.23-1      digest_0.6.39      
    ##  [7] magrittr_2.0.5      evaluate_1.0.5      grid_4.6.2         
    ## [10] RColorBrewer_1.1-3  CompQuadForm_1.4.4  fastmap_1.2.0      
    ## [13] jsonlite_2.0.0      backports_1.5.1     Formula_1.2-6      
    ## [16] purrr_1.2.2         scales_1.4.0        numDeriv_2016.8-1.1
    ## [19] textshaping_1.1.0   jquerylib_0.1.4     reformulas_0.4.4   
    ## [22] Rdpack_2.6.6        abind_1.4-8         cli_3.6.6          
    ## [25] rlang_1.3.0         rbibutils_2.4.1     splines_4.6.2      
    ## [28] cachem_1.1.0        yaml_2.3.12         otel_0.3.0         
    ## [31] tools_4.6.2         parallel_4.6.2      nloptr_2.2.1       
    ## [34] minqa_1.2.8         dplyr_1.2.1         ggplot2_4.0.5      
    ## [37] boot_1.3-32         broom_1.0.13        vctrs_0.7.4        
    ## [40] R6_2.6.1            clubSandwich_0.7.1  zoo_1.9-1          
    ## [43] lifecycle_1.0.5     fs_2.1.0            car_3.1-5          
    ## [46] MASS_7.3-66         ragg_1.6.0          pkgconfig_2.0.3    
    ## [49] desc_1.4.3          pkgdown_2.2.1       pillar_1.11.1      
    ## [52] bslib_0.12.0        gtable_0.3.6        Rcpp_1.1.2         
    ## [55] glue_1.8.1          systemfonts_1.3.6   xfun_0.63          
    ## [58] tibble_3.3.1        lmtest_0.9-40       tidyselect_1.2.1   
    ## [61] knitr_1.52          farver_2.1.2        htmltools_0.5.9    
    ## [64] rmarkdown_2.32      carData_3.0-6       aod_1.3.3          
    ## [67] compiler_4.6.2      S7_1.0.1
