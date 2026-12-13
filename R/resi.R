#' Robust Effect Size Index (RESI) point and interval estimation for models
#'
#' This function will estimate the robust effect size (RESI) from Vandekar, Tao, & Blume (2020) and its confidence interval in various ways for a fitted model object. The overall RESI is estimated via a Wald test. RESI is (optionally) estimated for each factor in coefficients-style table. RESI is (optionally) estimated for each variable/interaction in an Anova-style table for models with existing Anova methods. CIs can be calculated using either non-parametric or Bayesian bootstrapping.
#' @param model.full \code{lm, glm, nls, survreg, coxph, hurdle, zeroinfl, gee, geeglm} or \code{lme} model object.
#' @param model.reduced Fitted model object of same type as model.full. By default `NULL`; the same model as the full model but only having intercept.
#' @param data Data.frame or object coercible to data.frame of model.full data (required for some model types).
#' @param vcovfunc Covariance estimator for the reported tests (standard errors, test statistics, p-values). By default, \link[sandwich]{vcovHC} (HC3). See the Covariance estimators section.
#' @param coefficients Logical, whether to produce a coefficients (summary) table with the RESI columns added. By default = `TRUE`.
#' @param anova Logical, whether to produce an Anova table with the RESI columns added. By default = `TRUE`.
#' @param overall Logical, whether to produce an overall Wald test comparing full to reduced model with RESI columns added. By default = `TRUE`.
#' @param ci.method Character, the method used to compute confidence intervals.
#'   One of `"boot"` (bootstrap), `"qf"` (quadratic-form inversion, default for lm and glm),
#'   `"normal"` (normal approximation), or `"cf"` (Cornish-Fisher inversion).
#'   See `resi_pe_asymptotic` for details on the asymptotic methods.
#' @param nboot Numeric, the number of bootstrap replicates. Used only when
#'   `ci.method = "boot"`. By default, 1000.
#' @param boot.method String, which type of bootstrap to use: `nonparam` = non-parametric bootstrap (default); `bayes` = Bayesian bootstrap.
#' @param alpha Numeric, significance level of the constructed CIs. By default, 0.05.
#' @param store.boot Logical, whether to store all the bootstrapped estimates. By default, `FALSE`.
#' @param Anova.args List, additional arguments to be passed to \link[car]{Anova} function.
#' @param vcov.args List, additional arguments to be passed to vcovfunc.
#' @param resi.vcovfunc Covariance estimator defining the RESI point estimate. By default (`NULL`), the unadjusted version of `vcovfunc`: HC0 for \link[sandwich]{vcovHC}, CR0 for \link[clubSandwich]{vcovCR}, otherwise `vcovfunc` itself. See the Covariance estimators section.
#' @param resi.vcov.args List, additional arguments to be passed to the RESI covariance estimator. By default (`NULL`), derived from `vcov.args` as described for `resi.vcovfunc`; if supplied, it replaces them (e.g. `list(type = "HC3")` reproduces the RESI estimates of earlier package versions).
#' @param ci.vcov.type Character, small-sample adjustment of the residuals (lm, glm: HC type, default `"HC3"`, see \code{\link{resi_pe_asymptotic}}) or cluster scores (`lmerMod`, `lme`: `"CR2"` (default) or `"CR0"`) used to estimate the variance of the RESI estimate for asymptotic confidence intervals.
#' @param unbiased Logical, whether to use the unbiased or alternative T/Z statistic to RESI conversion. By default, `TRUE`. See details.
#' @param parallel See documentation for \link[boot]{boot}.
#' @param ncpus See documentation for \link[boot]{boot}.
#' @param long Logical, whether the data is longitudinal/clustered. By default, `FALSE`.
#' @param clvar Character, the name of the cluster/id variable if data is clustered. By default, `NULL`.
#' @param cs Logical; for GEE models (`geeglm`, `glmgee`, `gee`), also report the cross-sectional RESI (`CS-RESI`) and its bootstrap CI (`CS` columns). By default, `FALSE`. See the Clustered data section.
#' @param ... Ignored.
#' @importFrom aod wald.test
#' @importFrom boot boot
#' @importFrom car Anova
#' @importFrom lmtest waldtest
#' @importFrom sandwich vcovHC
#' @importFrom stats anova as.formula coef complete.cases formula glm hatvalues lm nobs pchisq pf predict quantile rbinom residuals rnorm runif update vcov
#' @importFrom utils capture.output
#' @export
#' @section Covariance estimators:
#' The covariance plays three roles, each with its own argument:
#' \tabular{lll}{
#'   \strong{Role} \tab \strong{Argument} \tab \strong{Default: lm, glm; lmerMod, lme} \cr
#'   Tests: standard errors, test statistics, p-values \tab `vcovfunc`, `vcov.args` \tab HC3; CR3 (\link[clubSandwich]{vcovCR}) \cr
#'   RESI point estimate \tab `resi.vcovfunc`, `resi.vcov.args` \tab unadjusted `vcovfunc`: HC0; CR0 \cr
#'   Variance of the RESI estimate (asymptotic CIs) \tab `ci.vcov.type` \tab `"HC3"`; `"CR2"` \cr
#' }
#' HC3 (CR2/CR3 for clustered fits) is preferred for uncertainty (tests and
#' CIs) because it corrects the finite-sample downward bias of the sandwich at
#' high-leverage points or clusters. The RESI, however, is a parameter defined
#' by the population (unadjusted) sandwich; the small-sample inflation makes
#' the point estimate biased low, so the RESI uses HC0 (CR0). The CI is
#' centered at this estimate. As a result, the RESI column is not a transformation of
#' the reported test statistic when the two covariances differ. With
#' `vcovfunc = stats::vcov`, the RESI is model-based as well. Bootstrap CIs
#' resample the RESI point estimate. For glm in small samples (about n <= 100)
#' with quasi-separation, the HC0 point estimate can be very large and
#' unstable; check the fit, or use `resi.vcov.args = list(type = "HC3")`.
#' For mixed models with few clusters (about 15), the CR0 RESI estimate is
#' biased upward (about +25% in our simulations; under 3% with 100 clusters),
#' while its CIs keep nominal coverage. If the point estimate matters most, use
#' `resi.vcovfunc = stats::vcov` (model-based) or `resi.vcov.args = list(type = "CR2")`
#' (about half the bias, but CIs undercover slightly).
#' @section Clustered data:
#' For clustered data, the RESI is scaled by the number of independent units.
#' For GEE models (\link[geepack]{geeglm}, \link[glmtoolbox]{glmgee}, \code{gee::gee}), the
#' `RESI` column is scaled by the number of clusters (the `id` variable). It is the
#' effect size per cluster and equals the mixed-model RESI at `level = 1` when
#' the clusters are the same. For mixed models (`lmerMod`, `lme`), each term is
#' scaled by a term-specific count: terms that are constant within the outermost
#' cluster use the number of clusters, and other terms use the number of units at
#' `level`.
#'
#' Earlier versions reported a longitudinal (L-RESI) and a cross-sectional
#' (CS-RESI) effect size for GEE and mixed models. These were replaced by this
#' level-based scaling. The `RESI` column for GEE is the former L-RESI. The
#' CS-RESI targets a different quantity: the effect size in a hypothetical study
#' with one random measurement per cluster. It is not a choice of `level`. It is
#' available for GEE models with `cs = TRUE`.
#' @details The RESI, denoted as S, is applicable across many model types. It is a unitless
#' index and can be easily be compared across models. The RESI can also be
#' converted to Cohen's \emph{d} (\code{\link{S2d}}) under  model homoskedasticity.
#'
#' This function computes the RESI point estimates and bootstrapped confidence
#' intervals based on Chi-square, F, T, or Z statistics. The robust (sandwich)
#' variance is used by default, allowing for consistency under
#' model-misspecification. The RESI is related to the non-centrality parameter
#' of the test statistic. The RESI estimate is consistent for all four
#' (Chi-square, F, T, and Z) types of statistics used. The Chi-square and F-based
#' calculations rely on asymptotic theory, so they may be biased in small samples.
#' When possible, the T and Z statistics are used. There are two formulas for both
#' the T and Z statistic conversion. The first (default, unbiased = TRUE)
#' are based on solving the expected value of the T or Z statistic for the RESI.
#' The alternative is based on squaring the T or Z statistic and using the
#' F or Chi-square statistic conversion. Both of these methods are consistent, but
#' the alternative exhibits a notable amount of finite sample bias. The alternative
#' may be appealing because its absolute value will be equal to the RESI based on
#' the F or Chi-square statistic. The RESI based on the Chi-Square and F statistics
#' is always greater than or equal to 0. The type of statistic
#' used is listed with the output. See \code{\link{f2S}}, \code{\link{chisq2S}},
#' \code{\link{t2S}}, and \code{\link{z2S}} for more details on the formulas.
#'
#' For most \code{lm} and \code{nls} model types, there is a Bayesian bootstrap
#' option available as an alternative to the default, standard non-parametric
#' bootstrap. The interpretation of a Bayesian bootstrapped interval is similar to
#' that of a credible interval.
#'
#' Certain model types require the data used for the model be entered as an argument.
#' These are: \code{nls, survreg,} and \code{coxph}. Additionally, if a model
#' includes certain functions (splines, factor, I), the data needs to be provided.
#'
#' If running into convergence issues with nls models, it is advised to refit the
#' nls model with starting values equal to the estimates provided by the model
#' and then try rerunning \code{resi}.
#'
#' @return Returns a list that includes function arguments, RESI point estimates,
#' and confidence intervals in coefficients/anova-style tables
#' @family RESI functions
#' @seealso \code{\link{resi_pe}}, \link[sandwich]{vcovHC},
#' \code{\link{f2S}}, \code{\link{chisq2S}}, \code{\link{z2S}}, \code{\link{t2S}}
#'
#' @examples
#' ## for timing purposes, a small number of bootstrap replicates is used in the
#' ## examples. Run them with a higher or default `nboot` argument for better performance
#'
#' ## RESI on a linear model
#' # fit linear model
#' mod = lm(charges ~ region * age + bmi + sex, data = RESI::insurance)
#'
#' # run resi on fitted model with desired number of bootstrap replicates
#' # store bootstrap results for calculating different CIs later
#' resi_obj = resi(mod, nboot = 50, store.boot = TRUE)
#' # print output
#' resi_obj
#'
#' # fit a reduced model for comparison
#' mod_red = lm(charges ~ bmi, data = RESI::insurance)
#'
#' # running resi and including the reduced model will provide almost the exact same
#' # output as not including a reduced model. The difference is that the "overall"
#' # portion of the output will compare the full model to the reduced model.
#' # The "summary" and "anova" RESI estimates will be the same. (The bootstrapped
#' # confidence intervals may differ.)
#' resi(model.full = mod, model.reduced = mod_red, nboot = 10)
#'
#' # used stored bootstrap results to get a different alpha-level confidence interval
#' summary(resi_obj, alpha = c(0.01, 0.1))
#' car::Anova(resi_obj, alpha = c(0.01, 0.1))
#'
#' # the result of resi, as well as the summary or Anova of a `resi` object can be plotted
#' # if the resi object was created with the store.boot = `TRUE` option, any alpha
#' # can be specified
#' plot(resi_obj, alpha = 0.01)
#' # if the variable names on the y-axis are too long, you can reduce their size with
#' # the ycex.axis argument (or use regular common solutions like changing the margins)
#' plot(resi_obj, alpha = 0.01, ycex.axis = 0.5)
#'
#' # for some model types and formula structures, data argument is required
#' if(requireNamespace("splines")){
#'   # fit logistic regression model with splines
#'   mod = glm(smoker ~ splines::ns(age, df = 3) + region, data = RESI::insurance,
#'     family = "binomial")
#'
#'   # specify additional arguments to the variance-covariance function via vcov.args
#'   resi_obj = resi(mod, data = RESI::insurance, alpha = 0.01,
#'     vcov.args = list(type = "HC0"), nboot = 25)
#'   summary(resi_obj)
#'   car::Anova(resi_obj)}
#'
#'
#' ## RESI on a survival model with alternate Z2S
#' if(requireNamespace("survival")){
#'   # fit coxph model on example data from survival package
#'   # Note: for survival models, you need to specify robust variance in the model
#'   # creation. resi will ignore the vcovfunc argument for this reason.
#'   mod.coxph =  survival::coxph(survival::Surv(time, status) ~ age + sex + wt.loss,
#'    data=survival::lung, robust = TRUE)
#'
#'   # run resi on the model
#'   # to use the alternative Z to RESI formula (which is equal in absolute value to the
#'   # chi-square to RESI (S) formula), specify unbiased = FALSE.
#'   resi(mod.coxph, data = survival::lung, unbiased = FALSE, nboot = 10)}
#'
#' @references Vandekar S, Tao R, Blume J. A Robust Effect Size Index. \emph{Psychometrika}. 2020 Mar;85(1):232-246. doi: 10.1007/s11336-020-09698-2.
#'
#' Kang, K., Armstrong, K., Avery, S., McHugo, M., Heckers, S., & Vandekar, S. (2021). Accurate confidence interval estimation for non-centrality parameters and effect size indices. \emph{arXiv preprint arXiv:2111.05966}.
#'
#' Jones, M., Kang, K., Vandekar, S. (2025). \emph{Journal of Statistical Software}. RESI: An R Package for Robust Effect Sizes.<doi:10.18637/jss.v112.i03>

resi = function(model.full, ...){
  UseMethod("resi")
}

#' @describeIn resi RESI point and interval estimation for models
#' @export
resi.default = function(model.full, model.reduced = NULL, data, anova = TRUE,
                         coefficients = TRUE, overall = TRUE, nboot = 1000,
                         boot.method = "nonparam", vcovfunc = sandwich::vcovHC,
                         alpha = 0.05, store.boot = FALSE, Anova.args = list(),
                         vcov.args = list(), unbiased = TRUE,
                         parallel = c("no", "multicore", "snow"),
                         ncpus = getOption("boot.ncpus", 1L), long = FALSE,
                         clvar = NULL,
                         ci.method = c("boot", "qf", "cf", "normal"),
                         resi.vcovfunc = NULL, resi.vcov.args = NULL,
                         ci.vcov.type = "HC3",
                         ...){

  ci.method <- match.arg(ci.method)
  resi.spec <- .resi_vcov_spec(vcovfunc, vcov.args, resi.vcovfunc, resi.vcov.args)

  # check for supported model type
  if(!(any(class(model.full) %in%
    sapply(as.character(utils::methods(RESI::resi)), function(x) substr(x, 6, nchar(x)))))){
    warning("Model type not implemented in RESI package, attempting default")
  }
  dots = list(...)

  data_from_model_frame <- missing(data)
  if (data_from_model_frame){
    data = model.full$model
    if (ci.method == "boot") {
      tryCatch(update(model.full, data = data), error = function(e){
        message("Updating model fit failed. Try running with providing data argument")})
    }
  }
  else{
    if (!(is.null(model.full$na.action))){
      data = data[which(!(1:nrow(data)%in% model.full$na.action)),]
    }
    data = as.data.frame(data)
  }

  # For clustered/GEE models, strip rows with NA in any model variable from data
  # before constructing model.reduced or bootstrapping. geeglm may not populate
  # na.action when the model was fitted on already-complete data but the user
  # passes a data frame with NAs. Use only the columns that appear in model.frame()
  # to avoid dropping rows with NAs in unrelated columns.
  if (long) {
    model_vars <- intersect(names(model.frame(model.full)), names(data))
    data <- data[complete.cases(data[, model_vars, drop = FALSE]), , drop = FALSE]
  }

  if (is.null(model.reduced) & overall){
    if(!("skip.red" %in% names(dots))){
      form.reduced = as.formula(paste(format(formula(model.full)[[2]]), "~ 1"))
      if (!(form.reduced == formula(model.full))){
        # How we fit the intercept-only reduced model depends on the data source:
        #
        # (a) data was supplied by the user (raw columns, e.g. 'charges'): use the
        #     expression formula (e.g. log10(charges) ~ 1) so that bootstrap
        #     replicates (which also have raw columns) can update() successfully.
        #
        # (b) data came from model.full$model (the model frame, e.g. column named
        #     'log10(charges)'): use the backtick-quoted pre-computed column name
        #     so that update() finds the response without re-evaluating the
        #     expression on columns that don't exist in the model frame.
        #     This path is only reached for asymptotic CIs (ci.method != "boot"),
        #     since bootstrap with a model-frame data warns and is expected to fail.
        if (data_from_model_frame && !is.null(model.full$model) && !long) {
          resp_name <- colnames(model.full$model)[1]
          form.reduced_fit <- as.formula(paste0("`", resp_name, "` ~ 1"))
          model.reduced = try(update(model.full, formula = form.reduced_fit,
                                      data = data), silent = T)
        } else {
          model.reduced = try(update(model.full, formula = form.reduced,
                                      data = data), silent = T)
        }
        if(inherits(model.reduced, "try-error")){
          warning("Fitting intercept-only model failed. No overall test computed")
          overall = FALSE
        }
    }}}

  # point estimation
  output = list(alpha = alpha, nboot = nboot, boot.method = boot.method)
  output = c(output, resi_pe(model.full = model.full, model.reduced = model.reduced,
                             data = data, anova = anova, coefficients = coefficients,
                             overall = overall, vcovfunc = vcovfunc,
                             Anova.args = Anova.args, vcov.args = vcov.args,
                             unbiased = unbiased, resi.vcovfunc = resi.spec$vcovfunc,
                             resi.vcov.args = resi.spec$vcov.args, ...))

  if (long){
    data = unique(data[, clvar])
  }

  # ---- asymptotic CIs (skip bootstrap) ----
  if (ci.method != "boot") {
    asym_out <- resi_pe_asymptotic(model.full   = model.full,
                                   data         = data,
                                   vcovfunc     = vcovfunc,
                                   coefficients = coefficients,
                                   anova        = anova,
                                   alpha        = alpha,
                                   ci.method    = ci.method,
                                   unbiased     = unbiased,
                                   Anova.args   = Anova.args,
                                   vcov.args    = vcov.args,
                                   resi.vcovfunc  = resi.spec$vcovfunc,
                                   resi.vcov.args = resi.spec$vcov.args,
                                   ci.vcov.type = ci.vcov.type)
    alpha.order <- sort(c(alpha / 2, 1 - alpha / 2))
    ci_cols     <- paste0(alpha.order * 100, "%")
    if (coefficients && !is.null(output$coefficients) && !is.null(asym_out$coefficients)) {
      # Match row names and add CI columns
      rn <- rownames(output$coefficients)
      rn_asym <- rownames(asym_out$coefficients)
      for (col in ci_cols) {
        if (col %in% colnames(asym_out$coefficients)) {
          output$coefficients[rn %in% rn_asym, col] <-
            asym_out$coefficients[rn_asym %in% rn, col]
        }
      }
    }
    if (anova && !is.null(output$anova) && !is.null(asym_out$anova)) {
      rn <- rownames(output$anova)
      rn_asym <- rownames(asym_out$anova)
      for (col in ci_cols) {
        if (col %in% colnames(asym_out$anova)) {
          output$anova[rn %in% rn_asym, col] <-
            asym_out$anova[rn_asym %in% rn, col]
        }
      }
    }
    output$ci.method  <- ci.method
    # Store model and vcov settings so S3 methods can recompute CIs at a
    # different alpha without re-running resi().
    output$model.full <- model.full
    output$vcovfunc   <- vcovfunc
    output$vcov.args  <- vcov.args
    output$resi.vcovfunc  <- resi.spec$vcovfunc
    output$resi.vcov.args <- resi.spec$vcov.args
    output$ci.vcov.type   <- ci.vcov.type
    output$Anova.args <- Anova.args
    output$unbiased   <- unbiased
    class(output) <- "resi"
    return(output)
  }

  # bootstrapping
  suppressMessages(capture.output(boot_out <- boot::boot(data = data, R = nboot, statistic = resi_stat, parallel = parallel,
                  ncpus = ncpus, mod.full = model.full, mod.reduced = model.reduced,
                  anova = anova, coefficients = coefficients, overall = overall,
                  vcovfunc = resi.spec$vcovfunc, vcov.args = resi.spec$vcov.args,
                  Anova.args = Anova.args, unbiased = unbiased,
                  boot.method = boot.method, clvar = clvar, nest = length(output$estimates), ...), file = nullfile()))

  # bootstrapped estimates
  boot.results = boot_out$t
  colnames(boot.results) = names(boot_out$t0)

  if (all(is.na(boot.results))){
    stop("\nBootstrapping failed. Run resi_pe for point estimates")
  }

  alpha.order = sort(c(alpha/2, 1-alpha/2))

  if (!long){
    if (overall & !is.null(output$overall)){
      if(nrow(output$overall) == 1){
        names.overall = colnames(output$overall)
        for (i in 1:length(alpha.order)){
          output$overall = cbind(output$overall, quantile(boot.results[,1],
                                                          probs = alpha.order[i], na.rm = TRUE))
        }
        colnames(output$overall) = c(names.overall, paste(alpha.order*100, "%", sep=""))
      } else{
        output$overall[nrow(output$overall),paste(alpha.order*100, "%", sep="")] =
          quantile(boot.results[,1], probs = alpha.order, na.rm = TRUE)}
    }

    if (coefficients){
      co = boot.results[,(1+!(is.null(output$overall))):((!is.null(output$overall))+nrow(output$coefficients))]
      if (is.null(dim(co))){
        CIs = quantile(co, probs = alpha.order, na.rm = TRUE)
      } else{
        CIs = apply(co, 2,  quantile, probs = alpha.order, na.rm = TRUE)
      }
      CIs = t(CIs)
      output$coefficients[1:nrow(CIs), paste(alpha.order*100, "%", sep="")] = CIs
    }

    if (anova){
      an = boot.results[,(ncol(boot.results)-length(which(rownames(output$anova) != "Residuals"))+1):ncol(boot.results)]
      if (is.null(dim(an))){
        CIs = quantile(an, probs = alpha.order, na.rm = TRUE)
      } else{
        CIs = apply(an, 2,  quantile, probs = alpha.order, na.rm = TRUE)
      }
      CIs = t(CIs)
      output$anova[1:nrow(CIs), paste(alpha.order*100, "%", sep="")] = CIs
    }
  } else {
    # Clustered (GEE) fits: estimates are ordered overall, coefficient RESI,
    # [coefficient CS-RESI], ANOVA RESI, [ANOVA CS-RESI].
    boot_ci <- function(cols) {
      b <- boot.results[, cols, drop = FALSE]
      t(apply(b, 2, quantile, probs = alpha.order, na.rm = TRUE))
    }
    ci_names <- paste(alpha.order*100, "%", sep="")
    # Place each CI next to its estimate: RESI, CI, CS-RESI, CS CI.
    order_cols <- function(tab) {
      lead <- setdiff(colnames(tab), c("RESI", ci_names, "CS-RESI", paste("CS", ci_names)))
      out <- tab[, intersect(c(lead, "RESI", ci_names, "CS-RESI", paste("CS", ci_names)),
                             colnames(tab)), drop = FALSE]
      attr(out, "heading") <- attr(tab, "heading")
      class(out) <- class(tab)
      out
    }
    r = 0
    if (!is.null(output$overall)){
      output$overall[nrow(output$overall), ci_names] = boot_ci(1)
      r = 1
    }
    if (coefficients && !is.null(output$coefficients)){
      p = nrow(output$coefficients)
      output$coefficients[, ci_names] = boot_ci(r + seq_len(p))
      r = r + p
      if ("CS-RESI" %in% colnames(output$coefficients)){
        output$coefficients[, paste("CS", ci_names)] = boot_ci(r + seq_len(p))
        r = r + p
      }
      output$coefficients = order_cols(output$coefficients)
    }
    if (anova && !is.null(output$anova)){
      q = nrow(output$anova)
      output$anova[, ci_names] = boot_ci(r + seq_len(q))
      r = r + q
      if ("CS-RESI" %in% colnames(output$anova)){
        output$anova[, paste("CS", ci_names)] = boot_ci(r + seq_len(q))
      }
      output$anova = order_cols(output$anova)
    }
  }

  if(store.boot){
    #output$boot.results = boot.results
    output$boot.results = boot_out
  }
  if (is.null(output$ci.method)) {
    output$ci.method <- "boot"
  }
  class(output) = "resi"
  return(output)
}

#' @describeIn resi RESI point and interval estimation for models
#' @export
resi.glm = function(model.full, model.reduced = NULL, data, anova = TRUE,
                    coefficients = TRUE, overall = TRUE, nboot = 1000,
                    vcovfunc = sandwich::vcovHC, alpha = 0.05, store.boot = FALSE,
                    Anova.args = list(), vcov.args = list(), unbiased = TRUE,
                    parallel = c("no", "multicore", "snow"), ncpus = getOption("boot.ncpus", 1L),
                    ci.method = "qf", resi.vcovfunc = NULL, resi.vcov.args = NULL,
                    ci.vcov.type = "HC3",
                    ...){  dots = list(...)
  if ("boot.method" %in% names(dots)){    stop("\nOnly nonparametric bootstrap supported for model type")
  }
  resi.default(model.full = model.full, model.reduced = model.reduced, data = data,
               anova = anova, coefficients = coefficients, overall = overall,
               nboot = nboot, vcovfunc = vcovfunc, store.boot = store.boot,
               Anova.args = Anova.args, vcov.args = vcov.args,
               unbiased = unbiased, alpha = alpha, parallel = parallel,
               ncpus = ncpus, ci.method = ci.method, resi.vcovfunc = resi.vcovfunc,
               resi.vcov.args = resi.vcov.args, ci.vcov.type = ci.vcov.type, ...)

}

#' @describeIn resi RESI point and interval estimation for lm models
#' @export
resi.lm = function(model.full, model.reduced = NULL, data, anova = TRUE,
                    coefficients = TRUE, overall = TRUE, nboot = 1000,
                    boot.method = "nonparam", vcovfunc = sandwich::vcovHC,
                    alpha = 0.05, store.boot = FALSE, Anova.args = list(),
                    vcov.args = list(), unbiased = TRUE,
                    parallel = c("no", "multicore", "snow"),
                    ncpus = getOption("boot.ncpus", 1L),
                    ci.method = "qf", resi.vcovfunc = NULL, resi.vcov.args = NULL,
                    ci.vcov.type = "HC3",
                    ...){  
  boot.method = match.arg(tolower(boot.method), choices = c("nonparam", "bayes"))

  resi.default(model.full = model.full, model.reduced = model.reduced, data = data,
               anova = anova, coefficients = coefficients, overall = overall,
               nboot = nboot, vcovfunc = vcovfunc, store.boot = store.boot,
               Anova.args = Anova.args, vcov.args = vcov.args, unbiased = unbiased,
               alpha = alpha, parallel = parallel, ncpus = ncpus,
               boot.method = boot.method, ci.method = ci.method,
               resi.vcovfunc = resi.vcovfunc, resi.vcov.args = resi.vcov.args,
               ci.vcov.type = ci.vcov.type, ...)

}

#' @describeIn resi RESI point and interval estimation for lmrob models (robustbase)
#' @export
resi.lmrob = function(model.full, model.reduced = NULL, data, anova = TRUE,
                      coefficients = TRUE, overall = TRUE, nboot = 1000,
                      boot.method = "nonparam", vcovfunc = stats::vcov,
                      alpha = 0.05, store.boot = FALSE, Anova.args = list(),
                      vcov.args = list(), unbiased = TRUE,
                      parallel = c("no", "multicore", "snow"),
                      ncpus = getOption("boot.ncpus", 1L),
                      ci.method = "boot", ...) {
  # lmrob has a built-in robust sandwich variance; stats::vcov is the natural
  # default. sandwich::vcovHC also works but is redundant and can be unstable
  # on bootstrap samples with near-degenerate design matrices.
  boot.method = match.arg(tolower(boot.method), choices = c("nonparam", "bayes"))
  resi.default(model.full = model.full, model.reduced = model.reduced, data = data,
               anova = anova, coefficients = coefficients, overall = overall,
               nboot = nboot, vcovfunc = vcovfunc, store.boot = store.boot,
               Anova.args = Anova.args, vcov.args = vcov.args, unbiased = unbiased,
               alpha = alpha, parallel = parallel, ncpus = ncpus,
               boot.method = boot.method, ci.method = ci.method, ...)
}

#' @describeIn resi RESI point and interval estimation for glmrob models (robustbase)
#' @export
resi.glmrob = function(model.full, model.reduced = NULL, data, anova = TRUE,
                       coefficients = TRUE, overall = TRUE, nboot = 1000,
                       vcovfunc = stats::vcov, alpha = 0.05, store.boot = FALSE,
                       Anova.args = list(), vcov.args = list(), unbiased = TRUE,
                       parallel = c("no", "multicore", "snow"),
                       ncpus = getOption("boot.ncpus", 1L),
                       ci.method = "boot", ...) {
  dots = list(...)
  if ("boot.method" %in% names(dots)){
    stop("\nOnly nonparametric bootstrap supported for model type")
  }
  if (identical(vcovfunc, sandwich::vcovHC)) {
    vcovfunc <- stats::vcov
    warning("sandwich::vcovHC is not supported for glmrob objects. ",
            "Using the model's built-in robust variance (stats::vcov) instead.")
  }
  resi.default(model.full = model.full, model.reduced = model.reduced, data = data,
               anova = anova, coefficients = coefficients, overall = overall,
               nboot = nboot, vcovfunc = vcovfunc, store.boot = store.boot,
               Anova.args = Anova.args, vcov.args = vcov.args,
               unbiased = unbiased, alpha = alpha, parallel = parallel,
               ncpus = ncpus, ci.method = ci.method, ...)
}

#' @describeIn resi RESI point and interval estimation for nls models
#' @export
resi.nls = function(model.full, model.reduced = NULL, data, coefficients = TRUE,
                     overall = TRUE, nboot = 1000, boot.method = "nonparam",
                     anova = FALSE, vcovfunc = r_nlshc, alpha = 0.05,
                     store.boot = FALSE, vcov.args = list(), unbiased = TRUE,
                     parallel = c("no", "multicore", "snow"), ncpus = getOption("boot.ncpus", 1L),
                     ...){

  boot.method = match.arg(tolower(boot.method), choices = c("nonparam", "bayes"))

  if (missing(data)){
    stop("\nData argument is required for nls model")
  }
  if (identical(vcovfunc, sandwich::vcovHC)){
    vcovfunc = r_nlshc
    warning("Sandwich vcov function not applicable for nls model type, vcovfunc set to regtools::nlshc")
  }

  output = resi.default(model.full = model.full, model.reduced = model.reduced,
                        data = data, anova = FALSE, coefficients = coefficients,
                        overall = overall, nboot = nboot, vcovfunc = vcovfunc,
                        store.boot = TRUE, unbiased = unbiased, alpha = alpha,
                        vcov.args = vcov.args, parallel = parallel,
                        ncpus = ncpus, boot.method = boot.method, skip.red = TRUE, ...)


  # number of bootstrap replicates with failed updating
  output$nfail = length(which(is.na(output$boot.results$t[,1])))

  if (!store.boot){
    output = output[names(output) != "boot.results"]
  }
  class(output) = "resi"
  return(output)
}

#' @describeIn resi RESI point and interval estimation for survreg models
#' @export
resi.survreg = function(model.full, model.reduced = NULL, data, anova = TRUE,
                         coefficients = TRUE, overall = TRUE, nboot = 1000,
                         vcovfunc = vcov, alpha = 0.05, store.boot = FALSE,
                         Anova.args = list(), unbiased = TRUE,
                         parallel = c("no", "multicore", "snow"),
                         ncpus = getOption("boot.ncpus", 1L),...){
  dots = list(...)
  if (missing(data)){
    stop("\nData argument is required for model type")
  }
  if (!identical(vcovfunc, vcov)){
    warning("vcovfunc argument ignored for survreg objects")
  }
  if ("vcov.args" %in% names(dots)){
    warning("vcov.args ignored for model type")
  }
  if ("boot.method" %in% names(dots)){
    stop("\nOnly nonparametric bootstrap supported for model type")
  }

  resi.default(model.full = model.full, model.reduced = model.reduced, data = data,
               anova = anova, coefficients = coefficients, overall = overall,
               nboot = nboot, vcovfunc = vcov, store.boot = store.boot,
               Anova.args = Anova.args, unbiased = unbiased, alpha = alpha,
               boot.method = "nonparam", parallel = parallel, ncpus = ncpus, ...)
}

#' @describeIn resi RESI point and interval estimation for coxph models
#' @export
resi.coxph = function(model.full, model.reduced = NULL, data, anova = TRUE,
                       coefficients = TRUE, overall = TRUE, nboot = 1000,
                       vcovfunc = vcov, alpha = 0.05, store.boot = FALSE,
                       Anova.args = list(), unbiased = TRUE,
                       parallel = c("no", "multicore", "snow"),
                       ncpus = getOption("boot.ncpus", 1L),...){
  dots = list(...)
  if (missing(data)){
    stop("\nData argument is required for model type")
  }
  if (!identical(vcovfunc, vcov)){
    warning("vcovfunc argument ignored for coxph objects")
  }
  if ("vcov.args" %in% names(dots)){
    warning("vcov.args ignored for model type")
  }
  if ("boot.method" %in% names(dots)){
    stop("\nOnly nonparametric bootstrap supported for model type")
  }
  if (!is.null(model.reduced)){
    warning("Reduced model argument ignored for coxph model")
  }
  resi.default(model.full = model.full, model.reduced = NULL, data = data,
               anova = anova, coefficients = coefficients, overall = overall,
               nboot = nboot, vcovfunc = vcov, store.boot = store.boot,
               Anova.args = Anova.args, unbiased = unbiased, alpha = alpha,
               boot.method = "nonparam", parallel = parallel, ncpus = ncpus,
               skip.red = TRUE, ...)
}


#' @describeIn resi RESI point and interval estimation for hurdle models
#' @export
resi.hurdle = function(model.full, model.reduced = NULL, data, coefficients = TRUE,
                        overall = TRUE, nboot = 1000, vcovfunc = sandwich::sandwich,
                        anova = FALSE, alpha = 0.05, store.boot = FALSE,
                        vcov.args = list(), unbiased = TRUE,
                        parallel = c("no", "multicore", "snow"),
                        ncpus = getOption("boot.ncpus", 1L), ...){

  dots = list(...)
  if ("boot.method" %in% names(dots)){
    stop("\nOnly nonparametric bootstrap supported for model type")
  }

  resi.default(model.full = model.full, model.reduced = model.reduced, data = data,
               coefficients = coefficients, overall = overall, nboot = nboot,
               anova = FALSE, vcovfunc = vcovfunc, store.boot = store.boot,
               vcov.args = vcov.args, unbiased = unbiased, alpha = alpha,
               boot.method = "nonparam", parallel = parallel, ncpus = ncpus, ...)

}

#' @describeIn resi RESI point and interval estimation for zeroinfl models
#' @export
resi.zeroinfl = resi.hurdle

#' @describeIn resi RESI point and interval estimation for GEE models
#' @export
resi.geeglm = function(model.full, model.reduced = NULL, data, anova = TRUE,
                        coefficients = TRUE, overall = TRUE, nboot = 1000,
                        alpha = 0.05, store.boot = FALSE,
                        unbiased = TRUE, parallel = c("no", "multicore", "snow"),
                        ncpus = getOption("boot.ncpus", 1L), cs = FALSE, ...){
  dots = list(...)
  if ("boot.method" %in% names(dots)){
    stop("\nOnly nonparametric bootstrap supported for model type")
  }

  if (missing(data)){
    data = model.full$data
    tryCatch(update(model.full, data = data), error = function(e){
      message("Updating model fit failed. Try rerunning with providing data argument")})
  }
  else{
    data = as.data.frame(data)
  }

  # Strip rows with NA in any model variable so that mod.dat passed to the
  # bootstrap contains only the complete cases used in model fitting.
  # This prevents cluster-size mismatches when geeglm is re-fitted in each
  # bootstrap replicate.
  model_vars_gee <- intersect(names(model.frame(model.full)), names(data))
  data <- data[complete.cases(data[, model_vars_gee, drop = FALSE]), , drop = FALSE]

  # id variable name
  id_var = as.character(model.full$call$id)

  # bootstrapping
  output = resi.default(model.full = model.full, model.reduced = model.reduced,
                        data = data, anova = anova, coefficients = coefficients,
                        overall = overall, nboot = nboot,
                        store.boot = TRUE,
                        unbiased = unbiased, alpha = alpha,
                        parallel = parallel, ncpus = ncpus, boot.method = "nonparam",
                        cluster = TRUE, clvar = id_var, mod.dat = data, long = TRUE,
                        cs = cs, ...)

  # number of bootstrap replicates with failed updating
  output$nfail = length(which(is.na(output$boot.results$t[,1])))


  if (!store.boot){
    output = output[names(output) != "boot.results"]
  }

  class(output) = "resi"

  return(output)
}

#' @describeIn resi RESI point and interval estimation for GEE models in glmtoolbox
#' @export
resi.glmgee = function(model.full, model.reduced = NULL, data, anova = FALSE,
                                     coefficients = TRUE, overall = TRUE, nboot = 1000,
                                     alpha = 0.05, store.boot = FALSE,
                                     unbiased = TRUE, parallel = c("no", "multicore", "snow"),
                                     ncpus = getOption("boot.ncpus", 1L), cs = FALSE, ...){
  # Capture the call to my_function
  call <- match.call()

  # Get the argument names and their default values
  formal_args <- formals(resi.glmgee)

  # Create a list of all arguments including defaults
  args_list <- as.list(formal_args)
  # remove ellipses
  args_list = args_list[-length(args_list)]

  # Update the list with the user's inputs from the call (if provided)
  for (name in names(call)[-1]) {  # Exclude the function name
    args_list[[name]] <- call[[name]]
  }
  do.call(resi.geeglm, args_list)
}

 #' @describeIn resi RESI point and interval estimation for GEE models
#' @export
resi.gee = function(model.full, data, nboot = 1000, alpha = 0.05,
                     store.boot = FALSE, unbiased = TRUE,
                     parallel = c("no", "multicore", "snow"),
                     ncpus = getOption("boot.ncpus", 1L), cs = FALSE, ...){
  dots = list(...)
  if ("boot.method" %in% names(dots)){
    stop("\nOnly nonparametric bootstrap supported for model type")
  }
  if (missing(data)){
    stop("\nData argument is required for GEE models from gee package")
  }
  else{
    data = as.data.frame(data)
  }

  id_var = as.character(model.full$call$id)

  # bootstrapping
  output = resi.default(model.full = model.full, model.reduced = NULL, data = data,
                        coefficients = TRUE, nboot = nboot,
                        store.boot = TRUE, anova = FALSE,
                        unbiased = unbiased, alpha = alpha, parallel = parallel,
                        ncpus = ncpus, boot.method = "nonparam", cluster = TRUE,
                        clvar = id_var, mod.dat = data, skip.red = TRUE, long = TRUE,
                        overall = FALSE, cs = cs, ...)

  # number of bootstrap replicates with failed updating
  output$nfail = length(which(is.na(output$boot.results$t[,1])))

  if (!store.boot){
    output = output[names(output) != "boot.results"]
  }

  class(output) = "resi"

  return(output)
}

#' @describeIn resi RESI point and asymptotic interval estimation for LME
#'   (nlme) models whose random effects are nested in an outermost cluster;
#'   identical method and arguments to the `lmerMod` method. Supported fits
#'   have independent homoscedastic within-group errors (no `weights` or
#'   `correlation`) and pdSymm/pdLogChol/pdDiag/pdIdent random-effect
#'   covariances; other fits return point estimates only, with a warning.
#' @importFrom nlme getGroups
#' @export
resi.lme = function(model.full, alpha = 0.05, nboot = 1000, anova = TRUE,
                     vcovfunc = clubSandwich::vcovCR, vcov.args = list(),
                     ci.method = c("qf", "normal", "cf", "none"),
                     ci.design = TRUE, ci.vcov.type = c("CR2", "CR0"), ...){
  ci.method <- match.arg(ci.method)
  why <- .mixedCiLmeUnsupported(model.full)
  if (ci.method != "none" && !is.null(why)) {
    warning("\nConfidence intervals not available for this lme fit (", why,
            "); returning point estimates only")
    output = list(alpha = alpha, nboot = 0)
    output = c(output, resi_pe(model.full = model.full, vcovfunc = vcovfunc, vcov.args = vcov.args,
                               anova = anova, ...))
    output$boot.method = "nonparam"
    class(output) = "resi"
    return(output)
  }
  .resiMixedWithCi(model.full, "lme", alpha, anova, vcovfunc, vcov.args,
                   ci.method, ci.design, match.arg(ci.vcov.type), ...)
}

#' @describeIn resi RESI point and asymptotic interval estimation for lmerMod
#'   models whose random effects are nested in an outermost cluster. CIs use
#'   cluster-level influence functions (`ci.method` one of `"qf"` (default), `"normal"`,
#'   `"cf"`; coefficients get the signed normal CI for `"qf"`). Use
#'   `vcovfunc = stats::vcov` for model-based or `clubSandwich::vcovCR`
#'   (default) for cluster-robust intervals. Cluster-robust RESI estimates use
#'   CR0 and their CIs use CR2-adjusted cluster scores (`ci.vcov.type`) with
#'   t / F references with g - 1 denominator degrees of freedom (g = number of
#'   clusters); see the Covariance estimators section.
#'   `ci.design = TRUE` (default) treats the cluster covariate profiles as
#'   sampled; `FALSE` gives intervals conditional on the observed design.
#'   `ci.method = "none"` returns point estimates only. ANOVA CIs are for the
#'   joint Wald test of each term's columns (Type II without interactions).
#' @param ci.design Logical; for `lmerMod` and `lme` CIs, include the
#'   variability of the cluster-level design.
#' @export
resi.lmerMod = function(model.full, alpha = 0.05, nboot = 1000, anova = TRUE,
                         vcovfunc = clubSandwich::vcovCR, vcov.args = list(),
                         ci.method = c("qf", "normal", "cf", "none"),
                         ci.design = TRUE, ci.vcov.type = c("CR2", "CR0"), ...){
  ci.method <- match.arg(ci.method)
  .resiMixedWithCi(model.full, "lmerMod", alpha, anova, vcovfunc, vcov.args,
                   ci.method, ci.design, match.arg(ci.vcov.type), ...)
}

.resiMixedWithCi <- function(model.full, engine, alpha, anova, vcovfunc, vcov.args,
                             ci.method, ci.design, ci.vcov.type = "CR2",
                             resi.vcovfunc = NULL, resi.vcov.args = NULL, ...) {
  dots <- list(...)
  # vcovfunc: tests; spec: RESI point estimate (CI linearization point);
  # ci.vcov.type: cluster scores in the CI variance.
  spec <- .resi_vcov_spec(vcovfunc, vcov.args, resi.vcovfunc, resi.vcov.args)
  robust <- !identical(spec$vcovfunc, stats::vcov)
  if (ci.method != "none" && robust) {
    design <- .resiMixedModelDesign(model.full, engine)
    Vhat <- .resiMixedVcov(model.full, spec$vcovfunc, spec$vcov.args,
                           .resiMixedCluster(dots$cluster, design, model.full, engine))(model.full)
    resi.vcovfunc <- function(object, ...) Vhat
    resi.vcov.args <- list()
  }
  output = list(alpha = alpha, nboot = 0)
  output = c(output, resi_pe(model.full, vcovfunc = vcovfunc, vcov.args = vcov.args, anova = anova,
                             resi.vcovfunc = resi.vcovfunc, resi.vcov.args = resi.vcov.args, ...)) # RESI point estimates
  output$boot.method = "nonparam"
  if (ci.method != "none") {
    if (!robust) Vhat <- as.matrix(stats::vcov(model.full))
    ci_cluster <- dots$cluster
    if (!is.null(ci_cluster) && !(is.character(ci_cluster) && length(ci_cluster) == 1L)) ci_cluster <- NULL
    cis <- .resi_ci_mixed(model.full, Vhat, robust,
                          n_coef = setNames(output$coefficients$n, rownames(output$coefficients)),
                          n_anova = if (anova) setNames(output$anova$n, rownames(output$anova)),
                          ci.method = ci.method, alpha = alpha, design = ci.design,
                          cluster = ci_cluster, ci.vcov.type = ci.vcov.type,
                          n_level_coef = setNames(output$coefficients$`n level`, rownames(output$coefficients)),
                          n_level_anova = if (anova) setNames(output$anova$`n level`, rownames(output$anova)))[[ci.method]]
    ci_cols <- paste0(sort(c(alpha / 2, 1 - alpha / 2)) * 100, "%")
    pos <- match("RESI", names(output$coefficients))
    output$coefficients <- cbind(output$coefficients[seq_len(pos)],
                                 setNames(as.data.frame(cis$coefficients), ci_cols),
                                 output$coefficients[-seq_len(pos)])
    if (anova) {
      anova_class <- class(output$anova)
      anova_heading <- attr(output$anova, "heading")
      pos <- match("RESI", names(output$anova))
      anova_df <- as.data.frame(output$anova)
      output$anova <- cbind(anova_df[seq_len(pos)],
                            setNames(as.data.frame(cis$anova), ci_cols),
                            anova_df[-seq_len(pos)])
      class(output$anova) <- anova_class
      attr(output$anova, "heading") <- anova_heading
    }
    output$ci.method <- ci.method
  } else {
    warning("\nci.method = 'none': returning point estimates only")
  }
  class(output) = "resi"
  return(output)
}


#' @describeIn resi RESI point and interval estimation for glmmTMB models - Gaussian only
#' @export
resi.glmmTMB = function(model.full, alpha = 0.05, nboot = 1000, anova = TRUE,
                        vcovfunc = clubSandwich::vcovCR, vcov.args = list(), ...){
  warning("\nConfidence Interval procedure not developed for glmmTMB, returning point estimates only")
  output = list(alpha = alpha, nboot = 0)
  output = c(output, resi_pe(model.full, vcovfunc = vcovfunc, vcov.args = vcov.args, anova = anova, ...)) # RESI point estimates
  output$boot.method = "nonparam"
  class(output) = "resi"
  return(output)
}

