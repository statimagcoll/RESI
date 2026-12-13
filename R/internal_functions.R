# Internal functions

#' Transformation from Wald test statistics to squared RESI
#' @param chisq The chi-square statistic for the parameter(s) of interest.
#' @param df Number of degrees of freedom of the chi-square statistic.
#' @param n Number of independent samples.
#' @return Returns a scalar or vector argument of the squared robust effect size index estimate.
#' @noRd
chisq2Ssq = function(chisq, df, n){
  S = (chisq - df)/n
}

#' Statistic for bootstrapping RESI estimates with boot package
#'
#' @param dat data.frame; original dataset
#' @param inds bootstrapped indices
#' @param mod.full full model passed to resi
#' @param mod.reduced reduced model passed to resi
#' @param boot.method non-parametric (default) or Bayesian bootstrap
#' @return Returns a vector of RESI estimates for a single bootstrap replicate
#' @noRd
resi_stat = function(dat, inds, mod.full, mod.reduced, boot.method = "nonparam",
                     cluster = FALSE, clvar = NULL, mod.dat = NULL, overall = TRUE,
                     nest = NULL, ...){
  # nonparametric bootstrap
  if (boot.method == "nonparam"){
    if(!cluster){
      boot.data = as.data.frame(dat[inds,])
      colnames(boot.data) = colnames(dat)
      mod.full = try(update(mod.full, data = boot.data), silent = T)
      if (!(is.null(mod.reduced)) & overall){
        mod.reduced = try(update(mod.reduced, data = boot.data), silent = T)}

    }
     else{
      # for clustered data, dat is unique ids and inds is which of the ids
      boot.data = mod.dat[unlist(lapply(dat[inds], function(x) which(x == mod.dat[, clvar]))), ]
      bootid = rep(1:length(unique(unlist(mod.dat[, clvar]))),
                    unlist(lapply(dat[inds], function(x) length(which(x==mod.dat[,clvar])))))
      boot.data$bootid = bootid

      mod.full = try(update(mod.full, data = boot.data, id = bootid), silent = T)
      if (!(is.null(mod.reduced)) & overall){
        mod.reduced = try(update(mod.reduced, data = boot.data, id = bootid), silent = T)}
    }}

  else{
    # Bayesian bootstrap
    n = nrow(dat)
    repeat{
      # Generate the random numbers from unif(0, 1)
      u = runif(n-1)
      u.sort = sort(u)
      g = c(u.sort, 1) - c(0, u.sort)
      if (sum(g == 0) == 0) break
    } # end `repeat`
    boot.data = cbind(dat, g)
    mod.full = try(update(mod.full, data = boot.data, weights = g), silent = T)
    if (!(is.null(mod.reduced)) & overall){
      mod.reduced = try(update(mod.reduced, data = boot.data, weights = g), silent = T)}
  }

  if(!(inherits(mod.full, "try-error") | (inherits(mod.reduced, "try-error") & overall))){
    out = try(resi_pe(mod.full, model.reduced = mod.reduced, data = boot.data, overall = overall, ...)$estimates, silent = T)
    if(inherits(out, "try-error")){
      out = NA
    } else{
      # for factored variables, it's possible the model will not contain all factor levels and not represent the original model
      if(length(out) != nest){
        out = NA
      }
    }
  } else{
    out = NA
  }

  # for models with fail checking, count nboot-nrow(t0) for number of failures
  return(out)
}


.resi_boot_indices <- function(object) {
  boot_t <- object$boot.results$t
  if (is.null(dim(boot_t))) boot_t <- matrix(boot_t, ncol = 1L)
  pos <- 0L
  indices <- list()

  if (!is.null(object$overall)) {
    indices$overall <- pos + 1L
    pos <- pos + 1L
  }

  if (!is.null(object$coefficients)) {
    n_coef <- nrow(object$coefficients)
    indices$coefficients <- list(RESI = pos + seq_len(n_coef))
    pos <- pos + n_coef
    if ("CS-RESI" %in% names(object$coefficients)) {
      indices$coefficients[["CS-RESI"]] <- pos + seq_len(n_coef)
      pos <- pos + n_coef
    }
  }

  if (!is.null(object$anova)) {
    anova_rows <- which(rownames(object$anova) != "Residuals")
    n_anova <- length(anova_rows)
    indices$anova <- list(rows = anova_rows, RESI = pos + seq_len(n_anova))
    pos <- pos + n_anova
    if ("CS-RESI" %in% names(object$anova)) {
      indices$anova[["CS-RESI"]] <- pos + seq_len(n_anova)
      pos <- pos + n_anova
    }
  }

  if (pos != ncol(boot_t)) {
    stop("Could not match the stored bootstrap estimates to the RESI tables.")
  }
  indices
}

.resi_boot_ci_table <- function(object, table = c("coefficients", "anova", "overall"),
                                alpha) {
  table <- match.arg(table)
  indices <- .resi_boot_indices(object)
  boot_t <- object$boot.results$t
  if (is.null(dim(boot_t))) boot_t <- matrix(boot_t, ncol = 1L)
  point_table <- object[[table]]
  table_indices <- indices[[table]]
  probs <- unlist(lapply(alpha, function(a) c(a / 2, 1 - a / 2)))
  ci_names <- function(name) {
    prefix <- if (name == "CS-RESI") "CS " else ""
    unlist(lapply(alpha, function(a) {
      paste0(prefix, c(a / 2, 1 - a / 2) * 100, "%")
    }))
  }

  ci_values <- function(cols, name) {
    values <- boot_t[, cols, drop = FALSE]
    out <- t(apply(values, 2L, stats::quantile, probs = probs, na.rm = TRUE))
    colnames(out) <- ci_names(name)
    out
  }

  ci_columns <- grepl("^(CS )?[0-9.]+%$", names(point_table))
  estimate_columns <- intersect(c("RESI", "CS-RESI"), names(point_table))
  output <- point_table[, !ci_columns & !names(point_table) %in% estimate_columns,
                         drop = FALSE]
  attr(output, "heading") <- attr(point_table, "heading")
  class(output) <- class(point_table)

  add_estimate <- function(name, cols, rows = seq_len(nrow(point_table))) {
    estimate <- point_table[, name, drop = FALSE]
    ci <- matrix(NA_real_, nrow = nrow(point_table), ncol = length(ci_names(name)),
                 dimnames = list(rownames(point_table), ci_names(name)))
    ci[rows, ] <- ci_values(cols, name)
    cbind(output, estimate, as.data.frame(ci, check.names = FALSE))
  }

  if (table == "overall") {
    out <- add_estimate("RESI", table_indices, nrow(point_table))
  } else {
    rows <- if (table == "anova") table_indices$rows else seq_len(nrow(point_table))
    out <- output
    for (name in estimate_columns) {
      estimate_and_ci <- add_estimate(name, table_indices[[name]], rows)
      new_columns <- seq.int(ncol(output) + 1L, ncol(estimate_and_ci))
      out <- cbind(out, estimate_and_ci[, new_columns, drop = FALSE])
    }
  }

  attr(out, "heading") <- attr(point_table, "heading")
  class(out) <- class(point_table)
  out
}

.resi_select_ci_table <- function(tab, alpha) {
  ci_columns <- grepl("^(CS )?[0-9.]+%$", names(tab))
  requested <- unlist(lapply(alpha, function(a) {
    bounds <- paste0(c(a / 2, 1 - a / 2) * 100, "%")
    c(bounds, paste0("CS ", bounds))
  }))
  tab[, c(which(!ci_columns), which(names(tab) %in% requested)), drop = FALSE]
}

# function taken from regtools::nlshc (removing dependency that was causing error)
#' Statistic for bootstrapping RESI estimates with boot package
#'
#' @param nlsout nls model
#' @param type for sandwich variance
#' @return Returns robust covariance matrix for nls model
#' @noRd
r_nlshc <- function (nlsout, type = "HC")
{
  b <- coef(nlsout)
  m <- nlsout$m
  resid <- m$resid()
  hmat <- m$gradient()
  xhm <- hmat
  yresidhm <- resid + hmat %*% b
  lmout <- lm(yresidhm ~ xhm - 1)
  sandwich::vcovHC(lmout, type)
}

#' Resolve the covariance used for the RESI point estimator
#'
#' `vcovfunc`/`vcov.args` define the reported tests. When `resi.vcovfunc` is
#' NULL, the RESI uses the unadjusted version of `vcovfunc`: HC0 for
#' `sandwich::vcovHC` and CR0 for `clubSandwich::vcovCR` (their population
#' targets have no small-sample inflation), otherwise `vcovfunc` itself. `resi.vcov.args`, when supplied, replaces the
#' derived arguments.
#' @return List with `vcovfunc`, `vcov.args` and `same` (whether it equals the
#'   test covariance).
#' @noRd
.resi_vcov_spec = function(vcovfunc, vcov.args = list(), resi.vcovfunc = NULL,
                           resi.vcov.args = NULL){
  if (is.null(vcov.args)) vcov.args = list()
  if (is.null(resi.vcovfunc)){
    fun = vcovfunc
    args = if (!is.null(resi.vcov.args)) resi.vcov.args
           else if (identical(vcovfunc, sandwich::vcovHC))
             utils::modifyList(vcov.args, list(type = "HC0"))
           else if (identical(vcovfunc, clubSandwich::vcovCR))
             utils::modifyList(vcov.args, list(type = "CR0"))
           else vcov.args
  } else {
    fun = resi.vcovfunc
    args = if (is.null(resi.vcov.args)) list() else resi.vcov.args
  }
  list(vcovfunc = fun, vcov.args = args,
       same = identical(fun, vcovfunc) && identical(args, vcov.args))
}
