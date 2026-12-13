#' @describeIn resi_pe RESI point estimation for generalized additive models
#'   (\code{mgcv::gam} and \code{mgcv::bam} fits)
#' @details For \code{gam} and \code{bam} models, the tests (standard errors,
#' statistics, p-values) are those of \code{mgcv::summary.gam} with the
#' covariance from \code{vcovfunc} (default: model-based \code{Vp}; e.g.
#' \code{function(object) stats::vcov(object, sandwich = TRUE)}). The RESI
#' targets the fixed-basis projection of the population smooth functions,
#' net of the other terms (T2(k)), and is estimated as for \code{lm}/\code{glm}
#' from the unpenalized refit on the same basis: an \code{lm} (Gaussian,
#' identity link) or \code{glm} on the model-matrix columns, one term per
#' parametric term and per smooth. \code{resi.vcovfunc}/\code{resi.vcov.args}
#' are applied to this refit (default HC0 \link[sandwich]{vcovHC}). Fits with
#' extended families, prior weights or offsets, or a rank-deficient refit, use
#' the RESI of the \code{summary.gam} statistics instead (\code{\link{t2S}}/
#' \code{\link{z2S}}; \code{\link{f2S}}/\code{\link{chisq2S}} with
#' \code{Ref.df}), with a warning. Penalized terms without an unpenalized
#' null space (\code{bs = "re"}, shrinkage bases, or \code{select = TRUE})
#' have RESI \code{NA}. The overall test is not computed for these models.
#' @param .lm_resi Internal: precomputed fixed-basis RESI tables.
#' @export
resi_pe.gam <- function(model.full, data = NULL, anova = TRUE, coefficients = TRUE,
                        unbiased = TRUE, vcovfunc = stats::vcov,
                        vcov.args = list(), resi.vcovfunc = NULL,
                        resi.vcov.args = NULL, .lm_resi = NULL, ...) {
  if (!requireNamespace("mgcv", quietly = TRUE))
    stop("\nPackage 'mgcv' is required for gam and bam models")
  Vhat <- .gamVcov(model.full, vcovfunc, vcov.args)
  model.vcov <- model.full
  model.vcov$Vp <- Vhat
  s <- mgcv::summary.gam(model.vcov)
  n <- length(model.full$y)
  rdf <- s$residual.df
  output <- list(model.full = list(call = model.full$call,
                                   formula = formula(model.full)),
                 model.reduced = NULL)
  est <- c()

  if (coefficients) {
    pt <- as.data.frame(s$p.table)
    pt$RESI <- if ("t value" %in% colnames(pt)) {
      suppressWarnings(t2S(pt[, "t value"], rdf, n, unbiased))
    } else {
      suppressWarnings(z2S(pt[, "z value"], n, unbiased))
    }
    output$coefficients <- pt
    est <- c(est, stats::setNames(pt$RESI, rownames(pt)))
  }

  if (anova) {
    stat_name <- if (isTRUE(model.full$scale.estimated)) "F" else "Chisq"
    pv_name <- if (stat_name == "F") "Pr(>F)" else "Pr(>Chisq)"
    stat_col <- if (stat_name == "F") "F" else "Chi.sq"
    rows <- list()
    if (!is.null(s$pTerms.table) && nrow(s$pTerms.table) > 0) {
      p <- s$pTerms.table
      rows$p <- data.frame(edf = NA_real_, Df = p[, "df"], stat = p[, stat_col],
                           pval = p[, "p-value"], row.names = rownames(p))
    }
    if (!is.null(s$s.table) && nrow(s$s.table) > 0) {
      sm <- s$s.table
      rows$s <- data.frame(edf = sm[, "edf"], Df = sm[, "Ref.df"], stat = sm[, stat_col],
                           pval = sm[, "p-value"], row.names = rownames(sm))
    }
    tab <- do.call(rbind, unname(rows))
    if (!is.null(tab)) {
      tab$RESI <- if (stat_name == "F") {
        f2S(tab$stat, tab$Df, rdf, n)
      } else {
        chisq2S(tab$stat, tab$Df, n)
      }
      re_test <- vapply(model.full$smooth, function(sm) {
        !isTRUE(sm$fixed) && identical(as.integer(sm$null.space.dim), 0L)
      }, logical(1L))
      no_null <- vapply(model.full$smooth, `[[`, character(1L), "label")[re_test]
      if (length(no_null)) {
        tab[rownames(tab) %in% no_null, "RESI"] <- NA_real_
        warning("\nRESI is not computed for smooth terms without an unpenalized ",
                "null space: ", paste(no_null, collapse = ", "))
      }
      colnames(tab)[3:4] <- c(stat_name, pv_name)
      attr(tab, "heading") <- "Analysis of Deviance Table (Wald tests from mgcv::summary.gam)\n"
      class(tab) <- c("anova_resi", "anova", "data.frame")
      output$anova <- tab
      est <- c(est, stats::setNames(tab$RESI, rownames(tab)))
    }
  }

  if (is.null(.lm_resi))
    .lm_resi <- .gamLmResi(model.full, resi.vcovfunc, resi.vcov.args, unbiased,
                           coefficients, anova && !is.null(output$anova))
  if (is.character(.lm_resi)) {
    warning("\nRESI from the summary.gam statistics: no fixed-basis refit (",
            .lm_resi, ")")
  } else {
    est <- c()
    for (tab in c("coefficients", "anova")) {
      if (is.null(output[[tab]])) next
      rn <- rownames(output[[tab]])
      val <- .lm_resi[[tab]][rn, "RESI"]
      val[is.na(output[[tab]]$RESI)] <- NA_real_
      output[[tab]]$RESI <- val
      est <- c(est, stats::setNames(val, rn))
    }
  }
  output$estimates <- est
  output$naive.var <- identical(vcovfunc, stats::vcov)
  class(output) <- c("resi", "list")
  output
}

.gamVcov <- function(model, vcovfunc, vcov.args) {
  Vhat <- as.matrix(do.call(vcovfunc, c(list(model), vcov.args)))
  if (!identical(dim(Vhat), c(length(model$coefficients),
                              length(model$coefficients))) ||
      any(!is.finite(Vhat))) {
    stop("vcovfunc must return a finite square covariance matrix matching the gam coefficients")
  }
  coef_names <- names(model$coefficients)
  if (!is.null(rownames(Vhat)) && !is.null(colnames(Vhat))) {
    if (!setequal(rownames(Vhat), coef_names) || !setequal(colnames(Vhat), coef_names))
      stop("vcovfunc covariance dimnames must match the gam coefficient names")
    Vhat <- Vhat[coef_names, coef_names, drop = FALSE]
  }
  Vhat <- (Vhat + t(Vhat)) / 2
  Vhat
}

.gamParametricTerms <- function(model) {
  pterms <- if (is.list(model$pterms)) model$pterms else list(model$pterms)
  assigns <- if (is.list(model$assign)) model$assign else list(model$assign)
  pstart <- attr(model$nsdf, "pstart")
  if (is.null(pstart)) pstart <- 1L
  terms <- list()
  for (j in seq_along(pterms)) {
    labels <- attr(pterms[[j]], "term.labels")
    if (!length(labels)) next
    block <- pstart[j] - 1L + seq_along(assigns[[j]])
    for (i in seq_along(labels)) {
      label <- if (j > 1L) paste(labels[i], j - 1L, sep = ".") else labels[i]
      terms[[label]] <- block[assigns[[j]] == i]
    }
  }
  terms
}

# Fixed-basis refit of a gam/bam: an lm (Gaussian identity) or glm (other
# standard families) on the model-matrix columns, with one matrix term per
# parametric term and per smooth, so that its coefficients and terms match the
# gam's. Returns the reason as a character string when unsupported.
.gamAsLm <- function(model) {
  fam <- model$family
  if (!inherits(fam, "family") || inherits(fam, c("extended.family", "general.family")))
    return(paste("family", fam$family))
  if (!is.null(model$prior.weights) && any(model$prior.weights != 1))
    return("prior weights")
  if (!is.null(model$offset) && any(model$offset != 0))
    return("offset")
  X <- stats::predict(model, type = "lpmatrix")
  blocks <- .gamParametricTerms(model)
  labels <- names(blocks)
  for (sm in model$smooth) {
    blocks[[sm$label]] <- seq.int(sm$first.para, sm$last.para)
    labels <- c(labels, sm$label)
  }
  vars <- paste0(".gamterm", seq_along(blocks))
  d <- data.frame(.gamy = model$y)
  for (j in seq_along(blocks)) d[[vars[j]]] <- X[, blocks[[j]], drop = FALSE]
  int <- "(Intercept)" %in% colnames(X)
  form <- stats::reformulate(if (length(vars)) vars else "1", ".gamy", intercept = int)
  gaussian_identity <- fam$family == "gaussian" && fam$link == "identity"
  fit <- if (gaussian_identity) stats::lm(form, data = d) else
    stats::glm(form, family = fam, data = d)
  if (anyNA(stats::coef(fit))) return("rank-deficient fixed-basis refit")
  if (length(stats::coef(fit)) != ncol(X) ||
      max(abs(stats::model.matrix(fit) - X)) > 1e-8 * max(1, abs(X)))
    stop("Could not reproduce the gam design in the fixed-basis refit")
  list(fit = fit, data = d, coef_names = colnames(X),
       term_map = stats::setNames(labels, vars))
}

# RESI (and, when `ci.method` is not NULL, asymptotic CIs) from the
# fixed-basis refit, with rows named as in the gam tables.
.gamLmResi <- function(model, resi.vcovfunc = NULL, resi.vcov.args = NULL,
                       unbiased = TRUE, coefficients = TRUE, anova = TRUE,
                       ci.method = NULL, alpha = 0.05, ci.vcov.type = "HC3") {
  lmx <- .gamAsLm(model)
  if (is.character(lmx)) return(lmx)
  spec <- .resi_vcov_spec(sandwich::vcovHC, list(), resi.vcovfunc, resi.vcov.args)
  r <- if (is.null(ci.method)) {
    resi_pe(lmx$fit, data = lmx$data, overall = FALSE, coefficients = coefficients,
            anova = anova, unbiased = unbiased, vcovfunc = spec$vcovfunc,
            vcov.args = spec$vcov.args)
  } else {
    resi_pe_asymptotic(lmx$fit, data = lmx$data, coefficients = coefficients,
                       anova = anova, alpha = alpha, ci.method = ci.method,
                       unbiased = unbiased, vcovfunc = spec$vcovfunc,
                       vcov.args = spec$vcov.args, ci.vcov.type = ci.vcov.type)
  }
  out <- list()
  if (coefficients) {
    out$coefficients <- as.data.frame(r$coefficients)
    rownames(out$coefficients) <- lmx$coef_names
  }
  if (anova) {
    an <- as.data.frame(r$anova)
    an <- an[rownames(an) %in% names(lmx$term_map), , drop = FALSE]
    rownames(an) <- lmx$term_map[rownames(an)]
    out$anova <- an
  }
  out
}

.gamNoNullSpace <- function(model) {
  re_test <- vapply(model$smooth, function(sm) {
    !isTRUE(sm$fixed) && identical(as.integer(sm$null.space.dim), 0L)
  }, logical(1L))
  vapply(model$smooth, `[[`, character(1L), "label")[re_test]
}

#' @describeIn resi RESI point and asymptotic interval estimation for
#'   generalized additive models (\code{mgcv::gam} and \code{mgcv::bam}). Tests
#'   come from \code{mgcv::summary.gam} with \code{vcovfunc} (default
#'   model-based \code{Vp}). The RESI and its CI come from the fixed-basis refit
#'   described in \code{\link{resi_pe}}, with the lm/glm covariance roles
#'   (\code{resi.vcovfunc}, \code{resi.vcov.args}: HC0 by default;
#'   \code{ci.vcov.type}: HC3 by default) and \code{ci.method} \code{"qf"},
#'   \code{"normal"} or \code{"cf"} as in \code{\link{resi_pe_asymptotic}}.
#'   \code{gam} and \code{bam} fits with the same smooths give the same RESI,
#'   but \code{bam} parameterizes each smooth's basis differently; the
#'   \code{"normal"} CI is invariant to this, while multi-df \code{"qf"}
#'   bounds can differ slightly (by about 0.01 or less in our checks).
#' @export
resi.gam <- function(model.full, alpha = 0.05, anova = TRUE, coefficients = TRUE,
                     vcovfunc = stats::vcov, vcov.args = list(),
                     ci.method = c("qf", "normal", "cf", "none"), unbiased = TRUE,
                     resi.vcovfunc = NULL, resi.vcov.args = NULL,
                     ci.vcov.type = "HC3", ...) {
  ci.method <- match.arg(ci.method)
  lm_resi <- .gamLmResi(model.full, resi.vcovfunc, resi.vcov.args, unbiased,
                        coefficients, anova,
                        if (ci.method == "none") NULL else ci.method,
                        alpha, ci.vcov.type)
  estimates <- resi_pe(model.full, anova = anova, coefficients = coefficients,
                       vcovfunc = vcovfunc, vcov.args = vcov.args,
                       unbiased = unbiased, resi.vcovfunc = resi.vcovfunc,
                       resi.vcov.args = resi.vcov.args, .lm_resi = lm_resi, ...)
  output <- c(list(alpha = alpha), estimates)
  ci_cols <- paste0(sort(c(alpha / 2, 1 - alpha / 2)) * 100, "%")
  if (ci.method == "none") {
    warning("\nci.method = 'none': returning point estimates only")
  } else if (is.character(lm_resi)) {
    warning("\nConfidence intervals not available for this gam fit (", lm_resi,
            "); returning point estimates only")
  } else {
    no_null <- .gamNoNullSpace(model.full)
    add_ci <- function(tab, ci) {
      tab_class <- class(tab)
      tab_heading <- attr(tab, "heading")
      lim <- as.matrix(ci[rownames(tab), ci_cols, drop = FALSE])
      lim[rownames(tab) %in% no_null, ] <- NA_real_
      pos <- match("RESI", names(tab))
      df <- as.data.frame(tab)
      out <- cbind(df[seq_len(pos)], as.data.frame(lim), df[-seq_len(pos)])
      class(out) <- tab_class
      attr(out, "heading") <- tab_heading
      out
    }
    if (coefficients) output$coefficients <- add_ci(output$coefficients, lm_resi$coefficients)
    if (anova && !is.null(output$anova)) output$anova <- add_ci(output$anova, lm_resi$anova)
  }
  output$ci.method <- ci.method
  output$nboot <- 0
  output$boot.method <- "nonparam"
  class(output) <- c("resi", "list")
  output
}
