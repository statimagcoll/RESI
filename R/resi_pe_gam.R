#' @describeIn resi_pe RESI point estimation for generalized additive models
#'   (\code{mgcv::gam} and \code{mgcv::bam} fits)
#' @details For \code{gam} and \code{bam} models, the RESI is computed from
#' the Wald statistics reported by \code{mgcv::summary.gam}. The default
#' covariance is the model-based \code{Vp}; a user-supplied \code{vcovfunc}
#' can provide another covariance, for example
#' \code{function(object) stats::vcov(object, sandwich = TRUE)}.
#' Parametric coefficients use \code{\link{t2S}} (or \code{\link{z2S}} when
#' the scale parameter is known). Smooth terms use \code{\link{f2S}} with the
#' reference degrees of freedom \code{Ref.df} and the residual degrees of
#' freedom \code{n - sum(edf)} (or \code{\link{chisq2S}} when the scale is
#' known). The smooth-term target is the RESI of the fixed-basis projection
#' of the population smooth function, net of the other terms (T2(k)); it can
#' depend on the basis and penalty. Penalized terms without an unpenalized
#' null space
#' (\code{bs = "re"}, shrinkage bases, or \code{select = TRUE}) are tested by
#' mgcv with a different statistic, so their RESI is \code{NA}. The overall
#' test is not computed for these models.
#' @export
resi_pe.gam <- function(model.full, data = NULL, anova = TRUE, coefficients = TRUE,
                        unbiased = TRUE, vcovfunc = stats::vcov,
                        vcov.args = list(), ...) {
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

  output$estimates <- est
  output$naive.var <- TRUE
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

# Reproduce mgcv::testStat's coefficient transformation, including fractional
# reference degrees of freedom, so the QF inversion uses the reported statistic.
.gamQfTransform <- function(X, V, rank) {
  qrx <- qr(X, tol = 0)
  R <- qr.R(qrx)
  V <- R %*% V[qrx$pivot, qrx$pivot, drop = FALSE] %*% t(R)
  V <- (V + t(V)) / 2
  ed <- eigen(V, symmetric = TRUE)
  siv <- sign(ed$vectors[1L, ])
  siv[siv == 0] <- 1
  ed$vectors <- sweep(ed$vectors, 2L, siv, "*")

  k <- max(0L, floor(rank))
  nu <- rank - k
  k1 <- if (nu > 0) k + 1L else k
  r.est <- sum(ed$values > max(ed$values) * .Machine$double.eps^0.9)
  if (r.est < k1) {
    k1 <- k <- r.est
    nu <- 0
  }
  if (k1 < 1L)
    stop("mgcv smooth-term Wald statistic has zero estimable rank")
  vec <- ed$vectors[, seq_len(k1), drop = FALSE]

  if (nu > 0 && k > 0L) {
    if (k > 1L)
      vec[, seq_len(k - 1L)] <- sweep(vec[, seq_len(k - 1L), drop = FALSE],
                                      2L, sqrt(ed$values[seq_len(k - 1L)]), "/")
    b12 <- sqrt(max(0, 0.5 * nu * (1 - nu)))
    B <- matrix(c(1, b12, b12, nu), 2L, 2L)
    ev <- diag(ed$values[k:k1]^(-0.5), nrow = k1 - k + 1L)
    B <- ev %*% B %*% ev
    eb <- eigen(B, symmetric = TRUE)
    rB <- eb$vectors %*% diag(sqrt(eb$values)) %*% t(eb$vectors)
    vec[, k:k1] <- t(rB %*% t(vec[, k:k1, drop = FALSE]))
  } else {
    use <- if (k == 0L) 1L else seq_len(k)
    vec <- sweep(ed$vectors[, use, drop = FALSE], 2L,
                 sqrt(ed$values[use]), "/")
  }
  t(vec) %*% R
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

.gamQfContrast <- function(A, beta, V, n, df) {
  R_beta <- drop(A %*% beta) / sqrt(n)
  Sigma_R <- A %*% V %*% t(A)
  m1 <- sum(diag(Sigma_R))
  if (abs(m1 - round(m1)) < .Machine$double.eps^0.5)
    m1 <- round(m1)
  list(R_beta = R_beta, Stilde = sqrt(sum(R_beta^2)),
       Sigma_R = (Sigma_R + t(Sigma_R)) / 2, n = n, m1 = m1, df = df)
}

.gamCi <- function(model, estimates, Vhat, alpha, anova) {
  n <- length(model$y)
  df <- if (isTRUE(model$scale.estimated)) model$df.residual else Inf
  ci_cols <- paste0(sort(c(alpha / 2, 1 - alpha / 2)) * 100, "%")
  ci_coef <- NULL
  if (!is.null(estimates$coefficients)) {
    coef_names <- rownames(estimates$coefficients)
    ci_coef <- do.call(rbind, lapply(coef_names, function(term) {
      j <- match(term, names(model$coefficients))
      if (is.na(j) || !is.finite(Vhat[j, j]) || Vhat[j, j] <= 0)
        stop("Cannot construct a coefficient CI from a non-positive variance for ", term)
      signed <- model$coefficients[j] / sqrt(n * Vhat[j, j])
      contrast <- list(R_beta = signed, Stilde = abs(signed),
                       Sigma_R = matrix(1), n = n, m1 = 1L, df = df)
      .resi_ci_normal_signed(contrast, alpha)
    }))
    rownames(ci_coef) <- coef_names
    colnames(ci_coef) <- ci_cols
  }

  ci_anova <- NULL
  if (anova && !is.null(estimates$anova)) {
    tab <- estimates$anova
    ci_anova <- do.call(rbind, lapply(rownames(tab), function(term) {
      if (is.na(tab[term, "RESI"])) return(c(LCI = NA_real_, UCI = NA_real_))
      if (term %in% names(.gamParametricTerms(model))) {
        idx <- .gamParametricTerms(model)[[term]]
        V <- Vhat[idx, idx, drop = FALSE]
        ev <- eigen((V + t(V)) / 2, symmetric = TRUE)
        keep <- ev$values > max(ev$values) * .Machine$double.eps^0.5
        if (!any(keep)) stop("No estimable parametric coefficients for term ", term)
        A <- t(ev$vectors[, keep, drop = FALSE]) /
          sqrt(ev$values[keep])
        beta <- model$coefficients[idx]
      } else {
        sm_idx <- which(vapply(model$smooth, `[[`, character(1L), "label") == term)
        if (length(sm_idx) != 1L)
          stop("Cannot identify the gam smooth term for CI: ", term)
        sm <- model$smooth[[sm_idx]]
        idx <- seq.int(sm$first.para, sm$last.para)
        X <- model$R
        if (is.null(X)) X <- stats::model.matrix(model)
        Xt <- X[, idx, drop = FALSE]
        A <- .gamQfTransform(Xt, Vhat[idx, idx, drop = FALSE],
                             tab[term, "Df"])
        beta <- model$coefficients[idx]
      }
      .resi_ci_qf(.gamQfContrast(A, beta, Vhat[idx, idx, drop = FALSE],
                                 n, df), alpha)
    }))
    rownames(ci_anova) <- rownames(tab)
    colnames(ci_anova) <- ci_cols
  }
  list(coefficients = ci_coef, anova = ci_anova)
}

#' @describeIn resi RESI point and quadratic-form interval estimation for
#'   generalized additive models (\code{mgcv::gam} and \code{mgcv::bam}).
#'   The default covariance is model-based; use a gam-compatible
#'   \code{vcovfunc} to request another covariance estimator, for example
#'   \code{function(object) stats::vcov(object, sandwich = TRUE)}.
#'   Confidence intervals condition on the fitted smoothing parameters; their
#'   estimation uncertainty is not included separately.
#' @export
resi.gam <- function(model.full, alpha = 0.05, anova = TRUE, coefficients = TRUE,
                     vcovfunc = stats::vcov, vcov.args = list(),
                     ci.method = c("qf", "none"), unbiased = TRUE, ...) {
  ci.method <- match.arg(ci.method)
  Vhat <- .gamVcov(model.full, vcovfunc, vcov.args)
  estimates <- resi_pe(model.full, anova = anova, coefficients = coefficients,
                       vcovfunc = function(object, ...) Vhat,
                       unbiased = unbiased, ...)
  output <- c(list(alpha = alpha), estimates)
  if (ci.method == "qf") {
    cis <- .gamCi(model.full, estimates, Vhat, alpha, anova)
    if (coefficients && !is.null(cis$coefficients)) {
      tab <- output$coefficients
      pos <- match("RESI", names(tab))
      output$coefficients <- cbind(tab[seq_len(pos - 1L)],
                                   as.data.frame(cis$coefficients),
                                   tab[pos:ncol(tab)])
    }
    if (anova && !is.null(cis$anova)) {
      tab <- output$anova
      tab_class <- class(tab)
      tab_heading <- attr(tab, "heading")
      pos <- match("RESI", names(tab))
      output$anova <- cbind(as.data.frame(tab)[seq_len(pos - 1L)],
                            as.data.frame(cis$anova),
                            as.data.frame(tab)[pos:ncol(tab)])
      class(output$anova) <- tab_class
      attr(output$anova, "heading") <- tab_heading
    }
  } else {
    warning("\nci.method = 'none': returning point estimates only")
  }
  output$ci.method <- ci.method
  output$nboot <- 0
  output$boot.method <- "nonparam"
  class(output) <- c("resi", "list")
  output
}
