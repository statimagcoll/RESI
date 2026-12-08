#' Summary method for resi objects
#'
#' After running the \code{\link{resi}} function on a fitted model, this function can
#' be used to print the coefficients table component. If the resi function was run with
#' the `store.boot = TRUE` option to store the full matrix of bootstrapped estimates,
#' the user can specify a different alpha level for this function's confidence intervals.
#' @param object an object resulting from resi function
#' @param alpha an optional new specification for the confidence level. Can be vector-valued
#' @param ... ignored
#' @return Returns a `summary_resi` object containing the computed coefficients table
#' @examples
#' # fit a model
#' mod = lm(charges ~ bmi + sex, data = RESI::insurance)
#'
#' # run resi with the store.boot = TRUE option
#' resi_obj = resi(mod, nboot = 100, store.boot = TRUE, alpha = 0.01)
#'
#' # run summary, specifying a different alpha level if desired
#' summary(resi_obj, alpha = 0.05)
#' @export
summary.resi <- function(object, alpha = NULL, ...){
  if(is.null(object$coefficients)){
    stop("\nresi function was not run with coefficients = TRUE option")
  }

  output = list(alpha = alpha, model.full = object$model.full)
  if (is.null(alpha)){
    output$alpha = object$alpha
    output$coefficients = object$coefficients
  }
  else{
    if (!(all(alpha %in% object$alpha))){
      if (!is.null(object$ci.method) && object$ci.method != "boot" &&
          !is.null(object$model.full)) {
        # Asymptotic (qf/normal): recompute CIs analytically at the new alpha(s).
        output$coefficients <- object$coefficients[, 1:(which(colnames(object$coefficients) == "RESI")),
                                                   drop = FALSE]
        for (a in alpha) {
          asym_out <- tryCatch(
            resi_pe_asymptotic(
              model.full   = object$model.full,
              alpha        = a,
              ci.method    = object$ci.method,
              vcovfunc     = if (!is.null(object$vcovfunc)) object$vcovfunc else sandwich::vcovHC,
              vcov.args    = if (!is.null(object$vcov.args)) object$vcov.args else list(),
              resi.vcovfunc  = object$resi.vcovfunc,
              resi.vcov.args = object$resi.vcov.args,
              ci.vcov.type = if (!is.null(object$ci.vcov.type)) object$ci.vcov.type else "HC3",
              Anova.args   = if (!is.null(object$Anova.args)) object$Anova.args else list(),
              unbiased     = if (!is.null(object$unbiased)) object$unbiased else TRUE,
              coefficients = TRUE,
              anova        = FALSE
            ),
            error = function(e) {
              stop(paste0("\nFailed to recompute asymptotic CIs at alpha = ", a,
                          ":\n", conditionMessage(e)))
            }
          )
          ci_cols <- paste0(c(a / 2, 1 - a / 2) * 100, "%")
          rn_match <- intersect(rownames(output$coefficients), rownames(asym_out$coefficients))
          output$coefficients[rn_match, ci_cols] <- asym_out$coefficients[rn_match, ci_cols]
        }
        class(output) <- "summary_resi"
        return(output)
      } else if (is.null(object$boot.results)) {
        # No asymptotic recomputation possible and no stored bootstrap results.
        stop(paste0(
          "\nCannot compute CIs at a different alpha level. Either:\n",
          "  (a) bootstrapping is not yet supported for this model type, or\n",
          "  (b) resi() was not run with store.boot = TRUE.\n",
          "Re-run resi() with the desired alpha value directly."
        ))
      }
    }
    if(is.null(object$boot.results)){
      output$coefficients = object$coefficients[c(1:(which(colnames(object$coefficients)
                                                           == "RESI")),
                                                  which(colnames(object$coefficients)%in%
                                                          c(paste(alpha/2*100, "%", sep=""),
                                                            paste((1-alpha/2)*100, "%", sep=""))))]
    }
    else{
      output$coefficients = object$coefficients[,1:(which(colnames(object$coefficients) == "RESI"))]
      boot.results = object$boot.results$t
      CIs = apply(boot.results[,2:(1+nrow(object$coefficients))], 2,
                  quantile, probs = sort(c(alpha/2, 1-alpha/2)), na.rm = TRUE)
      CIs = t(CIs)
      output$coefficients[1:nrow(CIs), c(paste(alpha/2*100, "%", sep=""),
                                         paste((1-rev(alpha)/2)*100, "%", sep=""))] = CIs
    }
  }
  class(output) = c("summary_resi")
  output
}

