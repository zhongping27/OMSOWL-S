#' Predict treatment recommendations or decision scores
#'
#' Predicts from either the outer result returned by [msowl()] or its inner
#' `fit`. Positive or zero scores recommend treatment `1`; negative scores
#' recommend treatment `-1`.
#'
#' @param object An `msowl_result` or inner `msowl` object.
#' @param newdata A data frame of baseline predictors only. No outcome,
#'   treatment, or ID columns are needed. Each row receives one prediction.
#'   If `NULL`, returns training-patient predictions.
#' @param type `"response"` for treatment labels or `"link"` for scores.
#' @param ... Reserved for compatibility with [stats::predict()].
#' @return A named numeric vector of scores or integer treatment labels.
#' @seealso [msowl()]
#' @export
predict.msowl <- function(object, newdata = NULL, type = c("response", "link"), ...) {
  type <- match.arg(type)
  if (is.null(newdata)) {
    scores <- object$scores
    ids <- as.character(object$id)
  } else {
    mf <- model.frame(object$terms, newdata, na.action = na.fail, xlev = object$xlevels)
    X <- model.matrix(object$terms, mf, contrasts.arg = object$contrasts)
    X <- X[, object$features, drop = FALSE]
    if (any(!is.finite(X))) stop("Nonfinite predictor values in newdata")
    scores <- as.numeric(cbind(1, X) %*% object$beta_opt)
    ids <- rownames(newdata)
  }
  setNames(if (type == "response") ifelse(scores >= 0, 1L, -1L) else scores, ids)
}

#' @rdname predict.msowl
#' @export
predict.msowl_result <- function(object, newdata = NULL, type = c("response", "link"), ...) {
  predict.msowl(object$fit, newdata = newdata, type = type, ...)
}

#' Print a multistate treatment-rule result
#'
#' Shows the selected method, penalty, apparent values, and available
#' fixed-rule bootstrap or leave-one-out summaries.
#'
#' @param x An `msowl_result` object.
#' @param ... Reserved for compatibility with [base::print()].
#' @return Invisibly returns `x`.
#' @export
print.msowl_result <- function(x, ...) {
  cat(c(msowl = "MSOWL", omsowl = "OMSOWL", "omsowl-s" = "OMSOWL-s")[[x$method]],
    " | lambda = ", x$opt.lambda, "\n",
    sep = ""
  )
  cat("Apparent values:\n")
  if (is.list(x$Value)) {
    cat("Bootstrap SEs hold the final rule fixed.\n")
    print(x$Value[[1L]])
    if (!is.null(x$Value$differences)) print(x$Value$differences)
    cat("Failed bootstrap samples:", x$Value$n.failed, "\n")
  } else {
    print(x$Value)
  }
  if (!is.null(x$Value_jack)) {
    cat("LOO point estimate:\n")
    print(x$Value_jack)
  }
  invisible(x)
}

