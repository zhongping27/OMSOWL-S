#' Fit multistate outcome-weighted treatment rules
#'
#' Fits a linear individualized treatment rule using MSOWL, observational
#' MSOWL (OMSOWL), or stabilized OMSOWL (OMSOWL-s).
#'
#' @param formula A two-sided formula with an [ms()] response and baseline
#'   rule predictors on the right. List predictors explicitly.
#' @param id Name of the patient ID column in `data`, as a single string.
#' @param w State utilities between zero and one, in `state_space` order.
#' @param tau Positive follow-up horizon, in the same units as the times.
#' @param aux One-sided baseline propensity-model formula, required for
#'   OMSOWL and OMSOWL-s, for example `~ age + sex`. Ignored for MSOWL.
#' @param data A data frame in interval format, with one or more rows per
#'   patient. See [ms()] for the interval convention.
#' @param lambda Positive penalty value or a vector of candidate values.
#'   Multiple values trigger leave-one-out SVM tuning. Ties select the
#'   smallest penalty.
#' @param jackknife Whether to compute a leave-one-out SVM value for a
#'   single `lambda`. With multiple values, tuning is always performed.
#' @param fixed.rules Also evaluate the treat-all `1` and treat-all `-1`
#'   rules and, when `SE = TRUE`, their paired differences from the learned rule.
#' @param SE Compute subject-level bootstrap standard errors and intervals.
#'   Defaults to `TRUE`; use `FALSE` for a quick fit.
#' @param nboot Number of bootstrap samples, at least two when `SE = TRUE`.
#' @param trim Optional propensity truncation bound in `[0, 0.5]`; `NULL`
#'   means no truncation. Applies only to conditional propensity estimates.
#' @param cloglog Use complementary log-log delta-method confidence limits.
#'   Undefined limits at or outside the supported bounds are returned as `NA`.
#' @param method `"msowl"`, `"omsowl"`, or `"omsowl-s"`, case insensitive.
#'   If `NULL`, selects MSOWL when `aux = NULL` and OMSOWL otherwise.
#' @param censoring_formula One-sided formula for the censoring Cox model.
#'   The internal treatment variable is named `a`. Defaults to `~ 1` for
#'   MSOWL and treatment plus `aux` predictors for the observational methods.
#'   Offsets and Cox special terms such as strata are unsupported.
#' @param state_space Numeric vector defining all states and their order in
#'   `w`. Defaults to the sorted observed state labels. Explicit specification
#'   is recommended, especially when some states may be absent.
#' @param absorbing_states Numeric subset of `state_space`. Defaults to
#'   states never appearing in `s1`. Explicit specification is recommended.
#' @param verbose Print progress messages and progress bars.
#'
#' @details
#' All three methods estimate linear treatment rules using a weighted SVM.
#' MSOWL uses a marginal treatment probability; OMSOWL uses a logistic
#' propensity model. MSOWL and OMSOWL report the raw inverse-probability-
#' weighted value. OMSOWL-s reports the stabilized value, obtained by
#' dividing the raw value by a multistate stabilization factor. At a given
#' penalty and with the same nuisance models, OMSOWL and OMSOWL-s fit the
#' same rule. Penalty selection and bootstrap summaries use the value
#' definition of the selected method.
#'
#' **Tuning:** Leave-one-out tuning refits the SVM after deleting each
#' patient, using propensity and censoring weights estimated from the full
#' sample. The penalty maximizing the method-specific value is selected.
#'
#' **Bootstrap:** Patients are resampled with replacement, with a new ID for
#' every sampled copy. Nuisance models are refitted in each resample while
#' the learned rule and selected penalty are held fixed. Standard errors
#' therefore describe fixed-rule value estimation. Point estimates evaluate
#' the rule on the training sample.
#'
#' **Comparisons:** The default censoring formula differs by method. Supply
#' the same explicit `censoring_formula` to compare methods under a common
#' censoring adjustment. Numeric treatment `a` denotes the treatment supplied
#' to `ms()`, even when its original column is named `A`.
#'
#' All model predictors must be measured at baseline and constant within a
#' patient. Required inputs and complete patient histories are checked before
#' fitting. Missing or nonfinite values in required inputs are not allowed.
#'
#' @return An object of class `msowl_result`, containing:
#'   * `fit`: the inner `msowl` fit, including `beta_opt`, raw `Value`,
#'     `Value_stab`, `Denom_stab`, scores, weights, and prediction metadata.
#'   * `Value`: raw values for MSOWL and OMSOWL; stabilized values for
#'     OMSOWL-s. With `SE = FALSE`, a named numeric
#'     vector; with `SE = TRUE`, a list containing estimates and `n.failed`,
#'     plus paired differences when `fixed.rules = TRUE`. Full-precision
#'     bootstrap summaries are stored in the `"raw"` attributes, where
#'     `"raw"` denotes unrounded precision rather than the value estimator.
#'   * `opt.lambda`: selected penalty.
#'   * `CrossVal`: candidate tuning results, or `NULL` for one penalty.
#'   * `method`: the selected method name.
#'   * `Value_jack`: the method-specific leave-one-out value, when computed.
#' @seealso [omsowl()], [omsowl_s()],
#'   [predict.msowl_result()]
#' @examples
#' dat <- read.csv(system.file("extdata", "msowl_example.csv", package = "msowl"))
#' fit_msowl <- msowl(
#'   ms(t1, t2, s1, s2, A) ~ Z1 + Z2,
#'   id = "id", data = dat,
#'   w = c(0, 1, 0), tau = 3,
#'   state_space = c(1, 2, 3), absorbing_states = 3,
#'   censoring_formula = ~ as.factor(a) + Z1 + Z2,
#'   lambda = 0.1, method = "msowl",
#'   SE = FALSE, verbose = FALSE
#' )
#' fit_msowl
#' fit_msowl$Value
#' head(predict(fit_msowl))
#' @export
msowl <- function(formula, id, w = c(0, 1, 0), tau = 3, aux = NULL, data,
                  lambda = 1, jackknife = FALSE, fixed.rules = FALSE,
                  SE = TRUE, nboot = 100, trim = NULL, cloglog = FALSE,
                  method = NULL, censoring_formula = NULL,
                  state_space = NULL, absorbing_states = NULL,
                  verbose = interactive()) {
  prep <- .msowl_prepare(
    formula = formula, id = id, w = w, tau = tau, aux = aux, data = data,
    lambda = lambda, jackknife = jackknife, fixed.rules = fixed.rules,
    SE = SE, nboot = nboot, trim = trim, cloglog = cloglog, method = method,
    censoring_formula = censoring_formula, state_space = state_space,
    absorbing_states = absorbing_states, verbose = verbose
  )
  data <- prep$data
  method <- prep$method
  stabilized <- prep$stabilized
  aux <- prep$aux
  S <- prep$S
  T <- prep$T
  feat <- prep$feat
  x.names <- prep$x.names
  p.names <- prep$p.names
  c.names <- prep$c.names
  rule.terms <- prep$rule.terms
  rule.xlevels <- prep$rule.xlevels
  rule.contrasts <- prep$rule.contrasts

  # Shared calculation for fitting and bootstrap evaluation.
  msowl.data <- function(data) {
    data <- data[order(data$id, data$t1), , drop = FALSE]
    dat <- data[data$t1 == 0, , drop = FALSE]
    if (length(unique(dat$a)) < 2L) stop("Only one treatment arm in this sample")
    data$c.delta <- as.integer(!duplicated(data$id, fromLast = TRUE) &
      data$s1 == data$s2 & data$t2 < tau)
    covs <- if (length(c.names)) paste(c.names, collapse = " + ") else "1"
    form <- as.formula(paste("Surv(t1, t2, c.delta, type='counting') ~", covs))
    fit <- if (sum(data$c.delta) == 0L) {
      NULL
    } else {
      coxph(form, data = data, singular.ok = FALSE, control = coxph.control(timefix = FALSE))
    }
    data$bz <- 0
    if (!is.null(fit) && length(coef(fit))) {
      if (any(!is.finite(coef(fit)))) stop("Nonfinite censoring coefficients")
      data$bz <- as.numeric(as.matrix(data[, c.names, drop = FALSE]) %*% coef(fit))
    }
    hazard <- if (is.null(fit)) data.frame(time = numeric(), hazard = numeric()) else basehaz(fit, centered = FALSE)
    tt <- sort(unique(c(0, data$t1, data$t2, hazard$time, tau)))
    tt <- tt[tt >= 0 & tt <= tau]
    dm <- diff(tt)
    xi.row <- B.row <- numeric(nrow(data))
    for (j in seq_along(dm)) {
      xi.row <- xi.row + zeta_t(tt[j], data, w, fit, S, T, hazard) * dm[j]
      # All state utilities = 1 includes the known absorbing tail as well.
      B.row <- B.row + zeta_t(tt[j], data, rep(1, length(S)), fit, S, T, hazard) * dm[j]
    }
    xi <- tapply(xi.row, data$id, sum)
    B_i <- tapply(B.row, data$id, sum)
    xi <- as.numeric(xi[match(as.character(dat$id), names(xi))])
    B_i <- as.numeric(B_i[match(as.character(dat$id), names(B_i))]) / tau
    if (is.null(aux)) {
      pi_n <- rep(mean(dat$a == 1), nrow(dat))
    } else {
      form <- as.formula(paste("I((a + 1)/2) ~ 0 +", paste(p.names, collapse = " + ")))
      fit <- glm(form, data = dat, family = binomial())
      if (!isTRUE(fit$converged) || any(!is.finite(coef(fit)))) stop("Invalid propensity model fit")
      pi_n <- as.numeric(fitted(fit))
      if (!is.null(trim)) pi_n <- pmax(trim, pmin(1 - trim, pi_n))
    }
    if (any(!is.finite(pi_n)) || any(pi_n <= 0 | pi_n >= 1)) {
      stop("Estimated propensity must be strictly between 0 and 1")
    }
    pA <- ifelse(dat$a == 1, pi_n, 1 - pi_n)
    Wt <- xi / pA
    if (any(!is.finite(c(xi, B_i, Wt, B_i / pA))) || any(xi < 0) || any(B_i <= 0) ||
      any(xi > tau * B_i + 1e-7)) {
      stop("Invalid censoring-adjusted contributions")
    }
    X <- as.matrix(dat[, x.names, drop = FALSE])
    colnames(X) <- feat
    list(dat = dat, X = X, A = dat$a, xi = xi, B_i = B_i, pA = pA, pi_n = pi_n, Wt = Wt)
  }
  full <- msowl.data(data)

  msowl.val <- function(rule) {
    if (!inherits(rule, "msowl")) stop("rule must be an msowl fit")
    V_d <- function(data, weights = NULL) {
      if (is.null(weights)) weights <- msowl.data(data)
      f_n <- as.numeric(cbind(1, weights$X) %*% rule$beta_opt)
      matches <- matrix(as.integer(weights$A == ifelse(f_n >= 0, 1L, -1L)), ncol = 1L)
      colnames(matches) <- "V(dn)"
      if (fixed.rules) matches <- cbind(matches, "V(1)" = weights$A == 1, "V(-1)" = weights$A == -1)
      numerator <- colMeans(matches * weights$Wt)
      denominator <- colMeans(matches * (weights$B_i / weights$pA))
      ratio <- ifelse(is.finite(numerator) & is.finite(denominator) & denominator > 0,
        numerator / denominator, NA_real_
      )
      if (stabilized) ratio else numerator
    }
    est <- V_d(data, weights = full)
    # Keep apparent estimates with fixed-rule bootstrap SEs; LOO is separate.
    if (!SE) {
      return(est)
    }
    data_boot <- data
    data_boot$id <- as.character(data_boot$id)
    clusters <- sort(unique(data_boot$id))
    bres <- matrix(NA_real_, nrow = nboot, ncol = length(est))
    if (verbose) pb <- txtProgressBar(min = 0, max = nboot, style = 3, width = 50)
    for (b in seq_len(nboot)) {
      index <- sample(seq_along(clusters), length(clusters), replace = TRUE)
      cl <- clusters[index]
      bdat <- vector("list", length(cl))
      for (j in seq_along(cl)) {
        aa <- data_boot[data_boot$id == cl[j], , drop = FALSE]
        aa$id <- paste0("boot_", j) # Unique ID for EVERY sampled copy.
        bdat[[j]] <- aa
      }
      bdat <- do.call(rbind, bdat)
      bVal <- try(V_d(data = bdat), silent = TRUE)
      if (!inherits(bVal, "try-error") && all(is.finite(bVal))) bres[b, ] <- bVal
      if (verbose) setTxtProgressBar(pb, b)
    }
    if (verbose) close(pb)
    good <- complete.cases(bres)
    nfail <- sum(!good)
    SE_est <- if (sum(good) >= 2L) apply(bres[good, , drop = FALSE], 2, sd) else rep(NA_real_, length(est))
    if (nfail) warning(nfail, " of ", nboot, " bootstrap samples failed", call. = FALSE)
    if (sum(good) < 2L) warning("Fewer than two valid bootstrap samples; SE and CI are NA", call. = FALSE)

    # Normal limits or complementary log-log delta-method limits.
    limits <- function(est, SE, lower, upper) {
      out <- cbind(ll = est - qnorm(0.975) * SE, ul = est + qnorm(0.975) * SE)
      if (cloglog) {
        out[, ] <- NA_real_
        p <- (est - lower) / (upper - lower)
        ok <- is.finite(p) & is.finite(SE) & p > 0 & p < 1
        g <- log(-log(p[ok]))
        gSE <- SE[ok] / ((upper - lower) * p[ok] * abs(log(p[ok])))
        out[ok, 1L] <- lower + (upper - lower) * exp(-exp(g + qnorm(0.975) * gSE))
        out[ok, 2L] <- lower + (upper - lower) * exp(-exp(g - qnorm(0.975) * gSE))
        zero <- is.finite(SE) & SE == 0 & est >= lower & est <= upper
        out[zero, ] <- est[zero]
        if (any(is.finite(SE) & !is.finite(out[, 1L]))) {
          warning("Some cloglog limits are undefined at/outside the bounds; reported as NA", call. = FALSE)
        }
      }
      out
    }
    res <- cbind(estimate = as.numeric(est), SE = SE_est, limits(est, SE_est, 0, tau))
    rownames(res) <- names(est)
    if (fixed.rules) {
      Cmat <- rbind(c(1, -1, 0), c(1, 0, -1))
      est2 <- as.numeric(Cmat %*% est)
      SE2 <- if (sum(good) >= 2L) sqrt(pmax(0, diag(Cmat %*% var(bres[good, , drop = FALSE]) %*% t(Cmat)))) else rep(NA_real_, 2L)
      res2 <- cbind(estimate = est2, limits(est2, SE2, -tau, tau))
      rownames(res2) <- c("V(dn) - V(1)", "V(dn) - V(-1)")
      raw <- res
      raw2 <- res2
      res <- round(res, 3)
      res2 <- round(res2, 3)
      attr(res, "raw") <- raw
      attr(res2, "raw") <- raw2
      res <- list(estimates = res, differences = res2, n.failed = nfail)
    } else {
      raw <- setNames(as.numeric(res[1L, ]), colnames(res))
      res <- round(raw, 3)
      attr(res, "raw") <- raw
      res <- list(estimates = res, n.failed = nfail)
    }
    res
  }

  msowl.fit <- function(lambda, jackknife) {
    X <- full$X
    A <- full$A
    Wt <- full$Wt
    B_i <- full$B_i
    pA <- full$pA
    fit <- wsvm_solve(X = X, A = A, wR = Wt, kernel = "linear", lambda = lambda)
    if (is_solver_error(fit) || any(!is.finite(c(fit$beta0, fit$beta)))) {
      res <- NA
      class(res) <- "error"
      return(res)
    }
    beta_opt <- c(fit$beta0, fit$beta)
    names(beta_opt) <- c("(constant)", feat)
    f_n <- as.numeric(fit$beta0 + X %*% fit$beta)
    matched <- as.integer(A == ifelse(f_n >= 0, 1L, -1L))
    V_dn <- mean(Wt * matched)
    D_stab <- mean(B_i * matched / pA)
    V_stab <- if (is.finite(V_dn) && is.finite(D_stab) && D_stab > 0) V_dn / D_stab else NA_real_
    res <- list(
      beta_opt = beta_opt, Value = V_dn, Value_stab = V_stab,
      Denom_stab = D_stab, fit = fit, call = formula, aux = aux,
      method = method, lambda = lambda, id = full$dat$id, A = A,
      X = X, xi = full$xi, B_i = B_i, pA = pA,
      propensity = full$pi_n, scores = f_n
    )
    if (jackknife) {
      f <- rep(NA_real_, nrow(X))
      if (verbose) pb <- txtProgressBar(min = 0, max = nrow(X), style = 3, width = 50)
      for (i in seq_len(nrow(X))) {
        fit1 <- wsvm_solve(
          X = X[-i, , drop = FALSE], A = A[-i], wR = Wt[-i],
          kernel = "linear", lambda = lambda
        )
        if (!is_solver_error(fit1) && all(is.finite(c(fit1$beta0, fit1$beta)))) {
          f[i] <- as.numeric(fit1$beta0 + X[i, , drop = FALSE] %*% fit1$beta)
        }
        if (verbose) setTxtProgressBar(pb, i)
      }
      if (verbose) close(pb)
      # One failed held-out fit invalidates the complete tuning criterion.
      matched <- as.integer(A == ifelse(f >= 0, 1L, -1L))
      vecVal <- Wt * matched
      V_jack <- if (all(is.finite(vecVal))) mean(vecVal) else NA_real_
      D_jack <- if (all(is.finite(f))) mean(B_i * matched / pA) else NA_real_
      res$Value_jack <- V_jack
      res$SD_jack <- if (all(is.finite(vecVal))) sd(vecVal) else NA_real_
      res$nMiss_jack <- sum(!is.finite(f))
      res$Value_stab_jack <- if (is.finite(D_jack) && D_jack > 0) V_jack / D_jack else NA_real_
      res$Denom_stab_jack <- D_jack
      res$scores_jack <- f
    }
    class(res) <- "msowl"
    res
  }

  if (length(lambda) == 1L) {
    lam <- lambda
    fit <- msowl.fit(lambda = lambda, jackknife = jackknife)
    if (is_solver_error(fit)) stop("SVM fitting failed")
    CV <- NULL
    if (jackknife && fit$nMiss_jack > 0L) warning("Some LOO fits failed; the LOO value is NA", call. = FALSE)
  } else {
    fits <- vector("list", length(lambda))
    V_jack <- SD_jack <- V_stab_jack <- D_stab_jack <- rep(NA_real_, length(lambda))
    nMiss_jack <- rep(NA_integer_, length(lambda))
    for (i in seq_along(lambda)) {
      if (verbose) message("lambda = ", lambda[i])
      fit <- msowl.fit(lambda = lambda[i], jackknife = TRUE)
      fits[[i]] <- fit
      if (!is_solver_error(fit)) {
        V_jack[i] <- fit$Value_jack
        SD_jack[i] <- fit$SD_jack
        nMiss_jack[i] <- fit$nMiss_jack
        V_stab_jack[i] <- fit$Value_stab_jack
        D_stab_jack[i] <- fit$Denom_stab_jack
      }
    }
    criterion <- if (stabilized) V_stab_jack else V_jack
    if (!any(is.finite(criterion))) stop("All lambda candidates have invalid LOO values")
    lam <- min(lambda[is.finite(criterion) & criterion == max(criterion, na.rm = TRUE)])
    selected <- which(lambda == lam)[1L]
    fit <- fits[[selected]]
    CV <- data.frame(
      lambda = lambda, V_jack = V_jack, SD_jack = SD_jack,
      nMiss_jack = nMiss_jack, Value_stab_jack = V_stab_jack,
      Denom_stab_jack = D_stab_jack, selected = seq_along(lambda) == selected
    )
  }
  # Report apparent and leave-one-out values separately.
  Val <- msowl.val(rule = fit)
  res <- list(fit = fit, Value = Val, opt.lambda = lam, CrossVal = CV, method = method)
  if (!is.null(fit$Value_jack)) {
    res$Value_jack <- setNames(if (stabilized) fit$Value_stab_jack else fit$Value_jack, "V_jk(dn)")
  }
  res$fit$terms <- rule.terms
  res$fit$xlevels <- rule.xlevels
  res$fit$contrasts <- rule.contrasts
  res$fit$features <- feat
  class(res) <- "msowl_result"
  res
}

