# Internal numerical helpers for multistate outcome-weighted learning.
wsvm_solve <- function(X, A, wR, kernel = "linear", sigma = 0.05, lambda = 1, ...) {
  X <- as.matrix(X)
  n <- nrow(X) # full n: cost = 1/(2 n lambda) matches the (1/n) sum in the objective
  w <- abs(wR)
  keep <- w > 0 # zero-weight rows contribute nothing to the objective

  ## Degenerate case: only one label carries weight -> constant rule
  if (length(unique(A[keep])) < 2) {
    model <- list(
      beta0 = if (any(keep)) unique(A[keep]) else 1,
      beta = matrix(0, ncol(X), 1), alpha1 = NULL
    )
    class(model) <- "linear"
    return(model)
  }

  if (ncol(X) == 0L) {
    model <- list(
      beta0 = if (sum(w[A == 1]) >= sum(w[A == -1])) 1 else -1,
      beta = matrix(numeric(), 0, 1), alpha1 = NULL
    )
    class(model) <- "linear"
    return(model)
  }

  fit <- tryCatch(
    WeightSVM::wsvm(
      x = X[keep, , drop = FALSE],
      y = factor(A[keep], levels = c(-1, 1)),
      weight = w[keep],
      type = "C-classification",
      kernel = if (kernel == "linear") "linear" else "radial",
      gamma = sigma, # kernlab rbfdot(sigma) == libsvm gamma
      cost = 1 / (2 * n * lambda),
      scale = FALSE
    ),
    error = function(er) er
  )
  if (inherits(fit, "error")) {
    model <- NA
    class(model) <- "wsvm function error"
    return(model)
  }

  ## libsvm labels +1 the class of the first training row it sees: align so f(x) > 0 <=> label "1"
  s <- if (fit$levels[fit$labels[1]] == "1") 1 else -1

  if (kernel == "linear") {
    beta <- s * as.numeric(t(fit$coefs) %*% fit$SV)
    beta0 <- s * (-fit$rho)
    ## self-check of the sign convention against libsvm's own predictions
    Xk <- X[keep, , drop = FALSE]
    pr <- as.character(predict(fit, Xk))
    if (mean((Xk %*% beta + beta0 > 0) == (pr == "1")) < 0.5) {
      beta <- -beta
      beta0 <- -beta0
      s <- -s
    }
    model <- list(beta0 = beta0, beta = matrix(beta, ncol = 1), alpha1 = s * as.numeric(fit$coefs))
    class(model) <- "linear"
  } else {
    model <- list(beta0 = s * (-fit$rho), sigma = sigma, Z = fit$SV, alpha1 = s * as.numeric(fit$coefs))
    class(model) <- "rbf"
  }
  model
}

is_solver_error <- function(f) !is.list(f) && grepl("error", paste(class(f), collapse = " "))


# Integrand for censoring-adjusted time in each state.
zeta_t <- function(t, data, w = c(0, 1, 0), fit, S, T, hazard = NULL) {
  events <- lapply(S, function(s) {
    if (s %in% T) {
      data$s2 == s & data$t2 <= t
    } else {
      data$s1 == s & data$t1 <= t & data$t2 > t
    }
  })
  event <- as.numeric(do.call(cbind, events) %*% w)
  if (is.null(fit)) {
    return(event)
  }
  if (is.null(hazard)) hazard <- basehaz(fit, centered = FALSE)
  Tt <- ifelse(data$s2 %in% T, pmin(data$t2, t), t)
  active <- which(event != 0)
  res <- numeric(nrow(data))
  # Zero hazard before the first jump; do not exponentiate inactive rows.
  h0 <- c(0, hazard$hazard)[findInterval(Tt[active], hazard$time) + 1L]
  bz <- if (is.null(data$bz)) rep(0, nrow(data)) else data$bz
  res[active] <- event[active] * exp(h0 * exp(bz[active]))
  res
}

