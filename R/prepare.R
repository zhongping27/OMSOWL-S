# Internal model-entry checks and preparation. Called once per msowl() fit,
# before nuisance models, lambda tuning, or bootstrap evaluation.
.msowl_prepare <- function(formula, id, w = c(0, 1, 0), tau = 3, aux = NULL, data,
                  lambda = 1, jackknife = FALSE, fixed.rules = FALSE,
                  SE = TRUE, nboot = 100, trim = NULL, cloglog = FALSE,
                  method = NULL, censoring_formula = NULL,
                  state_space = NULL, absorbing_states = NULL,
                  verbose = interactive()) {
  if (is.null(method)) method <- if (is.null(aux)) "msowl" else "omsowl"
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
    !tolower(method) %in% c("msowl", "omsowl", "omsowl-s")) {
    stop("method must be 'msowl', 'omsowl', or 'omsowl-s'")
  }
  method <- tolower(method)
  stabilized <- method == "omsowl-s"
  if (method == "msowl") aux <- NULL
  if (method != "msowl" && (!inherits(aux, "formula") || length(aux) != 2L)) {
    stop("OMSOWL and OMSOWL-s require aux, e.g. aux = ~ age + sex")
  }
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    stop("Supply a two-sided formula with an ms() response")
  }
  if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data))) {
    stop("data must be a nonempty data frame with unique column names")
  }
  if (!is.character(id) || length(id) != 1L || is.na(id) || !id %in% names(data)) {
    stop("id must name the patient ID column")
  }
  if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau <= 0) {
    stop("tau must be a positive finite number")
  }
  if (!is.numeric(w) || !length(w) || any(!is.finite(w)) || any(w < 0 | w > 1)) {
    stop("w must contain state utilities between 0 and 1")
  }
  if (!is.numeric(lambda) || !length(lambda) || any(!is.finite(lambda)) || any(lambda <= 0)) {
    stop("lambda must contain positive finite values")
  }
  if (!is.null(trim) && (!is.numeric(trim) || length(trim) != 1L ||
    !is.finite(trim) || trim < 0 || trim > 0.5)) {
    stop("trim must be NULL or one number between 0 and 0.5")
  }
  flags <- list(jackknife, fixed.rules, SE, cloglog, verbose)
  if (!all(vapply(flags, function(x) is.logical(x) && length(x) == 1L && !is.na(x), logical(1)))) {
    stop("jackknife, fixed.rules, SE, cloglog, and verbose must be TRUE or FALSE")
  }
  if (SE && (!is.numeric(nboot) || length(nboot) != 1L || !is.finite(nboot) ||
    nboot < 2 || nboot != floor(nboot))) {
    stop("nboot must be an integer >= 2")
  }

  # Resolve rule terms against the original columns, before adding internal a.
  # Evaluate only the response on interval rows. Baseline transformations and
  # model matrices are constructed once, on one row per patient below.
  rule.formula <- formula(delete.response(terms(formula, data = data)))
  msout <- eval(formula[[2L]], data, environment(formula))
  if (!inherits(msout, "msdat")) stop("The response must be ms(t1, t2, s1, s2, a)")
  if (nrow(msout) != nrow(data)) stop("The ms() response must have one row per data row")
  ids <- data[[id]]
  if (anyNA(ids)) stop("Patient IDs cannot be missing")
  ord <- order(ids, msout[, "t1"])
  ids <- ids[ord]
  msout <- msout[ord, , drop = FALSE]
  starts <- !duplicated(ids)
  first <- which(starts)
  subject <- cumsum(starts)
  t1 <- msout[, "t1"]
  t2 <- msout[, "t2"]
  s1 <- msout[, "s1"]
  s2 <- msout[, "s2"]
  a <- msout[, "a"]
  n <- length(first)
  if (n < 2L || length(unique(a[first])) != 2L) {
    stop("At least two patients and both treatment arms are required")
  }
  if (any(t1[first] != 0)) stop("Each patient must start at t1 = 0")
  if (any(a != a[first][subject])) {
    stop("Treatment must be constant within each patient")
  }
  joins <- which(!starts)
  if (length(joins) && (any(t1[joins] != t2[joins - 1L]) ||
    any(s1[joins] != s2[joins - 1L]))) {
    stop("Within a patient, intervals must be contiguous and adjacent states must agree")
  }
  observed.starts <- unique(s1)
  observed.states <- union(observed.starts, unique(s2))
  S <- if (is.null(state_space)) sort(observed.states) else state_space
  if (!is.numeric(S) || !length(S) || any(!is.finite(S)) || anyDuplicated(S) ||
    any(!observed.states %in% S) || length(w) != length(S)) {
    stop("state_space must contain all observed states, with one corresponding entry in w")
  }
  T <- if (is.null(absorbing_states)) S[!S %in% observed.starts] else absorbing_states
  if (!is.numeric(T) || any(!is.finite(T)) || anyDuplicated(T) || any(!T %in% S)) {
    stop("absorbing_states must be a numeric subset of state_space")
  }
  if (any(observed.starts %in% T)) stop("Absorbing states must appear only as terminal s2 values")
  last <- c(first[-1L] - 1L, nrow(msout))
  if (any(t2[last] < tau & s1[last] != s2[last] & !s2[last] %in% T)) {
    stop("A history ends at a nonabsorbing transition before tau")
  }
  if ("a" %in% names(data) &&
    (!is.numeric(data$a) || anyNA(data$a) || any(data$a[ord] != a))) {
    stop("Column 'a' is reserved for the treatment supplied to ms(); rename the other covariate")
  }
  if (is.null(censoring_formula)) {
    censoring_formula <- if (method == "msowl") {
      ~1
    } else {
      as.formula(paste("~ as.factor(a) +", paste(deparse(aux[[2L]]), collapse = " "), "+ 1"),
        env = environment(aux)
      )
    }
  }
  if (!inherits(censoring_formula, "formula") || length(censoring_formula) != 2L) {
    stop("censoring_formula must be a one-sided formula")
  }
  specials <- c(
    "offset", "strata", "cluster", "tt", "frailty", "frailty.gamma",
    "frailty.gaussian", "frailty.t", "ridge", "pspline"
  )
  if (any(all.names(censoring_formula) %in% specials) ||
    "offset" %in% all.names(rule.formula) || "offset" %in% all.names(aux)) {
    stop("Offsets and Cox special terms are not supported; use ordinary baseline predictors")
  }
  used <- intersect(unique(c(all.vars(rule.formula), all.vars(aux), all.vars(censoring_formula))), names(data))
  # Map each original row to its patient's baseline row once. This avoids
  # sorting/copying the complete data frame or reordering every covariate.
  baseline.rows <- ord[first]
  representative <- integer(nrow(data))
  representative[ord] <- baseline.rows[subject]
  for (nm in used) {
    values <- data[[nm]]
    if (anyNA(values) || any(values != values[representative])) {
      stop("Covariate '", nm, "' must be nonmissing and constant within each patient")
    }
  }
  # Explicit formulas need only their referenced columns. Retain the original
  # baseline columns for dot formulas in nuisance models.
  baseline.columns <- if ("." %in% c(all.names(aux), all.names(censoring_formula))) names(data) else used
  baseline <- data[baseline.rows, baseline.columns, drop = FALSE]
  baseline$a <- a[first]
  rule.frame <- model.frame(rule.formula, baseline, na.action = na.fail)
  rule.terms <- terms(rule.frame)
  X <- model.matrix(rule.terms, rule.frame)
  rule.contrasts <- attr(X, "contrasts")
  rule.xlevels <- .getXlevels(rule.terms, rule.frame)
  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  feat <- colnames(X)
  P <- if (is.null(aux)) matrix(1, n, 1L) else model.matrix(aux, model.frame(aux, baseline, na.action = na.fail))
  C <- model.matrix(censoring_formula, model.frame(censoring_formula, baseline, na.action = na.fail))
  C <- C[, colnames(C) != "(Intercept)", drop = FALSE]
  if (!ncol(P) || !all(is.finite(X)) || !all(is.finite(P)) || !all(is.finite(C))) {
    stop("Invalid predictor or nuisance model matrix")
  }
  x.names <- paste0(".x", seq_len(ncol(X)))
  p.names <- paste0(".p", seq_len(ncol(P)))
  c.names <- paste0(".c", seq_len(ncol(C)))
  if (!ncol(X)) x.names <- character()
  if (!ncol(C)) c.names <- character()
  # Check complete histories above; expand the baseline design only for rows
  # used by the model. Preserve the original row labels after truncation.
  keep <- t1 < tau
  # Attach model.response() labels after vector checks, so temporary response
  # columns do not each carry a copy of a potentially large rowname vector.
  if (is.null(rownames(msout))) rownames(msout) <- rownames(data)[ord]
  data <- data.frame(id = ids, unclass(msout), check.names = FALSE)
  data <- data[keep, , drop = FALSE]
  design <- cbind(X, P, C)
  colnames(design) <- c(x.names, p.names, c.names)
  data <- cbind(data, as.data.frame(design[subject[keep], , drop = FALSE]))
  after.tau <- data$t2 > tau
  data$t2[after.tau] <- tau
  data$s2[after.tau] <- data$s1[after.tau]

  list(
    data = data, method = method, stabilized = stabilized, aux = aux,
    S = S, T = T, feat = feat, x.names = x.names,
    p.names = p.names, c.names = c.names, n = n,
    rule.terms = rule.terms, rule.xlevels = rule.xlevels,
    rule.contrasts = rule.contrasts, censoring_formula = censoring_formula
  )
}
