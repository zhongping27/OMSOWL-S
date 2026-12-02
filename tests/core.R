library(msowl)

# All tests use an artificial dataset and short runs.
dat <- read.csv(system.file("extdata", "msowl_example.csv", package = "msowl"))
form <- ms(t1, t2, s1, s2, A) ~ Z1 + Z2
args <- list(formula = form, id = "id", data = dat, tau = 3,
  w = c(0, 1, 0), aux = ~ Z1 + Z2, lambda = 0.1, SE = FALSE,
  censoring_formula = ~ as.factor(a) + Z1 + Z2,
  state_space = c(1, 2, 3), absorbing_states = 3, verbose = FALSE)

# Imports resolve without attaching dependencies to the user's search path.
stopifnot(!"package:survival" %in% search(),
  !"package:WeightSVM" %in% search())

# Validation is automatic; there is no separate public validator.
stopifnot(!"validate_msowl_data" %in% getNamespaceExports("msowl"))

marginal <- do.call(msowl, c(args, list(method = "msowl")))
ordinary <- do.call(omsowl, args)
stabilized <- do.call(omsowl_s, args)
direct <- do.call(msowl, c(args, list(method = "omsowl-s")))
stopifnot(length(direct$fit$id) == 60L)

# Stabilization changes evaluation, not the SVM at a fixed penalty.
stopifnot(isTRUE(all.equal(ordinary$fit$beta_opt, stabilized$fit$beta_opt)),
  identical(predict(ordinary), predict(stabilized)),
  isTRUE(all.equal(direct$fit$beta_opt, stabilized$fit$beta_opt)),
  isTRUE(all.equal(direct$Value, stabilized$Value)),
  abs(unname(ordinary$Value[1]) - ordinary$fit$Value) < 1e-10,
  abs(unname(stabilized$Value[1]) - stabilized$fit$Value_stab) < 1e-10)

# Public estimates follow the selected method, including constant-treatment rules.
check_values <- function(result, fixed.rules = FALSE) {
  z <- result$fit
  matched <- matrix(z$A == predict(result), ncol = 1L)
  if (fixed.rules) matched <- cbind(matched, z$A == 1, z$A == -1)
  expected <- colMeans(matched * (z$xi / z$pA))
  if (result$method == "omsowl-s") {
    expected <- expected / colMeans(matched * (z$B_i / z$pA))
  }
  stopifnot(is.null(attr(result$Value, "point.values")))
  if (is.list(result$Value)) {
    full_precision <- attr(result$Value$estimates, "raw")
    observed <- if (is.matrix(full_precision)) full_precision[, "estimate"] else
      full_precision["estimate"]
    if (fixed.rules) {
      contrasts <- attr(result$Value$differences, "raw")[, "estimate"]
      stopifnot(max(abs(contrasts - (expected[1L] - expected[-1L]))) < 1e-10)
    }
  } else {
    observed <- result$Value
  }
  stopifnot(max(abs(observed - expected)) < 1e-10)
}

# Printing labels the estimator and leaves the stored result unchanged.
check_print <- function(result) {
  before <- serialize(result, NULL)
  output <- capture.output(printed <- withVisible(print(result)))
  label <- if (result$method == "omsowl-s") "Stabilized value:" else "Raw value:"
  other <- if (result$method == "omsowl-s") "Raw value:" else "Stabilized value:"
  stopifnot(any(grepl(label, output, fixed = TRUE)),
    !any(grepl(other, output, fixed = TRUE)),
    !any(grepl("point.values|Value_stab|Denom_stab|attr\\(", output)),
    !printed$visible, identical(printed$value, result),
    identical(before, serialize(result, NULL)))
  if (!is.null(result$Value_jack)) {
    stopifnot(any(grepl(paste("Leave-one-out", tolower(label)), output, fixed = TRUE)))
  }
}
for (result in list(marginal, ordinary, stabilized)) {
  check_values(result)
  check_print(result)
}

# Predict from baseline rows with no outcomes or treatment column.
baseline <- dat[!duplicated(dat$id), c("Z1", "Z2")]
stopifnot(isTRUE(all.equal(unname(predict(stabilized, baseline, type = "link")),
  unname(predict(stabilized, type = "link")))))

# Preserve factor levels and transformations when constructing new matrices.
dat$Group <- factor(dat$Z2, labels = c("first", "second"))
factor_fit <- msowl(ms(t1, t2, s1, s2, A) ~ I(Z1^2) + Group,
  id = "id", data = dat, method = "msowl", lambda = 0.1, SE = FALSE,
  state_space = c(1, 2, 3), absorbing_states = 3, verbose = FALSE)
new_factor <- dat[!duplicated(dat$id), c("Z1", "Group")]
stopifnot(isTRUE(all.equal(unname(predict(factor_fit, new_factor, type = "link")),
  unname(predict(factor_fit, type = "link")))))

# Fully observed trajectories span tau, including the absorbing-state tail.
complete <- dat
last <- !duplicated(complete$id, fromLast = TRUE)
censored <- last & complete$s1 == complete$s2 & complete$t2 < 3
complete$t2[censored] <- 3
unit <- omsowl_s(ms(t1, t2, s1, s2, A) ~ Z1 + Z2,
  id = "id", data = complete, aux = ~ Z1 + Z2, w = c(1, 1, 1), tau = 3,
  SE = FALSE, state_space = c(1, 2, 3), absorbing_states = 3, verbose = FALSE)
stopifnot(max(abs(unit$fit$B_i - 1)) < 1e-10,
  abs(unname(unit$Value[1]) - 3) < 1e-10)

# Invalid input stops at the model entry, before nuisance fitting or tuning.
expect_input_error <- function(bad, message) {
  bad_args <- args
  bad_args$data <- bad
  bad_args$lambda <- c(0.01, 0.1)
  bad_args$SE <- TRUE
  bad_args$nboot <- 6
  error <- tryCatch({do.call(msowl, bad_args); NULL}, error = identity)
  stopifnot(inherits(error, "error"),
    grepl(message, conditionMessage(error), fixed = TRUE))
}
invalid <- dat
invalid$t1[2] <- invalid$t1[2] + 0.01
expect_input_error(invalid, "intervals must be contiguous")
invalid <- dat
invalid$A[2] <- -invalid$A[2]
expect_input_error(invalid, "Treatment must be constant")
invalid <- dat
invalid$Z1[2] <- invalid$Z1[2] + 0.01
expect_input_error(invalid, "Covariate 'Z1' must be nonmissing and constant")
invalid <- dat
invalid$Z1[2] <- NA_real_
expect_input_error(invalid, "Covariate 'Z1' must be nonmissing and constant")
invalid <- dat
invalid$id[2] <- NA
expect_input_error(invalid, "Patient IDs cannot be missing")
invalid <- dat
invalid$t2[2] <- Inf
expect_input_error(invalid, "finite numeric vectors")
invalid <- dat
invalid$A[2] <- 0
expect_input_error(invalid, "Treatment a must be -1 or +1")
invalid <- dat
invalid$s1[2] <- 1
expect_input_error(invalid, "adjacent states must agree")

# Complete histories are validated, including rows later discarded at tau.
invalid <- dat
invalid$t1 <- invalid$t1 * 4
invalid$t2 <- invalid$t2 * 4
after_tau <- which(invalid$t1 >= 3)
stopifnot(length(after_tau) > 0L)
invalid$Z1[after_tau[1L]] <- NA_real_
expect_input_error(invalid, "Covariate 'Z1' must be nonmissing and constant")

# Irrelevant columns can contain NA, and input row order does not affect fits.
shuffled <- dat[rev(seq_len(nrow(dat))), ]
shuffled$unused <- NA_real_
shuffled_args <- args
shuffled_args$data <- shuffled
shuffled_fit <- do.call(omsowl_s, shuffled_args)
stopifnot(isTRUE(all.equal(stabilized$fit$beta_opt, shuffled_fit$fit$beta_opt)),
  isTRUE(all.equal(stabilized$Value, shuffled_fit$Value)))

# A two-value grid selects the method-specific LOO criterion.
tune_args <- args
tune_args$lambda <- c(0.01, 0.1)
# Instrument a predictor to verify one evaluation on baseline rows, even
# when tuning many SVMs. The same assertion below covers bootstrap reuse.
transform_calls <- integer()
count_transform <- function(x) {
  transform_calls <<- c(transform_calls, length(x))
  x
}
tune_args$formula <- ms(t1, t2, s1, s2, A) ~ count_transform(Z1) + Z2
tuned <- do.call(omsowl_s, tune_args)
stopifnot(identical(transform_calls, 60L))
cv <- tuned$CrossVal
expected <- min(cv$lambda[is.finite(cv$Value_stab_jack) &
  cv$Value_stab_jack == max(cv$Value_stab_jack, na.rm = TRUE)])
stopifnot(tuned$opt.lambda == expected, sum(cv$selected) == 1)
check_print(tuned)
for (method in c("msowl", "omsowl")) {
  raw_tuned <- do.call(msowl, c(tune_args, list(method = method)))
  cv <- raw_tuned$CrossVal
  expected <- min(cv$lambda[is.finite(cv$V_jack) & cv$V_jack == max(cv$V_jack, na.rm = TRUE)])
  stopifnot(raw_tuned$opt.lambda == expected, sum(cv$selected) == 1,
    abs(unname(raw_tuned$Value_jack) - raw_tuned$fit$Value_jack) < 1e-10)
  check_values(raw_tuned)
  check_print(raw_tuned)
}

# A short bootstrap exercises clustered resampling and the public result shape.
boot_args <- args
boot_args$SE <- TRUE
boot_args$nboot <- 6
boot_args$fixed.rules <- TRUE
boot_args$formula <- tune_args$formula
transform_calls <- integer()
set.seed(1122)
boot <- do.call(omsowl_s, boot_args)
stopifnot(identical(transform_calls, 60L))
stopifnot(is.list(boot$Value), nrow(boot$Value$estimates) == 3,
  nrow(boot$Value$differences) == 2, boot$Value$n.failed < 6,
  all(is.finite(attr(boot$Value$estimates, "raw"))))
check_values(boot, fixed.rules = TRUE)
check_print(boot)
for (method in c("msowl", "omsowl")) {
  set.seed(1122)
  raw_boot <- do.call(msowl, c(boot_args, list(method = method)))
  check_values(raw_boot, fixed.rules = TRUE)
  check_print(raw_boot)
}
