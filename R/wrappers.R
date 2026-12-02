#' Observational multistate outcome-weighted learning
#'
#' Fits a linear individualized treatment rule using a logistic propensity
#' model. `omsowl()` reports raw values; `omsowl_s()` reports stabilized
#' values. See [msowl()] for model specifications and inference.
#'
#' @inheritParams msowl
#' @param ... Other named arguments passed to [msowl()], such as `lambda`,
#'   `SE`, `nboot`, `censoring_formula`, `state_space`, and `absorbing_states`.
#'   Do not supply `method`: it is fixed by the wrapper.
#' @return An object of class `msowl_result`; see [msowl()].
#' @seealso [msowl()]
#' @examples
#' dat <- read.csv(system.file("extdata", "msowl_example.csv", package = "msowl"))
#'
#' # OMSOWL: raw value
#' fit_omsowl <- omsowl(
#'   ms(t1, t2, s1, s2, A) ~ Z1 + Z2,
#'   id = "id", data = dat,
#'   w = c(0, 1, 0), tau = 3,
#'   aux = ~ Z1 + Z2,
#'   state_space = c(1, 2, 3), absorbing_states = 3,
#'   censoring_formula = ~ as.factor(a) + Z1 + Z2,
#'   lambda = 0.1,
#'   SE = FALSE, verbose = FALSE
#' )
#' fit_omsowl
#' fit_omsowl$Value
#'
#' # OMSOWL-s: stabilized value
#' fit_omsowl_s <- omsowl_s(
#'   ms(t1, t2, s1, s2, A) ~ Z1 + Z2,
#'   id = "id", data = dat,
#'   w = c(0, 1, 0), tau = 3,
#'   aux = ~ Z1 + Z2,
#'   state_space = c(1, 2, 3), absorbing_states = 3,
#'   censoring_formula = ~ as.factor(a) + Z1 + Z2,
#'   lambda = 0.1,
#'   SE = FALSE, verbose = FALSE
#' )
#' fit_omsowl_s
#' fit_omsowl_s$Value
#' @export
omsowl <- function(formula, id, w = c(0, 1, 0), tau = 3, aux, data, ...) {
  msowl(formula = formula, id = id, w = w, tau = tau, aux = aux,
    data = data, method = "omsowl", ...)
}

#' @rdname omsowl
#' @export
omsowl_s <- function(formula, id, w = c(0, 1, 0), tau = 3, aux, data, ...) {
  msowl(formula = formula, id = id, w = w, tau = tau, aux = aux,
    data = data, method = "omsowl-s", ...)
}
