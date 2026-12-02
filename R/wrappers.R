#' Observational multistate outcome-weighted learning
#'
#' Convenience interfaces to [msowl()] with the method fixed to OMSOWL or
#' stabilized OMSOWL (OMSOWL-s). The returned objects and all other arguments
#' are identical to those from `msowl()`.
#'
#' @inheritParams msowl
#' @param ... Other named arguments passed to [msowl()], such as `lambda`,
#'   `SE`, `nboot`, `censoring_formula`, `state_space`, and `absorbing_states`.
#'   Do not supply `method`: it is fixed by the wrapper.
#' @return An object of class `msowl_result`; see [msowl()].
#' @seealso [msowl()]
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
