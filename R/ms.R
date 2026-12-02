#' Construct a multistate response
#'
#' Combines interval start/end times, state labels, and treatment into the
#' response used by [msowl()].
#'
#' @param t1,t2 Finite numeric start and end times. Require `0 <= t1 < t2`.
#' @param s1,s2 Numeric state labels at the start and end of each interval.
#' @param a Numeric treatment coded as `-1` or `1`.
#' @details
#' Each patient starts at time zero. Adjacent intervals must be contiguous,
#' and the preceding `s2` must equal the following `s1`. Treatment and all
#' baseline covariates are constant within a patient. A final interval with
#' `s1 == s2` before `tau` denotes right censoring; at `tau` it denotes
#' administrative follow-up. An absorbing state appears only as a terminal
#' `s2`, with no additional absorbing-state interval.
#'
#' `ms()` checks vector lengths, finiteness, time ordering, and treatment
#' coding. [msowl()] automatically checks complete histories before fitting.
#' @return A numeric matrix with columns `t1`, `t2`, `s1`, `s2`, and `a`,
#'   and class `c("msdat", "matrix", "array")`.
#' @examples
#' ms(t1 = c(0, 1), t2 = c(1, 3), s1 = c(1, 2),
#'    s2 = c(2, 2), a = c(1, 1))
#' @export
ms <- function(t1, t2, s1, s2, a) {
  if (missing(t1) || missing(t2) || missing(s1) || missing(s2) || missing(a)) {
    stop("Supply t1, t2, s1, s2, and a")
  }
  values <- list(t1, t2, s1, s2, a)
  if (!length(t1) || length(unique(lengths(values))) != 1L ||
    !all(vapply(values, function(x) is.numeric(x) && all(is.finite(x)), logical(1)))) {
    stop("ms() requires equally sized, finite numeric vectors")
  }
  if (any(t1 < 0 | t1 >= t2)) stop("Require 0 <= t1 < t2")
  if (any(!a %in% c(-1, 1))) stop("Treatment a must be -1 or +1")
  msdat <- cbind(t1 = t1, t2 = t2, s1 = s1, s2 = s2, a = a)
  class(msdat) <- c("msdat", "matrix", "array")
  msdat
}

