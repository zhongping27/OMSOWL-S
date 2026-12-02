#' Multistate outcome-weighted learning
#'
#' Fits linear treatment rules using MSOWL, OMSOWL, or stabilized OMSOWL
#' (OMSOWL-s). The implementation is packaged from `msowl_1122.R`.
#'
#' @details
#' Start with [ms()] and [msowl()]; data are checked automatically when fitting.
#' The [omsowl()]
#' and [omsowl_s()] functions select the corresponding observational method.
#' Use [stats::predict()] to obtain treatment recommendations.
#'
#' @importFrom stats .getXlevels as.formula binomial coef complete.cases
#'   delete.response fitted formula glm model.frame model.matrix
#'   na.fail predict qnorm sd setNames terms var
#' @importFrom survival Surv basehaz coxph coxph.control
#' @importFrom utils txtProgressBar setTxtProgressBar
#' @keywords internal
"_PACKAGE"
