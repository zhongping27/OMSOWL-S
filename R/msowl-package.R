#' Multistate outcome-weighted learning
#'
#' Fits linear treatment rules using MSOWL, OMSOWL, or stabilized OMSOWL
#' (OMSOWL-s) for right-censored multistate outcomes.
#'
#' @details
#' Use [ms()] to specify the response and [msowl()], [omsowl()], or
#' [omsowl_s()] to fit a treatment rule. MSOWL and OMSOWL report raw values;
#' OMSOWL-s reports stabilized values.
#' Use [stats::predict()] to obtain treatment recommendations.
#'
#' @importFrom stats .getXlevels as.formula binomial coef complete.cases
#'   delete.response fitted formula glm model.frame model.matrix
#'   na.fail predict qnorm sd setNames terms var
#' @importFrom survival Surv basehaz coxph coxph.control
#' @importFrom utils txtProgressBar setTxtProgressBar
#' @keywords internal
"_PACKAGE"
