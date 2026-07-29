#' @keywords internal
#' @useDynLib RDS2, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom stats setNames coef weights var median quantile approx
#' @importFrom stats confint sd qnorm
#' @importFrom rlang .data .env enquo
"_PACKAGE"
