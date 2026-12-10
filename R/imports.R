#' @useDynLib dnapath
NULL

#' @importFrom tibble tibble
#' @importFrom Rdpack reprompt
#' @importFrom stats approx cov2cor cor density dnorm median
#' @importFrom utils combn head tail
#' @importFrom graphics par plot
#' @importFrom grDevices rgb adjustcolor
#' @importFrom Rcpp evalCpp
NULL

# `.data` is the pronoun used inside ggplot2::aes() in plot_pair().
utils::globalVariables(".data")
