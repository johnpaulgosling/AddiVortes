#' @title Fitting function
#'
#' @description A function that calculates the squared difference between sigma
#' squared hat and the inverse gamma function.
#'
#' @param lambda The lambda value.
#' @param sigmaQuantile The residual-variance prior quantile.
#' @param sigmaDf The residual-variance prior degrees of freedom.
#' @param sigmaSquaredHat The sigma squared hat value.
#'
#' @return The squared difference between sigma squared hat and the inverse
#' gamma function.
#'
#' @keywords internal
#' @noRd
#'
fittingFunction <- function(lambda,
                            sigmaQuantile,
                            sigmaDf,
                            sigmaSquaredHat) {
  inv_gamma_q <- 1 / stats::qgamma(
    sigmaQuantile,
    shape = sigmaDf / 2,
    rate = sigmaDf * lambda / 2,
    lower.tail = FALSE
  )
  return((sigmaSquaredHat - inv_gamma_q)^2)
}
