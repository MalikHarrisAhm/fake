
#' Sampling coefficients from a binary matrix
#'
#' Draws one coefficient for each nonzero entry of \code{theta}: a magnitude in
#' \code{beta_abs} and a sign in \code{beta_sign}, as
#' \code{\link{SimulateRegression}} does.
#'
#' @inheritParams SimulateRegression
#' @param theta binary matrix of true predictors.
#'
#' @return A matrix of the same size as \code{theta}.
#'
#' @keywords internal
SampleCoefficients <- function(theta, beta_abs = c(0.1, 1), beta_sign = c(-1, 1), continuous = TRUE) {
  beta <- theta
  if (continuous) {
    beta <- beta * matrix(stats::runif(n = nrow(beta) * ncol(beta), min = min(beta_abs), max = max(beta_abs)),
      nrow = nrow(beta), ncol = ncol(beta)
    )
  } else {
    beta <- beta * matrix(base::sample(beta_abs, size = nrow(beta) * ncol(beta), replace = TRUE),
      nrow = nrow(beta), ncol = ncol(beta)
    )
  }
  beta <- beta * matrix(base::sample(beta_sign, size = nrow(beta) * ncol(beta), replace = TRUE),
    nrow = nrow(beta), ncol = ncol(beta)
  )
  return(beta)
}
