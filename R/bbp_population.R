#' Population Spectrum Estimated from a Sample Spectrum
#'
#' Replaces the eigenvalues above the Marchenko--Pastur edge by population
#' estimates. It inverts the map of Baik, Ben Arous and Peche over a flat bulk
#' whose level is fixed by \eqn{\mathrm{tr}\,C = p}{tr C = p}.
#'
#' @param lambda Sample eigenvalues of a correlation matrix, sorted decreasingly.
#' @param n Number of observations.
#' @param p Number of variables.
#'
#' @return A numeric vector of the same length as `lambda`: the population
#'   spikes followed by the bulk level.
#' @references Baik, J., Ben Arous, G. and Peche, S. (2005). Phase transition of
#'   the largest eigenvalue for nonnull complex sample covariance matrices.
#'   *Ann. Probab.* 33, 1643--1697. \doi{10.1214/009117905000000233}
#' @export
#'
#' @examples
#' set.seed(1)
#' x <- matrix(rnorm(400 * 50), 400) %*% diag(c(4, 3, rep(1, 48)))
#' lambda <- eigen(cor(x), only.values = TRUE)$values
#' head(bbp_population(lambda, n = 400, p = 50))
bbp_population <- function(lambda, n, p) {
  stopifnot(is.numeric(lambda), n > 0, p > 0)
  g <- p / n
  s <- sum(lambda > .mp_edge(p, n))
  if (s == 0) return(rep(1, length(lambda)))
  b <- 1
  for (it in 1:200) {
    cc <- lambda[1:s] + b - g * b
    ell <- (cc + sqrt(pmax(cc^2 - 4 * lambda[1:s] * b, 0))) / 2
    b <- (p - sum(ell)) / (p - s)
  }
  c(ell, rep(b, length(lambda) - s))
}
