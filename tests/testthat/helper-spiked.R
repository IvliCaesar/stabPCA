# Gaussian data with a given population spectrum in a random basis.
spiked <- function(n, ell, seed) {
  set.seed(seed)
  p <- length(ell)
  Q <- qr.Q(qr(matrix(rnorm(p * p), p)))
  matrix(rnorm(n * p), n) %*% (t(Q) * sqrt(ell))
}
