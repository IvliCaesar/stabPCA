#' Matrix of Predicted Squared Overlaps (Markov Chain of Eigenvector Mass)
#'
#' Predicts the whole matrix of expected squared overlaps
#' \eqn{E\langle\hat v_k^{(1)}, \hat v_j^{(2)}\rangle^2}{E <v_k(1), v_j(2)>^2} between the
#' eigenvectors of two samples, including the mixing of close components and
#' the subspaces they span. In a Brownian model of the fluctuation, the mass of
#' an eigenvector on the population directions moves among the indices as a
#' continuous-time Markov chain with rates given by the terms of Anderson's
#' index; the matrix of squared overlaps is its transition matrix
#' \eqn{e^{R}}{exp(R)}, with rates
#' \eqn{\kappa\lambda_j\lambda_l/(\lambda_j - \lambda_l)^2}{kappa lambda_j lambda_l / (lambda_j - lambda_l)^2},
#' \eqn{\kappa = 1/n_1 + 1/n_2 - 2r/(n_1n_2)}{kappa = 1/n1 + 1/n2 - 2r/(n1 n2)}.
#' Its diagonal agrees with [expected_overlap()] to first order, and it stays
#' meaningful when the first-order formula becomes negative.
#'
#' @param eigenvalues Numeric vector of eigenvalues, sorted decreasingly (all of
#'   them: the bulk enters the chain).
#' @param n1,n2 Sizes of the two samples; `n2 = Inf` compares with the population.
#' @param r Number of observations the two samples share. Default: 0.
#' @param k_max Number of leading components returned. Default: 10.
#'
#' @return A `k_max` by `k_max` matrix of predicted squared overlaps; entry
#'   `[k, j]` is the expected squared overlap between the `k`-th component of
#'   the first sample and the `j`-th of the second. The predicted overlap of the
#'   subspace of components `G` is `sum(M[G, G]) / length(G)`.
#' @references Bourgade, P. and Yau, H.-T. (2017). The eigenvector moment flow
#'   and local quantum unique ergodicity. *Comm. Math. Phys.* 350, 231--278.
#'   \doi{10.1007/s00220-016-2627-6}
#' @seealso [expected_overlap()], [stabPCA()].
#' @export
#'
#' @examples
#' lambda <- c(20, 10, 9.6, 5, rep(1, 46))
#' M <- markov_overlaps(lambda, n1 = 250, n2 = 250, k_max = 4)
#' round(M, 3)
#' sum(M[2:3, 2:3]) / 2          # the plane of the close pair
markov_overlaps <- function(eigenvalues, n1, n2 = Inf, r = 0, k_max = 10) {
  stopifnot(is.numeric(eigenvalues), length(eigenvalues) >= 2, n1 > 0, n2 > 0, r >= 0, r <= min(n1, n2))
  lam <- pmax(eigenvalues, 1e-12)
  p <- length(lam)
  k_max <- max(1, min(k_max, p))
  kappa <- 1 / n1 + 1 / n2 - 2 * r / (n1 * n2)
  G <- outer(lam, lam, `-`)^2
  diag(G) <- Inf
  R <- pmin(kappa * outer(lam, lam) / G, 1e6)
  diag(R) <- 0
  L <- R - diag(rowSums(R))
  e <- eigen(L, symmetric = TRUE)
  P <- e$vectors %*% (exp(e$values) * t(e$vectors))
  P[seq_len(k_max), seq_len(k_max), drop = FALSE]
}
