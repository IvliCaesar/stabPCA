#' Anderson's Index of a Sample Eigenvector
#'
#' Computes the variance of the fluctuation of the leading sample eigenvectors,
#' \deqn{A_k(m) = \frac{1}{m}\sum_{l \neq k}\frac{\lambda_k\lambda_l}{(\lambda_k - \lambda_l)^2},}{A_k(m) = (1/m) sum_{l != k} lambda_k lambda_l / (lambda_k - lambda_l)^2,}
#' a sum of inverse squared eigenvalue gaps (Anderson, 1963).
#'
#' @param eigenvalues Numeric vector of eigenvalues, sorted decreasingly (for
#'   example from `sigPCA::compute_eigenvalues()`).
#' @param m Number of observations of the sample whose eigenvectors are considered.
#' @param k_max Number of leading components. Default: all but the last.
#'
#' @return A numeric vector of length `k_max` with \eqn{A_k(m)}.
#' @references Anderson, T. W. (1963). Asymptotic theory for principal component
#'   analysis. *Ann. Math. Statist.* 34, 122--148. \doi{10.1214/aoms/1177704248}
#' @export
#'
#' @examples
#' lambda <- c(20, 10, 9.5, rep(1, 47))
#' anderson_index(lambda, m = 250, k_max = 3)
anderson_index <- function(eigenvalues, m, k_max = length(eigenvalues) - 1) {
  stopifnot(is.numeric(eigenvalues), length(eigenvalues) >= 2, m > 0)
  k_max <- max(1, min(k_max, length(eigenvalues) - 1))
  rowSums(.pair_var(eigenvalues, k_max, m))
}

#' Expected Overlap Between the Eigenvectors of Two Samples
#'
#' Predicts, from the eigenvalue spectrum, the mean overlap between the
#' \eqn{k}-th eigenvectors of two samples of sizes `n1` and `n2` drawn from the
#' same population and sharing `r` observations. To first order,
#' \deqn{1 - \frac{a_k}{2}\left(\frac{1}{n_1} + \frac{1}{n_2} - \frac{2r}{n_1n_2}\right),
#'   \qquad a_k = \sum_{l \neq k}\frac{\lambda_k\lambda_l}{(\lambda_k - \lambda_l)^2}.}{1 - (a_k/2)(1/n1 + 1/n2 - 2r/(n1 n2)), a_k = sum_{l != k} lambda_k lambda_l / (lambda_k - lambda_l)^2.}
#' Two halves of one study, two independent studies, one study against the
#' population (`n2 = Inf`) and a subsample against the sample that contains it
#' (with `n1` shared observations) are all cases.
#'
#' @param eigenvalues Numeric vector of eigenvalues, sorted decreasingly.
#' @param n1,n2 Sizes of the two samples; `n2 = Inf` compares with the population.
#' @param r Number of observations the two samples share. Default: 0.
#' @param k_max Number of leading components. Default: all but the last.
#'
#' @return A numeric vector of length `k_max`: the predicted mean overlaps, set
#'   to 0 where the first-order formula is negative.
#' @export
#'
#' @examples
#' lambda <- c(20, 10, 9.5, rep(1, 47))
#' expected_overlap(lambda, n1 = 250, n2 = 250, k_max = 3)    # two halves of 500
#' expected_overlap(lambda, n1 = 500, n2 = Inf, k_max = 3)    # one study of 500, population
expected_overlap <- function(eigenvalues, n1, n2 = Inf, r = 0, k_max = length(eigenvalues) - 1) {
  stopifnot(n1 > 0, n2 > 0, r >= 0, r <= min(n1, n2))
  a <- anderson_index(eigenvalues, m = 1, k_max = k_max)
  kappa <- 1 / n1 + 1 / n2 - 2 * r / (n1 * n2)
  pmax(1 - a * kappa / 2, 0)
}
