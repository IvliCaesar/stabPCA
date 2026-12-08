#' Predicted Overlap of Principal Components Across Batches
#'
#' Predicts, from the eigenvalue spectrum, the influence values of the
#' correlation matrix and the batch labels, the overlap between the components
#' of two halves formed by whole batches (sites, centers, processing runs). No
#' half is diagonalized.
#'
#' @details
#' Let \eqn{u_{i,kl}} be the first-order term of observation \eqn{i} in the
#' eigenbasis (the influence value of the correlation matrix, Konishi, 1979),
#' and \eqn{m_{b,kl}} its mean in batch \eqn{b} of size \eqn{n_b}. For two halves
#' formed by whole batches, with \eqn{c_b = n_b/n_1} for the batches of the
#' first half and \eqn{-n_b/n_2} for the others, the predicted overlap is
#' \deqn{1 - \frac12\sum_{l\neq k}\frac{(\sum_b c_b m_{b,kl})^2}{(\lambda_k - \lambda_l)^2},}{1 - (1/2) sum_{l != k} (sum_b c_b m_b,kl)^2 / (lambda_k - lambda_l)^2,}
#' an unbiased estimate of its first-order value. When `half1` is `NULL`, the
#' batches are taken to be assigned to the halves at random, and
#' \eqn{(\sum_b c_b m_{b,kl})^2} is replaced by its mean over the assignment,
#' \eqn{\sum_b (2n_b/n)^2 (m_{b,kl} - \bar m_{kl})^2}{sum_b (2 n_b/n)^2 (m_b,kl - mean_kl)^2}.
#' The batch part of the fluctuation is then averaged over the effective number
#' of batches \eqn{B_{\rm eff} = n^2/\sum_b n_b^2}{B_eff = n^2 / sum_b n_b^2} instead of
#' the \eqn{n} observations (the design effect of cluster sampling, Kish, 1965).
#'
#' Use the random form for many batches (random effects), and give `half1` for
#' a design with few batches (fixed effects).
#'
#' @param data A numeric matrix or data frame. Observations in rows.
#' @param batch A vector with one batch label per observation.
#' @param k_max Number of leading components. Default: 10.
#' @param half1 Optional vector of batch labels forming the first half; the
#'   other batches form the second. Default: `NULL`, the mean over random
#'   assignments of the batches.
#' @param center,scale. Logical. Passed to `scale()`. Default: TRUE.
#'
#' @return A list with `predicted_overlap` (one value per component, set to 0
#'   where the first-order formula is negative), `predicted_subspace` (the
#'   predicted \eqn{\mathrm{tr}(P_1P_2)/k}{tr(P1 P2)/k} of the first `k_max`
#'   components), `B_eff` and `D`.
#' @references Kish, L. (1965). *Survey Sampling*. Wiley, New York.
#'
#' Konishi, S. (1979). Asymptotic expansions for the distributions of statistics
#' based on the sample correlation matrix in principal component analysis.
#' *Hiroshima Math. J.* 9, 647--700. \doi{10.32917/hmj/1206134750}
#' @seealso [splithalf_overlaps()] with `batch` for the observed overlaps.
#' @export
#'
#' @examples
#' set.seed(3)
#' n <- 600; p <- 60
#' site <- rep(paste0("s", 1:6), each = 100)
#' x <- matrix(rnorm(n * p), n) %*% diag(c(3, 2.5, rep(1, p - 2)))
#' x[site %in% c("s1", "s2", "s3"), 1:10] <- x[site %in% c("s1", "s2", "s3"), 1:10] + 1
#' batch_overlap(x, site, k_max = 3)$predicted_overlap
#' batch_overlap(x, site, k_max = 3, half1 = c("s1", "s2", "s3"))$predicted_overlap
batch_overlap <- function(data, batch, k_max = 10, half1 = NULL, center = TRUE, scale. = TRUE) {
  X <- .prepare(data, center, scale.)
  n <- nrow(X)
  if (length(batch) != n) stop("`batch` must have one label per observation.", call. = FALSE)
  lev <- unique(batch)
  if (length(lev) < 2) stop("`batch` must have at least two levels.", call. = FALSE)
  inv <- match(batch, lev)
  nb <- tabulate(inv, length(lev))
  e <- eigen(stats::cov(X), symmetric = TRUE)
  lambda <- e$values
  k_max <- max(1, min(k_max, length(lambda) - 1))
  M <- .batch_means(X, lambda, e$vectors, k_max, inv, nb)
  if (is.null(half1)) {
    wts <- (2 * nb / n)^2
    num <- lapply(M, function(mb) colSums(wts * sweep(mb, 2, colSums(nb * mb) / n)^2))
  } else {
    side <- lev %in% half1
    if (!any(side) || all(side)) stop("`half1` must contain some but not all batches.", call. = FALSE)
    n1 <- sum(nb[side])
    cb <- ifelse(side, nb / n1, -nb / (n - n1))
    num <- lapply(M, function(mb) as.vector(cb %*% mb)^2)
  }
  pred <- vapply(seq_len(k_max), function(k) {
    g2 <- (lambda[k] - lambda)^2
    g2[k] <- Inf
    1 - 0.5 * sum(num[[k]] / g2)
  }, numeric(1))
  sub <- 1 - sum(vapply(seq_len(k_max), function(k) {
    g2 <- (lambda[k] - lambda)^2
    g2[seq_len(k_max)] <- Inf
    sum(num[[k]] / g2)
  }, numeric(1))) / k_max
  list(predicted_overlap = pmax(pred, 0), predicted_subspace = sub,
       B_eff = n^2 / sum(nb^2), D = sum((2 * nb / n)^2))
}

# batch means (B x p) of the influence values u_lk, one matrix per k <= kmax
.batch_means <- function(X, lambda, vectors, kmax, inv, nb) {
  Z <- scale(X)
  XI <- Z %*% vectors
  Z2 <- Z^2
  lapply(seq_len(kmax), function(k) {
    W <- Z2 %*% (vectors * vectors[, k])
    U <- XI * XI[, k] - sweep(W, 2, 0.5 * (lambda[k] + lambda), `*`)
    rowsum(U, inv, reorder = TRUE) / nb
  })
}
