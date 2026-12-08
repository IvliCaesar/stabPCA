#' Empirical Split-Half Overlaps of Principal Components
#'
#' Splits the observations into two halves many times, computes the principal
#' components of each half, and returns the mean overlap of the \eqn{k}-th
#' components and, optionally, of given subspaces. With `batch`, the halves are
#' formed along a grouping of the observations (sites, batches, centers): each
#' level is assigned whole to one half, so that the overlap measures
#' replication across batches rather than stability under sampling.
#'
#' @param data A numeric matrix or data frame. Observations in rows.
#' @param k_max Number of leading components. Default: 10.
#' @param n_splits Number of splits into halves. Default: 20.
#' @param groups Optional list of integer vectors; for each, the subspace overlap
#'   \eqn{\mathrm{tr}(P_1P_2)/|G|}{tr(P1 P2)/|G|} is returned.
#' @param batch Optional vector with one batch label per observation. Halves
#'   are formed by assigning the levels at random, keeping only assignments
#'   whose half sizes are within `tolerance` of \eqn{n/2}.
#' @param tolerance Allowed relative deviation of a half from \eqn{n/2} when
#'   `batch` is given. Default: 0.1.
#' @param center,scale. Logical. Passed to `scale()`. Default: TRUE.
#'
#' @return A list with `individual` (mean absolute overlap per component),
#'   `subspace` (mean subspace overlap per group, or `NULL`) and `sizes` (the
#'   half sizes of each split).
#' @export
#'
#' @examples
#' set.seed(2)
#' x <- matrix(rnorm(400 * 50), 400) %*% diag(c(4, 3, rep(1, 48)))
#' splithalf_overlaps(x, k_max = 3, n_splits = 5)
#' site <- rep(letters[1:8], each = 50)
#' splithalf_overlaps(x, k_max = 3, n_splits = 5, batch = site)$individual
splithalf_overlaps <- function(data, k_max = 10, n_splits = 20, groups = NULL, batch = NULL,
                               tolerance = 0.1, center = TRUE, scale. = TRUE) {
  X <- .prepare(data, center, scale.)
  n <- nrow(X)
  k_max <- max(1, min(k_max, ncol(X)))
  vec <- function(Y) eigen(stats::cov(Y), symmetric = TRUE)$vectors[, seq_len(k_max), drop = FALSE]
  if (!is.null(batch)) {
    if (length(batch) != n) stop("`batch` must have one label per observation.", call. = FALSE)
    lev <- unique(batch)
    if (length(lev) < 2) stop("`batch` must have at least two levels.", call. = FALSE)
  }
  halves <- function() {
    if (is.null(batch)) {
      idx <- sample.int(n)
      h <- n %/% 2
      return(list(idx[1:h], idx[(h + 1):(2 * h)]))
    }
    for (attempt in 1:10000) {
      side <- stats::runif(length(lev)) < 0.5
      in1 <- batch %in% lev[side]
      if (abs(sum(in1) - n / 2) <= tolerance * n / 2 && sum(in1) > 0 && sum(!in1) > 0) {
        return(list(which(in1), which(!in1)))
      }
    }
    stop("No assignment of the batches gives halves within `tolerance`; increase it.", call. = FALSE)
  }
  ind <- matrix(NA_real_, n_splits, k_max)
  subs <- if (is.null(groups)) NULL else matrix(NA_real_, n_splits, length(groups))
  sizes <- matrix(NA_integer_, n_splits, 2)
  for (s in seq_len(n_splits)) {
    hv <- halves()
    sizes[s, ] <- lengths(hv)
    V1 <- vec(X[hv[[1]], , drop = FALSE])
    V2 <- vec(X[hv[[2]], , drop = FALSE])
    ind[s, ] <- abs(colSums(V1 * V2))
    if (!is.null(groups)) {
      for (i in seq_along(groups)) {
        G <- groups[[i]]
        subs[s, i] <- sum(crossprod(V1[, G, drop = FALSE], V2[, G, drop = FALSE])^2) / length(G)
      }
    }
  }
  list(individual = colMeans(ind), subspace = if (is.null(subs)) NULL else colMeans(subs), sizes = sizes)
}
