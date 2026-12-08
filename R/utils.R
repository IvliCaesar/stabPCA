# Internal helpers.

.prepare <- function(data, center, scale.) {
  stopifnot(is.matrix(data) || is.data.frame(data))
  X <- as.matrix(data)
  if (!is.numeric(X)) stop("`data` must be numeric.", call. = FALSE)
  keep <- apply(X, 2, function(x) all(is.finite(x)) && stats::var(x) > 0)
  if (!all(keep)) {
    warning(sum(!keep), " column(s) with non-finite values or zero variance removed", call. = FALSE)
  }
  X <- X[, keep, drop = FALSE]
  if (ncol(X) < 2) stop("`data` needs at least two variables with positive variance.", call. = FALSE)
  if (center || scale.) X <- scale(X, center = center, scale = scale.)
  X
}

.mp_edge <- function(p, n) (1 + sqrt(p / n))^2

# pairwise terms lambda_k lambda_l / (m (lambda_k - lambda_l)^2) of A_k(m), k <= kmax
.pair_var <- function(lambda, kmax, m) {
  V <- matrix(0, kmax, length(lambda))
  for (k in seq_len(kmax)) {
    v <- lambda[k] * lambda / (m * (lambda[k] - lambda)^2)
    v[k] <- 0
    V[k, ] <- v
  }
  V
}

# variance across observations of the influence values of the correlation matrix (Konishi, 1979)
.robust_var <- function(X, lambda, vectors, kmax) {
  Z <- scale(X)
  XI <- Z %*% vectors
  Z2 <- Z^2
  R <- matrix(0, kmax, length(lambda))
  for (k in seq_len(kmax)) {
    W <- Z2 %*% (vectors * vectors[, k])
    U <- XI * XI[, k] - sweep(W, 2, 0.5 * (lambda[k] + lambda), `*`)
    R[k, ] <- colMeans(U^2) - colMeans(U)^2
  }
  R
}

# squared cosine of a spike x (in units of the bulk) with its population direction at ratio g (Paul, 2007)
.paul_c2 <- function(x, g) ifelse(x > 1 + sqrt(g), (1 - g / (x - 1)^2) / (1 + g / (x - 1)), 0)

# weight of the gaps between spikes in high dimension (Paul, 2007, Theorem 5)
.paul_weight <- function(x, g) 1 / pmax(1 - g / (x - 1)^2, 1e-9)

# components k, l <= kmax are linked when V[k, l] >= tau; groups are the connected components
.group <- function(V, kmax, tau) {
  lab <- seq_len(kmax)
  if (kmax > 1) {
    repeat {
      changed <- FALSE
      for (k in seq_len(kmax)) for (l in seq_len(kmax)) {
        if (k != l && V[k, l] >= tau && lab[k] != lab[l]) {
          lab[lab == lab[k] | lab == lab[l]] <- min(lab[k], lab[l])
          changed <- TRUE
        }
      }
      if (!changed) break
    }
  }
  lapply(sort(unique(lab)), function(z) which(lab == z))
}

# smallest integer n with f(n) >= 0, f increasing; NA if not reached below 1e9
.solve_n <- function(f) {
  if (!is.finite(f(1e9)) || f(1e9) < 0) return(NA_real_)
  lo <- 2
  hi <- 1e9
  while (hi - lo > 1) {
    mid <- floor((lo + hi) / 2)
    if (f(mid) >= 0) hi <- mid else lo <- mid
  }
  hi
}
