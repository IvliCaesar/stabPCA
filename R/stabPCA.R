# stabPCA: reproducibility of principal components from the eigenvalue spectrum.
#
# For n observations, the fluctuation of the k-th sample eigenvector has variance (Anderson, 1963)
#   A_k(m) = (1/m) sum_{l != k} lambda_k lambda_l / (lambda_k - lambda_l)^2,   m = sample size.
# Between eigenvectors computed on two independent halves (m = n/2) the expected overlap is 1 - A_k(n/2).
# Close eigenvalues mix; the subspace G they span has expected tr(P1 P2)/|G| = 1 - (2/|G|) sum_{k in G} A_k^out,
# with A_k^out restricted to l outside G. Two samples of sizes n1, n2 sharing r observations have expected overlap
#   1 - (a_k / 2) (1/n1 + 1/n2 - 2 r / (n1 n2)),   a_k = m A_k(m),
# so an overlap of at least 1 - eps needs n >= 2 a_k / eps between two halves of one study, n >= a_k / eps between two
# studies of size n, and n >= a_k / (2 eps) between one study and the population.
#
# index = "robust": for a correlation matrix the (l, k) entry of the perturbation in the eigenbasis is the mean of the
#   influence values u_lk = xi_l xi_k - (lambda_k + lambda_l)/2 sum_a z_a^2 v_la v_ka (Konishi, 1979), xi = V'z, so
#   lambda_k lambda_l is replaced by Var(u_lk) across observations: no Gaussian assumption.
# index = "highdim": for p of the order of n or larger.  A spike ell over a flat bulk b has squared cosine
#   c^2 = (1 - g/(x-1)^2) / (1 + g/(x-1)), x = ell/b, g = p/m, with its population direction (Paul, 2007), and two halves
#   have overlap c^2.  The bulk part of Anderson's sum is the first-order term of 1 - c^2; the gaps between spikes enter
#   through the population spikes of bbp_population, with the weight 1 / (1 - g/(x-1)^2) of Paul (2007), Theorem 5.

.mp_edge <- function(p, n) (1 + sqrt(p / n))^2

.prepare <- function(data, center, scale.) {
  stopifnot(is.matrix(data) || is.data.frame(data))
  X <- as.matrix(data)
  keep <- apply(X, 2, function(x) all(is.finite(x)) && stats::var(x) > 0)
  if (!all(keep)) warning(sum(!keep), " column(s) with non-finite values or zero variance removed")
  X <- X[, keep, drop = FALSE]
  if (center || scale.) X <- scale(X, center = center, scale = scale.)
  X
}

.pair_var <- function(lambda, kmax, m) {
  V <- matrix(0, kmax, length(lambda))
  for (k in seq_len(kmax)) {
    v <- lambda[k] * lambda / (m * (lambda[k] - lambda)^2)
    v[k] <- 0
    V[k, ] <- v
  }
  V
}

.robust_var <- function(X, lambda, vectors, kmax) {
  Z <- scale(X); n <- nrow(Z)
  XI <- Z %*% vectors; Z2 <- Z^2
  R <- matrix(0, kmax, length(lambda))
  for (k in seq_len(kmax)) {
    W <- Z2 %*% (vectors * vectors[, k])
    U <- XI * XI[, k] - sweep(W, 2, 0.5 * (lambda[k] + lambda), `*`)
    R[k, ] <- colMeans(U^2) - colMeans(U)^2
  }
  R
}

.paul_c2 <- function(x, g) ifelse(x > 1 + sqrt(g), (1 - g / (x - 1)^2) / (1 + g / (x - 1)), 0)

# components k, l (k, l <= kmax) are linked when the pairwise term V[k, l] of A_k(n/2) is at least tau; the groups are the
# connected components of this graph, in order of their first member
.group <- function(V, kmax, tau) {
  lab <- seq_len(kmax)
  if (kmax > 1) repeat {
    changed <- FALSE
    for (k in seq_len(kmax)) for (l in seq_len(kmax)) {
      if (k != l && V[k, l] >= tau && lab[k] != lab[l]) {
        lo <- min(lab[k], lab[l]); lab[lab == lab[k] | lab == lab[l]] <- lo; changed <- TRUE
      }
    }
    if (!changed) break
  }
  lapply(sort(unique(lab)), function(z) which(lab == z))
}

# smallest n with f(n) >= 0 for f increasing in n; NA if not reached below 1e9
.solve_n <- function(f) {
  if (!is.finite(f(1e9)) || f(1e9) < 0) return(NA_real_)
  lo <- 2; hi <- 1e9
  while (hi - lo > 1) { mid <- floor((lo + hi) / 2); if (f(mid) >= 0) hi <- mid else lo <- mid }
  hi
}

#' Population spectrum estimated from a sample spectrum
#'
#' Replaces the eigenvalues above the Marchenko-Pastur edge by population estimates, inverting the
#' Baik-Ben Arous-Peche map over a flat bulk whose level is fixed by trace = p.
#'
#' @param lambda sample eigenvalues of a correlation matrix, in decreasing order.
#' @param n number of observations.
#' @param p number of variables.
#' @return numeric vector of the same length as \code{lambda}.
#' @export
bbp_population <- function(lambda, n, p) {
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

#' Reproducibility of principal components
#'
#' Predicts, from the eigenvalue spectrum alone, the overlap between the principal components computed on two
#' random halves of the data, groups components that mix into subspaces, and gives the number of observations
#' needed for a target reproducibility.
#'
#' @param data numeric matrix or data frame, observations in rows and variables in columns (as in sigPCA).
#' @param k_max number of leading components to analyse; by default those above the Marchenko-Pastur edge.
#' @param tau threshold on the pairwise term of two components of \code{A_k(n/2)}; components linked by a term of at
#'   least \code{tau} are grouped (connected components), and each group is reported as a subspace.
#' @param eps target: an overlap of at least \code{1 - eps}.
#' @param target the overlap that \code{n_required} refers to: \code{"split_half"} (two halves of one study),
#'   \code{"two_studies"} (two independent studies of the same size) or \code{"population"} (one study against the
#'   population eigenvector). The table reports all three as \code{n_split_half}, \code{n_two_studies},
#'   \code{n_population}.
#' @param center,scale. passed to \code{scale}; the defaults give the correlation matrix, as in sigPCA.
#' @param debias \code{"none"} uses the sample eigenvalues (conservative); \code{"bbp"} uses \code{bbp_population}.
#' @param index \code{"anderson"} (Gaussian, fixed p); \code{"robust"} replaces \code{lambda_k lambda_l} by the variance
#'   of the influence values of the correlation matrix, computed from the data; \code{"highdim"} uses the
#'   high-dimensional limit of an isolated spike over the bulk, for p of the order of n or larger.
#' @param sig optional result of \code{sigPCA::sigPCA} or \code{sigPCA::sigPCA_mp} on the same data; its
#'   significant components are reported alongside.
#' @return an object of class \code{stabPCA}: a list with \code{table} (one row per component; the column
#'   \code{detectable_half} is \code{FALSE} when the population spike, from \code{bbp_population}, lies below the
#'   threshold \code{1 + sqrt(2 p / n)} of a half, so that the component cannot be reproduced between halves at any gap),
#'   \code{subspaces}, \code{eigenvalues}, \code{vectors}, \code{mp_bounds}, \code{significant_components},
#'   \code{n}, \code{p}.
#' @references Anderson, T. W. (1963). Asymptotic theory for principal component analysis.
#'   Ann. Math. Statist. 34, 122-148.
#' @examples
#' set.seed(1)
#' n <- 600; p <- 200
#' ell <- c(30, 15, 9, 8.5, rep(1, p - 4))
#' Q <- qr.Q(qr(matrix(rnorm(p * p), p)))
#' X <- matrix(rnorm(n * p), n) %*% (t(Q) * sqrt(ell))
#' res <- stabPCA(X)
#' res
#' res$table
#' @export
stabPCA <- function(data, k_max = NULL, tau = 0.1, eps = 0.1, center = TRUE, scale. = TRUE,
                    debias = c("none", "bbp"), sig = NULL, index = c("anderson", "robust", "highdim"),
                    target = c("split_half", "two_studies", "population")) {
  debias <- match.arg(debias); index <- match.arg(index); target <- match.arg(target)
  X <- .prepare(data, center, scale.)
  n <- nrow(X); p <- ncol(X)
  e <- eigen(stats::cov(X), symmetric = TRUE)
  lambda <- e$values
  edge <- .mp_edge(p, n)
  sigc <- which(lambda > edge)
  if (!is.null(sig)) {
    s <- if (!is.null(sig$mp)) sig$mp else sig
    if (!is.null(s$significant_components)) sigc <- s$significant_components
  }
  if (is.null(k_max)) k_max <- max(length(sigc), 1)
  k_max <- max(1, min(k_max, length(lambda) - 1))
  m <- n / 2
  lam_used <- if (debias == "bbp" || index == "highdim") bbp_population(lambda, n, p) else lambda
  V <- .pair_var(lam_used, k_max, m)
  bulk <- numeric(k_max)
  if (index == "robust") {
    num <- .robust_var(X, lambda, e$vectors, k_max)
    V <- num / (m * outer(lam_used[seq_len(k_max)], lam_used, `-`)^2)
    V[cbind(seq_len(k_max), seq_len(k_max))] <- 0
  } else if (index == "highdim") {
    s <- sum(lambda > edge)
    b <- if (s < p) lam_used[min(s + 1, p)] else 1
    x <- lam_used[seq_len(k_max)] / b
    bulk <- 1 - .paul_c2(x, p / m)
    bulk[seq_len(k_max) > s] <- 1
    V[, seq_along(lambda) > s] <- 0
  }
  # high dimension: the gaps between spikes carry the weight 1 / (1 - g/(x-1)^2) of Paul's Theorem 5
  wP <- function(xx, gg) 1 / pmax(1 - gg / (xx - 1)^2, 1e-9)
  A <- if (index == "highdim") 1 - (1 - bulk) * (1 - rowSums(V) * wP(x, p / m)) else rowSums(V)
  # a_k = m A_k(m); targets: split half 2 a / eps, two studies a / eps, population a / (2 eps)
  a <- m * A
  w <- c(split_half = 2, two_studies = 1, population = 0.5)
  n_t <- sapply(names(w), function(t) ceiling(w[[t]] * a / eps))
  if (index == "highdim") {
    a_spk <- m * rowSums(V)
    n_t <- sapply(names(w), function(t) vapply(seq_len(k_max), function(k) {
      if (k > s) return(NA_real_)
      f <- function(nn) {
        gg <- if (t == "split_half") 2 * p / nn else p / nn
        cf <- switch(t, split_half = .paul_c2(x[k], gg), two_studies = .paul_c2(x[k], gg),
                     population = sqrt(.paul_c2(x[k], gg)))
        cf * (1 - w[[t]] * a_spk[k] / nn * wP(x[k], gg)) - (1 - eps)
      }
      .solve_n(f)
    }, numeric(1)))
  }
  n_t <- matrix(n_t, nrow = k_max, dimnames = list(NULL, names(w)))
  n_req <- n_t[, target]
  # detectability in a half: population spike above the threshold 1 + sqrt(p / (n/2)) in units of the bulk
  pop <- bbp_population(lambda, n, p); s0 <- sum(lambda > edge)
  bl <- if (s0 < length(pop)) pop[s0 + 1] else 1
  det_half <- seq_len(k_max) <= s0 & (pop[seq_len(k_max)] / bl > 1 + sqrt(p / m))
  groups <- .group(V, k_max, tau)
  gid <- integer(k_max)
  for (i in seq_along(groups)) gid[groups[[i]]] <- i
  sub <- do.call(rbind, lapply(seq_along(groups), function(i) {
    G <- groups[[i]]
    Aout <- vapply(G, function(k) sum(V[k, -G]) + bulk[k], numeric(1))
    data.frame(group = i, components = paste(G, collapse = "-"), size = length(G),
               predicted_overlap_sq = 1 - 2 * sum(Aout) / length(G),
               n_required = ceiling(4 * m * sum(Aout) / length(G) / (2 * eps - eps^2)))
  }))
  tab <- data.frame(k = seq_len(k_max), eigenvalue = lambda[seq_len(k_max)],
                    significant = seq_len(k_max) %in% sigc,
                    A_half = A, predicted_overlap = 1 - A, predicted_overlap_sq = 1 - 2 * A,
                    group = gid, detectable_half = det_half, n_required = n_req,
                    n_split_half = n_t[, "split_half"], n_two_studies = n_t[, "two_studies"],
                    n_population = n_t[, "population"])
  tab$reproducible <- tab$significant & tab$detectable_half & tab$predicted_overlap >= 1 - eps &
    sub$size[tab$group] == 1
  structure(list(table = tab, subspaces = sub, eigenvalues = lambda,
                 vectors = e$vectors[, seq_len(k_max), drop = FALSE],
                 mp_bounds = list(lambda_min = (1 - sqrt(p / n))^2, lambda_max = edge),
                 significant_components = sigc, n = n, p = p, tau = tau, eps = eps, debias = debias,
                 index = index, target = target),
            class = "stabPCA")
}

#' @export
print.stabPCA <- function(x, ...) {
  cat(sprintf("stabPCA: n = %d, p = %d, Marchenko-Pastur edge %.3f, %d significant components\n",
              x$n, x$p, x$mp_bounds$lambda_max, length(x$significant_components)))
  rep_k <- x$table$k[x$table$reproducible]
  cat(sprintf("Reproducible components (split-half overlap >= %.2f, isolated): %s\n", 1 - x$eps,
              if (length(rep_k)) paste(rep_k, collapse = ", ") else "none"))
  nd <- x$table$k[x$table$significant & !x$table$detectable_half]
  if (length(nd)) cat(sprintf("Significant but below the detection threshold of a half: %s\n", paste(nd, collapse = ", ")))
  multi <- x$subspaces[x$subspaces$size > 1, ]
  if (nrow(multi)) {
    cat("Components that mix; report them as subspaces:\n")
    print(multi, row.names = FALSE, digits = 3)
  }
  invisible(x)
}

#' Empirical split-half overlaps of principal components
#'
#' @param data numeric matrix or data frame, observations in rows.
#' @param k_max number of leading components.
#' @param n_splits number of random splits into halves.
#' @param groups optional list of integer vectors; for each, the subspace overlap tr(P1 P2)/|G| is returned.
#' @param center,scale. passed to \code{scale}.
#' @return a list with \code{individual} (mean absolute overlap per component) and \code{subspace}.
#' @examples
#' set.seed(2)
#' X <- matrix(rnorm(400 * 50), 400) %*% diag(c(4, 3, rep(1, 48)))
#' splithalf_overlaps(X, k_max = 3, n_splits = 5)
#' @export
splithalf_overlaps <- function(data, k_max = 10, n_splits = 20, groups = NULL, center = TRUE, scale. = TRUE) {
  X <- .prepare(data, center, scale.)
  n <- nrow(X); h <- n %/% 2
  vec <- function(Y) eigen(stats::cov(Y), symmetric = TRUE)$vectors[, seq_len(k_max), drop = FALSE]
  ind <- matrix(NA_real_, n_splits, k_max)
  subs <- if (is.null(groups)) NULL else matrix(NA_real_, n_splits, length(groups))
  for (s in seq_len(n_splits)) {
    idx <- sample.int(n)
    V1 <- vec(X[idx[1:h], , drop = FALSE]); V2 <- vec(X[idx[(h + 1):(2 * h)], , drop = FALSE])
    ind[s, ] <- abs(colSums(V1 * V2))
    if (!is.null(groups)) for (i in seq_along(groups)) {
      G <- groups[[i]]
      subs[s, i] <- sum(crossprod(V1[, G, drop = FALSE], V2[, G, drop = FALSE])^2) / length(G)
    }
  }
  list(individual = colMeans(ind), subspace = if (is.null(subs)) NULL else colMeans(subs))
}

#' Plot predicted against observed split-half overlaps
#'
#' @param x a \code{stabPCA} object.
#' @param observed optional numeric vector of observed overlaps, e.g. from \code{splithalf_overlaps}.
#' @param ... passed to \code{plot}.
#' @export
plot.stabPCA <- function(x, observed = NULL, ...) {
  t <- x$table
  graphics::plot(t$k, pmax(t$predicted_overlap, 0), type = "b", pch = 1, lty = 2, col = "#D55E00",
                 ylim = c(0, 1), xlab = "component k", ylab = "overlap between halves", ...)
  if (!is.null(observed)) graphics::points(seq_along(observed), observed, pch = 19, col = "#0072B2")
  graphics::abline(h = 1 - x$eps, lty = 3, col = "grey40")
  graphics::legend("bottomleft", bty = "n", pch = c(1, 19), lty = c(2, NA), col = c("#D55E00", "#0072B2"),
                   legend = c("predicted 1 - A_k(n/2)", "observed"))
  invisible(x)
}
