#' Reproducibility of Principal Components
#'
#' Predicts, from the eigenvalue spectrum alone, the overlap between the
#' principal components computed on two random halves of the data, groups the
#' components that mix into subspaces, flags components that a half cannot
#' detect, and gives the number of observations needed for a target
#' reproducibility. It takes the same input as `sigPCA::sigPCA()` and accepts
#' its output.
#'
#' @details
#' With \eqn{m} observations the \eqn{k}-th sample eigenvector fluctuates with
#' variance \eqn{A_k(m)} ([anderson_index()]). The predicted overlap between the
#' eigenvectors of two halves is \eqn{1 - A_k(n/2)}, and its square
#' \eqn{1 - 2A_k(n/2)}. Components linked by a pairwise term of
#' \eqn{A_k(n/2)} of at least `tau` are grouped (connected components); for a
#' group \eqn{G} the predicted subspace overlap is
#' \eqn{\mathrm{tr}(P_1P_2)/|G| = 1 - \frac{2}{|G|}\sum_{k\in G}A_k^{\rm out}(n/2)}{tr(P1 P2)/|G| = 1 - (2/|G|) sum_{k in G} A_k^out(n/2)},
#' where \eqn{A_k^{\rm out}}{A_k^out} keeps only the gaps to components outside
#' \eqn{G}.
#'
#' The sample size is given for three targets ([expected_overlap()]): an
#' overlap of at least \eqn{1 - \epsilon}{1 - eps} needs
#' \eqn{n \ge 2a_k/\epsilon}{n >= 2 a_k / eps} between two halves of one study,
#' \eqn{n \ge a_k/\epsilon}{n >= a_k / eps} between two studies of size \eqn{n},
#' and \eqn{n \ge a_k/(2\epsilon)}{n >= a_k / (2 eps)} between one study and the
#' population, with \eqn{a_k = mA_k(m)}{a_k = m A_k(m)}.
#'
#' A component is detectable in a half when its population spike, from
#' [bbp_population()], exceeds \eqn{1 + \sqrt{2p/n}}{1 + sqrt(2p/n)} in units
#' of the bulk; otherwise its eigenvectors on two halves are unrelated at any
#' gap, and it is never reported as reproducible.
#'
#' With `index = "robust"`, the products \eqn{\lambda_k\lambda_l}{lambda_k lambda_l}
#' are replaced by the variance across observations of the influence values of
#' the correlation matrix (Konishi, 1979), so no Gaussian assumption is made.
#' With `index = "highdim"`, an isolated spike \eqn{x} (in units of the bulk) has
#' squared cosine \eqn{c^2 = (1 - g/(x-1)^2)/(1 + g/(x-1))}{c^2 = (1 - g/(x-1)^2) / (1 + g/(x-1))},
#' \eqn{g = p/m}, with its population direction (Paul, 2007), two halves have
#' overlap \eqn{c^2}, and the gaps to the other spikes enter with the weight
#' \eqn{(1 - g/(x-1)^2)^{-1}}{1 / (1 - g/(x-1)^2)} (Paul, 2007, Theorem 5).
#'
#' The prediction refers to random halves, which share the sites and batches
#' of the data. Where samples come from several sites or batches, compare with
#' [splithalf_overlaps()] on halves formed along them (argument `batch`).
#'
#' @param data A numeric matrix or data frame. Observations in rows, variables
#'   in columns, as in `sigPCA`.
#' @param k_max Number of leading components to analyze. Default: those above
#'   the Marchenko--Pastur edge.
#' @param tau Threshold on the pairwise term of two components of
#'   \eqn{A_k(n/2)} above which they are grouped into one subspace. Default: 0.1.
#' @param eps Target: an overlap of at least `1 - eps`. Default: 0.1.
#' @param center,scale. Logical. Passed to `scale()`. Default: TRUE, which gives
#'   the correlation matrix, as in `sigPCA`.
#' @param debias `"none"` uses the sample eigenvalues and is conservative;
#'   `"bbp"` uses [bbp_population()].
#' @param sig Optional result of `sigPCA::sigPCA()` or `sigPCA::sigPCA_mp()` on
#'   the same data; its significant components are used.
#' @param index One of `"anderson"` (Gaussian, fixed dimension), `"robust"`
#'   (correlation matrices of non-Gaussian data) or `"highdim"` (\eqn{p} of the
#'   order of \eqn{n} or larger).
#' @param target The overlap that `n_required` refers to: `"split_half"`,
#'   `"two_studies"` or `"population"`. All three are reported in the table.
#'
#' @return An object of class `stabPCA`, a list with:
#' \describe{
#'   \item{table}{One row per component: eigenvalue, significance, `A_half`,
#'     predicted overlap and its square, group, `detectable_half`,
#'     `n_required` for the chosen target, `n_split_half`, `n_two_studies`,
#'     `n_population`, and `reproducible`.}
#'   \item{subspaces}{One row per group: components, size, predicted subspace
#'     overlap and observations required.}
#'   \item{eigenvalues, vectors}{The spectrum and the leading eigenvectors.}
#'   \item{mp_bounds, significant_components}{As in `sigPCA::sigPCA_mp()`.}
#'   \item{n, p, tau, eps, debias, index, target, call}{The inputs and the call.}
#' }
#' @references
#' Anderson, T. W. (1963). Asymptotic theory for principal component analysis.
#' *Ann. Math. Statist.* 34, 122--148. \doi{10.1214/aoms/1177704248}
#'
#' Konishi, S. (1979). Asymptotic expansions for the distributions of statistics
#' based on the sample correlation matrix in principal component analysis.
#' *Hiroshima Math. J.* 9, 647--700. \doi{10.32917/hmj/1206134750}
#'
#' Paul, D. (2007). Asymptotics of sample eigenstructure for a large dimensional
#' spiked covariance model. *Statist. Sinica* 17, 1617--1642.
#' @seealso [splithalf_overlaps()], [expected_overlap()], [plot_stabPCA()].
#' @export
#'
#' @examples
#' set.seed(1)
#' n <- 600; p <- 100
#' ell <- c(30, 15, 9, 8.6, rep(1, p - 4))
#' Q <- qr.Q(qr(matrix(rnorm(p * p), p)))
#' x <- matrix(rnorm(n * p), n) %*% (t(Q) * sqrt(ell))
#' res <- stabPCA(x)
#' res
#' res$table[, c("k", "predicted_overlap", "group", "n_split_half", "n_population")]
stabPCA <- function(data, k_max = NULL, tau = 0.1, eps = 0.1, center = TRUE, scale. = TRUE,
                    debias = c("none", "bbp"), sig = NULL, index = c("anderson", "robust", "highdim"),
                    target = c("split_half", "two_studies", "population")) {
  debias <- match.arg(debias)
  index <- match.arg(index)
  target <- match.arg(target)
  stopifnot(tau > 0, eps > 0, eps < 1)
  X <- .prepare(data, center, scale.)
  n <- nrow(X)
  p <- ncol(X)
  e <- eigen(stats::cov(X), symmetric = TRUE)
  lambda <- e$values
  edge <- .mp_edge(p, n)
  sigc <- which(lambda > edge)
  if (!is.null(sig)) {
    s_ <- if (!is.null(sig$mp)) sig$mp else sig
    if (!is.null(s_$significant_components)) sigc <- s_$significant_components
  }
  if (is.null(k_max)) k_max <- max(length(sigc), 1)
  k_max <- max(1, min(k_max, length(lambda) - 1))
  m <- n / 2
  lam_used <- if (debias == "bbp" || index == "highdim") bbp_population(lambda, n, p) else lambda
  V <- .pair_var(lam_used, k_max, m)
  bulk <- numeric(k_max)
  s <- sum(lambda > edge)
  x <- NULL
  if (index == "robust") {
    num <- .robust_var(X, lambda, e$vectors, k_max)
    V <- num / (m * outer(lam_used[seq_len(k_max)], lam_used, `-`)^2)
    V[cbind(seq_len(k_max), seq_len(k_max))] <- 0
  } else if (index == "highdim") {
    b <- if (s < length(lam_used)) lam_used[s + 1] else 1
    x <- lam_used[seq_len(k_max)] / b
    bulk <- 1 - .paul_c2(x, p / m)
    bulk[seq_len(k_max) > s] <- 1
    V[, seq_along(lambda) > s] <- 0
  }
  A <- if (index == "highdim") 1 - (1 - bulk) * (1 - rowSums(V) * .paul_weight(x, p / m)) else rowSums(V)

  # sample sizes for the three targets: split half 2 a / eps, two studies a / eps, population a / (2 eps)
  w <- c(split_half = 2, two_studies = 1, population = 0.5)
  a <- m * A
  n_t <- vapply(names(w), function(t) ceiling(w[[t]] * a / eps), numeric(k_max))
  if (index == "highdim") {
    a_spk <- m * rowSums(V)
    n_t <- vapply(names(w), function(t) vapply(seq_len(k_max), function(k) {
      if (k > s) return(NA_real_)
      f <- function(nn) {
        gg <- if (t == "split_half") 2 * p / nn else p / nn
        cf <- if (t == "population") sqrt(.paul_c2(x[k], gg)) else .paul_c2(x[k], gg)
        cf * (1 - w[[t]] * a_spk[k] / nn * .paul_weight(x[k], gg)) - (1 - eps)
      }
      .solve_n(f)
    }, numeric(1)), numeric(k_max))
  }
  n_t <- matrix(n_t, nrow = k_max, dimnames = list(NULL, names(w)))

  # detectability in a half
  pop <- bbp_population(lambda, n, p)
  bl <- if (s < length(pop)) pop[s + 1] else 1
  det_half <- seq_len(k_max) <= s & (pop[seq_len(k_max)] / bl > 1 + sqrt(p / m))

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
                    A_half = A, predicted_overlap = pmax(1 - A, 0), predicted_overlap_sq = pmax(1 - 2 * A, 0),
                    group = gid, detectable_half = det_half, n_required = n_t[, target],
                    n_split_half = n_t[, "split_half"], n_two_studies = n_t[, "two_studies"],
                    n_population = n_t[, "population"])
  tab$reproducible <- tab$significant & tab$detectable_half & tab$predicted_overlap >= 1 - eps &
    sub$size[tab$group] == 1
  structure(list(table = tab, subspaces = sub, eigenvalues = lambda,
                 vectors = e$vectors[, seq_len(k_max), drop = FALSE],
                 mp_bounds = list(lambda_min = (1 - sqrt(p / n))^2, lambda_max = edge),
                 significant_components = sigc, n = n, p = p, tau = tau, eps = eps, debias = debias,
                 index = index, target = target, call = match.call()),
            class = "stabPCA")
}

#' @rdname stabPCA
#' @param x A `stabPCA` object.
#' @param ... Ignored.
#' @export
print.stabPCA <- function(x, ...) {
  cat(sprintf("stabPCA: n = %d, p = %d, Marchenko-Pastur edge %.3f, %d significant components\n",
              x$n, x$p, x$mp_bounds$lambda_max, length(x$significant_components)))
  rep_k <- x$table$k[x$table$reproducible]
  cat(sprintf("Reproducible components (split-half overlap >= %.2f, isolated): %s\n", 1 - x$eps,
              if (length(rep_k)) paste(rep_k, collapse = ", ") else "none"))
  nd <- x$table$k[x$table$significant & !x$table$detectable_half]
  if (length(nd)) {
    cat(sprintf("Significant but below the detection threshold of a half: %s\n", paste(nd, collapse = ", ")))
  }
  multi <- x$subspaces[x$subspaces$size > 1, ]
  if (nrow(multi)) {
    cat("Components that mix; report them as subspaces:\n")
    print(multi, row.names = FALSE, digits = 3)
  }
  invisible(x)
}
