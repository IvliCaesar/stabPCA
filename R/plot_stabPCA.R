#' Plot Predicted and Observed Split-Half Overlaps
#'
#' Plots the predicted overlap between the components of two halves against the
#' component index, with the target and, optionally, observed overlaps (for
#' example from [splithalf_overlaps()]). Components that mix are marked by
#' their group.
#'
#' @param x A `stabPCA` object.
#' @param observed Optional numeric vector of observed overlaps, one per
#'   component. Default: NULL.
#'
#' @return A `ggplot2` object.
#' @importFrom ggplot2 .data
#' @export
#'
#' @examples
#' set.seed(1)
#' n <- 600; p <- 100
#' ell <- c(30, 15, 9, 8.6, rep(1, p - 4))
#' Q <- qr.Q(qr(matrix(rnorm(p * p), p)))
#' x <- matrix(rnorm(n * p), n) %*% (t(Q) * sqrt(ell))
#' res <- stabPCA(x)
#' plot_stabPCA(res)
plot_stabPCA <- function(x, observed = NULL) {
  stopifnot(inherits(x, "stabPCA"))
  t <- x$table
  mixes <- x$subspaces$size[t$group] > 1
  df <- data.frame(index = t$k, overlap = t$predicted_overlap,
                   status = ifelse(mixes, "mixes (read as subspace)", "isolated"), what = "predicted")
  p <- ggplot2::ggplot(df) +
    ggplot2::aes(x = .data$index, y = .data$overlap) +
    ggplot2::geom_hline(yintercept = 1 - x$eps, linetype = "dotted", color = "grey40") +
    ggplot2::geom_line(linetype = "dashed", color = "#D55E00") +
    ggplot2::geom_point(ggplot2::aes(shape = .data$status), color = "#D55E00", size = 2.5) +
    ggplot2::scale_shape_manual(values = c(isolated = 1, "mixes (read as subspace)" = 4)) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(title = "Predicted Split-Half Overlap", x = "Principal Component Index",
                  y = "Overlap Between Halves", shape = NULL) +
    ggplot2::theme_minimal()
  if (!is.null(observed)) {
    stopifnot(is.numeric(observed))
    k <- min(length(observed), nrow(t))
    obs <- data.frame(index = seq_len(k), overlap = observed[seq_len(k)])
    p <- p + ggplot2::geom_point(data = obs, ggplot2::aes(x = .data$index, y = .data$overlap),
                                 inherit.aes = FALSE, color = "#0072B2", size = 2.5)
  }
  p
}

#' @rdname plot_stabPCA
#' @param y Ignored.
#' @param ... Passed to `plot_stabPCA()`.
#' @export
plot.stabPCA <- function(x, y, ...) {
  print(plot_stabPCA(x, ...))
  invisible(x)
}
