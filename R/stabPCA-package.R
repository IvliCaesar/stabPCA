#' stabPCA: Reproducibility of Principal Components from the Eigenvalue Spectrum
#'
#' An eigenvalue above the Marchenko--Pastur edge is significant, but its
#' eigenvector need not be reproducible. `stabPCA` predicts, from the spectrum
#' alone, the overlap between the components computed on two samples, groups
#' the components that mix into subspaces, and gives the number of observations
#' needed for a target reproducibility. It complements the significance tests of
#' the `sigPCA` package and takes the same input.
#'
#' Main functions: [stabPCA()], [splithalf_overlaps()], [expected_overlap()],
#' [anderson_index()], [bbp_population()], [plot_stabPCA()].
#'
#' @keywords internal
"_PACKAGE"
