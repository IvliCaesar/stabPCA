# stabPCA 0.3.0

* Components are grouped by the connected components of the pairwise terms of the index, not only by consecutive pairs.
* `detectable_half`: a component above the Marchenko-Pastur edge of the whole sample whose population spike lies below the
  threshold of a half is flagged and never reported as reproducible.
* Sample size for three targets: two halves of one study (`n_split_half`), two studies (`n_two_studies`) and one study
  against the population (`n_population`); `target` chooses the one reported as `n_required`.
* `index = "highdim"` weights the gaps between spikes by `1 / (1 - g/(x-1)^2)` (Paul, 2007, Theorem 5).
* New `expected_overlap()`, the overlap law for two samples of any sizes sharing any number of observations, and
  `anderson_index()`.
* `splithalf_overlaps()` gains `batch`: halves formed along sites or batches, to tell replication from stability.
* Plots with `ggplot2` (`plot_stabPCA()`), as in 'sigPCA'; documentation with roxygen2, tests with testthat, vignette.

# stabPCA 0.2.0

* Robust index for correlation matrices of non-Gaussian data (`index = "robust"`) and high-dimensional index
  (`index = "highdim"`).

# stabPCA 0.1.0

* First version: Anderson's index, split-half prediction, subspaces of mixing components, sample size.
