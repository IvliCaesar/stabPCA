# stabPCA

**Which principal components are reproducible?** An eigenvalue above the Marchenko–Pastur edge is significant, but
its eigenvector need not survive a change of sample. `stabPCA` predicts, from the eigenvalue spectrum alone, the
overlap between the components computed on two random halves of the data. It groups components that mix into
subspaces and gives the number of observations needed for a target reproducibility.

It complements [sigPCA](https://github.com/guillermodeandajauregui/sigPCA) (CRAN), which tests which eigenvalues
are significant, and takes the same input.

**Significant is not reproducible.** In three large breast-cancer cohorts, 45 to 69 components pass the
Marchenko–Pastur test, but only 3 to 7 are recovered with overlap ≥ 0.9 from two halves of the same cohort.
`stabPCA` predicts which ones without resampling.

| | significance of eigenvalues | per-component reproducibility | mixing subspaces | sample size | no resampling |
|---|---|---|---|---|---|
| sigPCA, PCAtools (`chooseMarchenkoPastur`) | yes | no | no | no | yes |
| bootstrap of loadings (bootSVD, multivarious) | no | yes | no | no | no |
| split-half matching (SHEM) | no | yes | no | no | no |
| **stabPCA** | yes | yes | yes | yes | yes |

## Installation

```r
# install.packages("remotes")
remotes::install_github("IvliCaesar/stabPCA")
```

Depends on `stats` and `ggplot2` only, with the conventions of sigPCA: same input (`data`, `center`, `scale.`), the
same `mp_bounds` and `significant_components`, and plots with `ggplot2`.

## Use

```r
library(stabPCA)
res <- stabPCA(X)            # rows = samples, columns = variables (genes), as in sigPCA
res                          # reproducible components, and components to report as subspaces
res$table                    # per component: A_k(n/2), predicted overlap, group, observations required
res$subspaces                # groups of mixing components and their predicted subspace overlap

# with sigPCA
sig <- sigPCA::sigPCA(X, method = "mp")
stabPCA(X, sig = sig)

# correlation matrices of non-Gaussian data, and p of the order of n or larger
stabPCA(X, index = "robust")
stabPCA(X, index = "highdim")

# population correction of the spikes, and an empirical check
stabPCA(X, debias = "bbp")
obs <- splithalf_overlaps(X, k_max = 10, n_splits = 20)
plot_stabPCA(res, observed = obs$individual)

# replication across sites or batches, and the overlap law for any two samples
splithalf_overlaps(X, k_max = 10, batch = site)   # observed
batch_overlap(X, site, k_max = 10)                # predicted, no half diagonalized
markov_overlaps(res$eigenvalues, n1 = nrow(X) / 2, n2 = nrow(X) / 2, k_max = 10)   # matrix of squared overlaps
expected_overlap(res$eigenvalues, n1 = 500, n2 = Inf, k_max = 5)
```

## What it computes

With $m$ observations, the $k$-th sample eigenvector fluctuates with variance (Anderson, 1963)

$$A_k(m) = \frac1m\sum_{l\neq k}\frac{\lambda_k\lambda_l}{(\lambda_k-\lambda_l)^2}.$$

- **Single components.** The expected overlap between eigenvectors computed on two halves is $1 - A_k(n/2)$.
- **Subspaces.** Close eigenvalues mix their eigenvectors, but the subspace they span is controlled only by the
  gaps to the rest of the spectrum. Components linked by a pairwise term of $A_k(n/2)$ of at least `tau` are grouped
  (connected components) and reported together, with the predicted overlap
  $\mathrm{tr}(P_1P_2)/|G| = 1 - \tfrac{2}{|G|}\sum_{k\in G}A_k^{\rm out}(n/2)$.
- **Detectability.** A component counted above the edge with $n$ observations can fall below the BBP threshold of a half;
  `detectable_half` flags it, and such a component is never reported as reproducible.
- **Sample size, three targets.** Two samples of sizes $n_1$, $n_2$ sharing $r$ observations have expected overlap
  $1 - \tfrac{a_k}{2}(n_1^{-1} + n_2^{-1} - 2r/(n_1n_2))$, $a_k = mA_k(m)$. An overlap of at least $1-\varepsilon$ needs
  $n \ge 2a_k/\varepsilon$ between two halves of one study (`n_split_half`), $n \ge a_k/\varepsilon$ between two studies
  of size $n$ (`n_two_studies`) and $n \ge a_k/(2\varepsilon)$ between one study and the population (`n_population`);
  `target` chooses which one `n_required` reports. The plug-in estimate is conservative.
- **Non-Gaussian data** (`index = "robust"`). For a correlation matrix the perturbation of entry $(l,k)$ in the
  eigenbasis is the mean of the influence values $u_{lk} = \xi_l\xi_k - \tfrac12(\lambda_k+\lambda_l)\sum_a z_a^2v_{la}v_{ka}$
  (Konishi, 1979); their variance across observations replaces $\lambda_k\lambda_l$. On multivariate-$t$ data with five
  degrees of freedom (ten realizations, $n = 1000$, $p = 300$, spikes 40 and 20), the observed split-half overlaps range from
  0.14 to 0.95 with the realization of the tails; Anderson's index predicts about 0.95 throughout and overstates the overlap by
  up to 0.80, while the robust index has mean absolute error 0.007 (at most 0.017) wherever it predicts at least 0.5, and
  predicts low overlap for the unstable components.
- **High dimension** (`index = "highdim"`). An isolated spike $\ell$ over a flat bulk $b$ has squared cosine
  $c^2 = (1-g/(x-1)^2)/(1+g/(x-1))$, $x = \ell/b$, $g = p/m$, with its population direction (Paul, 2007), so two halves
  have overlap $c^2$. The bulk part of Anderson's sum is the first-order term of $1-c^2$; the full form is better when
  $p/n$ is large.
- **Bulk.** In the bulk the gaps repel linearly, the fluctuation has a tail of index 1 and no mean, and
  eigenvectors are not reproducible.

## Validation

Eight breast-cancer cohorts (2,000 most variable genes, 20 random splits into halves). Mean absolute error of the
predicted split-half overlap on the isolated components among the first 14. GSE25066, GSE20685, GSE2034 and GSE7390
were analyzed only after the criterion was fixed.

| Cohort | Tumors | Platform | `anderson` | `robust` | `highdim` |
|---|---|---|---|---|---|
| SCAN-B (GSE96058) | 3,273 | RNA-seq | 0.006 | 0.011 | 0.004 |
| METABRIC | 1,980 | Illumina HT-12 | 0.020 | 0.019 | 0.016 |
| TCGA-BRCA | 1,097 | RNA-seq | 0.023 | 0.016 | 0.017 |
| GSE25066 | 508 | Affymetrix U133A | 0.038 | | 0.023 |
| GSE20685 | 327 | Affymetrix U133 Plus 2.0 | 0.056 | | 0.019 |
| GSE2034 | 286 | Affymetrix U133A | 0.024 | | 0.007 |
| GSE7390 | 198 | Affymetrix U133A | 0.044 | | 0.016 |
| GSE87049 (Mexico) | 124 | Affymetrix Gene 1.0 ST | one partly reproducible component at p = 2,000 | | |

Over the 47 components of the eight cohorts with predicted overlap at least 0.5, the mean absolute error is 0.035 and
the prediction never exceeds the observed overlap by more than 0.03; on the 24 components predicted to reach 0.8 the
error is 0.015, and all of them reached 0.8.

**Stability is not replication.** The prediction refers to random halves, which share the sites and batches of the
cohort. In METABRIC, components 3 to 6 have split-half overlaps above 0.87 and fall to 0.12–0.34 between halves formed
by processing sub-cohort, while the span of the first six is kept (0.85–0.91). Where samples come from several sites or
batches, check `splithalf_overlaps` on halves formed along them.

In SCAN-B, components 10 and 11 have a mean squared overlap of 0.46 each, and their plane 0.85, against a
predicted 0.84.

## Citation

C. Galindo and E. Hernández-Lemus, *Significant is not reproducible: level repulsion and the eigenvectors of gene
co-expression matrices*, manuscript, 2026.

## License

MIT.
