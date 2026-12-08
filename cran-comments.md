## Submission

First submission of stabPCA, a companion of the CRAN package sigPCA, with the same input and output conventions.

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.

## Test environments

* Windows 11, R 4.6.1 (local), `R CMD check --as-cran`. The PDF manual was checked without the index: the local LaTeX
  installation lacks `inconsolata.sty`.
* To do before submission: win-builder (R-devel and R-release) and a Linux check.

## Tests

Long tests (simulations with n up to 4,000) are skipped on CRAN with `skip_on_cran()`; the full suite passes locally.
