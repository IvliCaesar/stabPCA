test_that("anderson_index is the sum of inverse squared gaps", {
  lambda <- c(10, 5, 1, 1)
  A <- anderson_index(lambda, m = 100, k_max = 2)
  expect_length(A, 2)
  expect_equal(A[1], (10 * 5 / 25 + 2 * 10 / 81) / 100)
  expect_true(all(A > 0))
})

test_that("expected_overlap covers halves, studies, the population and subsamples", {
  lambda <- c(20, 10, 9.5, rep(1, 47))
  a <- anderson_index(lambda, m = 1, k_max = 3)
  expect_equal(expected_overlap(lambda, 250, 250, k_max = 3), pmax(1 - a / 250, 0))
  expect_equal(expected_overlap(lambda, 500, Inf, k_max = 3), pmax(1 - a / 1000, 0))
  # a subsample of n inside a sample of N: kappa = 1/n - 1/N
  expect_equal(expected_overlap(lambda, 500, 2000, r = 500, k_max = 1), 1 - a[1] / 2 * (1 / 500 - 1 / 2000))
  expect_error(expected_overlap(lambda, 100, 100, r = 200))
})

test_that("markov_overlaps is a sub-stochastic matrix whose diagonal agrees with the first-order law", {
  lambda <- c(20, 10, 9.6, 5, rep(1, 46))
  M <- markov_overlaps(lambda, 250, 250, k_max = 4)
  expect_equal(dim(M), c(4, 4))
  expect_true(all(M >= -1e-10), all(rowSums(M) <= 1 + 1e-8))
  expect_equal(M, t(M), tolerance = 1e-8)
  first <- 1 - 2 * anderson_index(lambda, m = 250, k_max = 4)
  expect_lt(abs(M[1, 1] - first[1]), 0.01)
  # the close pair: individual squared overlaps low, plane high
  expect_gt(sum(M[2:3, 2:3]) / 2, max(diag(M)[2:3]))
})
