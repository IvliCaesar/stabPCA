test_that("predictions agree with empirical split-half overlaps on a spiked model", {
  skip_on_cran()
  x <- spiked(1000, c(40, 20, 12, 11.6, rep(1, 296)), seed = 1)
  res <- stabPCA(x, k_max = 4)
  expect_s3_class(res, "stabPCA")
  expect_equal(nrow(res$table), 4)
  expect_true(all(res$table$significant))
  expect_identical(res$subspaces$components[res$subspaces$size > 1], "3-4")
  set.seed(10)
  obs <- splithalf_overlaps(x, k_max = 4, n_splits = 10, groups = list(3:4))
  expect_lt(max(abs(obs$individual[1:2] - res$table$predicted_overlap[1:2])), 0.05)
  plane <- res$subspaces$predicted_overlap_sq[res$subspaces$components == "3-4"]
  expect_lt(abs(obs$subspace - plane), 0.08)
  expect_gt(obs$subspace, mean(obs$individual[3:4]^2))
})

test_that("output has the structure of sigPCA_mp plus the reproducibility table", {
  x <- spiked(300, c(15, 8, rep(1, 38)), seed = 2)
  res <- stabPCA(x)
  expect_named(res$mp_bounds, c("lambda_min", "lambda_max"))
  expect_true(all(c("eigenvalues", "significant_components", "table", "subspaces") %in% names(res)))
  expect_true(all(c("n_split_half", "n_two_studies", "n_population", "detectable_half") %in% names(res$table)))
  expect_output(print(res), "stabPCA: n = 300")
})

test_that("the three targets differ by factors of two", {
  x <- spiked(300, c(15, 8, rep(1, 38)), seed = 2)
  res <- stabPCA(x, k_max = 2)
  expect_true(all(abs(res$table$n_two_studies - res$table$n_split_half / 2) <= 1))
  expect_true(all(abs(res$table$n_population - res$table$n_split_half / 4) <= 1))
  expect_identical(stabPCA(x, k_max = 2, target = "population")$table$n_required, res$table$n_population)
  r1 <- stabPCA(x, k_max = 2, eps = 0.1)
  r2 <- stabPCA(x, k_max = 2, eps = 0.05)
  expect_true(all(r2$table$n_required >= r1$table$n_required))
})

test_that("a triple of close spikes is grouped into one subspace", {
  x <- spiked(1000, c(40, 14, 13.7, 13.4, rep(1, 96)), seed = 4)
  res <- stabPCA(x, k_max = 4)
  expect_identical(res$subspaces$components[res$subspaces$size > 1], "2-3-4")
})

test_that("a spike detectable in the whole sample but not in a half is flagged", {
  skip_on_cran()
  # p/n = 1/4: edge of the whole sample at x = 1.5, of a half at 1 + sqrt(1/2) = 1.71; here x is about 1.65
  set.seed(5)
  x <- matrix(rnorm(4000 * 1000), 4000)
  x[, 1:100] <- x[, 1:100] + 0.0813 * rnorm(4000)
  res <- stabPCA(x, k_max = 1)
  expect_true(res$table$significant)
  expect_false(res$table$detectable_half)
  expect_false(res$table$reproducible)
})

test_that("sigPCA output is accepted", {
  x <- spiked(300, c(15, 8, rep(1, 38)), seed = 2)
  fake <- list(mp = list(significant_components = 1:3))
  expect_identical(stabPCA(x, sig = fake)$significant_components, 1:3)
  skip_if_not_installed("sigPCA")
  sg <- sigPCA::sigPCA(x, method = "mp")
  expect_identical(stabPCA(x, sig = sg)$significant_components, sg$significant_components)
})

test_that("zero-variance and non-numeric columns are handled", {
  x <- spiked(300, c(15, 8, rep(1, 38)), seed = 2)
  expect_warning(stabPCA(cbind(x, 1), k_max = 2), "zero variance")
  expect_error(stabPCA(matrix(letters[1:20], 10)), "numeric")
})

test_that("population correction keeps the trace and lowers the spikes", {
  x <- spiked(300, c(15, 8, rep(1, 38)), seed = 2)
  res <- stabPCA(x)
  pop <- bbp_population(res$eigenvalues, 300, 40)
  expect_equal(sum(pop), 40, tolerance = 1e-6)
  expect_lt(pop[1], res$eigenvalues[1])
})

test_that("the robust index matches Anderson's on Gaussian data and corrects heavy tails", {
  skip_on_cran()
  x <- spiked(1000, c(40, 20, 12, 11.6, rep(1, 296)), seed = 1)
  an <- stabPCA(x, k_max = 2)
  rob <- stabPCA(x, k_max = 2, index = "robust")
  expect_lt(max(abs(rob$table$predicted_overlap - an$table$predicted_overlap)), 0.02)
  # multivariate t with five degrees of freedom: Anderson's index overstates the overlap, the robust index follows it
  xt <- spiked(1000, c(40, 20, rep(1, 298)), seed = 3)
  set.seed(103)
  xt <- xt / sqrt(rchisq(1000, df = 5) / 5)
  rt <- stabPCA(xt, k_max = 2, index = "robust")$table$predicted_overlap
  at <- stabPCA(xt, k_max = 2)$table$predicted_overlap
  set.seed(31)
  obst <- splithalf_overlaps(xt, k_max = 2, n_splits = 20)$individual
  expect_lt(max(abs(obst - rt)), 0.03)
  expect_gt(min(at - obst), 0.02)
})

test_that("the high-dimensional index is closer to the data at p > n/2", {
  skip_on_cran()
  x <- spiked(400, c(60, 30, rep(1, 798)), seed = 3)
  set.seed(30)
  obs <- splithalf_overlaps(x, k_max = 2, n_splits = 10)$individual
  hd <- stabPCA(x, k_max = 2, index = "highdim")
  an <- stabPCA(x, k_max = 2)
  expect_lt(max(abs(obs - hd$table$predicted_overlap)), 0.03)
  expect_lte(mean(abs(obs - hd$table$predicted_overlap)), mean(abs(obs - an$table$predicted_overlap)))
  expect_true(all(hd$table$n_population <= hd$table$n_two_studies))
  expect_true(all(hd$table$n_two_studies <= hd$table$n_split_half))
})

test_that("halves formed along a batch keep each batch whole", {
  x <- spiked(300, c(15, 8, rep(1, 38)), seed = 2)
  site <- rep(letters[1:6], each = 50)
  set.seed(7)
  sh <- splithalf_overlaps(x, k_max = 2, n_splits = 4, batch = site)
  expect_true(all(sh$sizes %% 50 == 0))
  expect_length(sh$individual, 2)
  expect_error(splithalf_overlaps(x, batch = site[-1]), "one label")
})

test_that("plot_stabPCA returns a ggplot", {
  x <- spiked(300, c(15, 8, rep(1, 38)), seed = 2)
  res <- stabPCA(x)
  expect_s3_class(plot_stabPCA(res), "ggplot")
  expect_s3_class(plot_stabPCA(res, observed = c(0.9, 0.8)), "ggplot")
})

test_that("batch_overlap predicts the overlap across batches", {
  set.seed(8)
  n <- 1200; p <- 80
  site <- rep(paste0("s", 1:12), each = 100)
  x <- spiked(n, c(12, 6, 3, rep(1, p - 3)), seed = 9)
  shift <- matrix(rnorm(12 * p, sd = 0.25), 12)            # site effects on every gene
  x <- x + shift[match(site, paste0("s", 1:12)), ]
  half1 <- paste0("s", 1:6)
  pr <- batch_overlap(x, site, k_max = 3, half1 = half1)
  m1 <- site %in% half1
  v <- function(y) eigen(cor(y), symmetric = TRUE)$vectors[, 1:3]
  obs <- abs(colSums(v(x[m1, ]) * v(x[!m1, ])))
  expect_lt(max(abs(pr$predicted_overlap - obs)), 0.05)
  rnd <- batch_overlap(x, site, k_max = 3)
  expect_equal(rnd$B_eff, 12)
  set.seed(81)
  obs_rnd <- splithalf_overlaps(x, k_max = 3, n_splits = 20, batch = site, tolerance = 0.01)$individual
  expect_lt(max(abs(rnd$predicted_overlap - obs_rnd)), 0.06)
  expect_error(batch_overlap(x, site[-1]), "one label")
  expect_error(batch_overlap(x, site, half1 = unique(site)), "some but not all")
})
