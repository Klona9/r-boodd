# Simulation of processes, kernel estimators, subsampling sizes and tests

set.seed(16)
x <- as.numeric(arima.sim(list(ar = 0.5), 150))

test_that("process generators", {
  e <- gen_etarch(100, 0.3, 0.8, 0.5)
  expect_length(e, 101)
  z <- zi_inar_process(70, 2, c(0.1, 0.1), Y = 1, p2 = 0.2, lamb = 0.7)
  expect_length(z, 70)
  expect_true(all(z >= 0 & z == round(z)))
})

test_that("kernel estimators of the transition density", {
  h <- bandw1(x)
  expect_true(h > 0)
  tr <- fast_nadaraya(x, h)
  expect_length(tr, length(x) - 1)
  expect_true(all(tr >= 0))
  s <- seq(-1, 1, length.out = 5)
  nw <- naradamar(s, s, x, h)
  expect_equal(dim(nw), c(5L, 5L))
  expect_true(q_var(rnorm(100), 0.5) > 0)
})

test_that("power of a test", {
  null <- rnorm(1000); alt1 <- rnorm(1000, 0.5); alt2 <- rnorm(1000, 2)
  p1 <- compute_power(null, alt1, 0.05)
  p2 <- compute_power(null, alt2, 0.05)
  expect_true(p1 >= 0 && p2 <= 1 && p2 > p1)
})

test_that("subsampling sizes and rates", {
  bs <- best_sub_size_iid(rnorm(300), max, B = 99, plot = FALSE)
  expect_true(bs >= 1 && bs <= 300)
  r <- rate_sub(rnorm(300), mean, B = 99, plot = FALSE)
  expect_length(r, 3)
  expect_s3_class(r[[3]], "boodd")
  # the rate of convergence of the mean is close to 1/2
  expect_equal(unname(r[[1]]), 0.5, tolerance = 0.3)
})

test_that("block bootstrap of random fields (one resampled field)", {
  arr <- array(rnorm(400), c(20, 20))
  for (m in c("movingblock", "nonoverlapping", "circular")) {
    f <- fieldboot_p(arr, 5, method = m)
    expect_equal(dim(f), dim(arr))
    expect_true(all(f %in% arr))
  }
})

test_that("pkc plots the null and alternative distributions", {
  pdf(NULL); on.exit(dev.off())
  expect_no_error(pkc(rnorm(500), rnorm(500, 1), 0.05))
})
