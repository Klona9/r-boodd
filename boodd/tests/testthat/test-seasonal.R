# Seasonal statistics and Fourier coefficients of periodically correlated series

set.seed(12)
d <- 12; n <- 120
xs <- ts(as.numeric(arima.sim(list(ar = 0.5), n)) + rep(1:d, n / d), frequency = d)
season <- rep(1:d, n / d)

test_that("seasonal means and variances are computed season by season", {
  expect_equal(as.vector(seasonal_mean(xs, d)), as.vector(tapply(xs, season, mean)))
  popvar <- function(z) mean((z - mean(z))^2)
  expect_equal(as.vector(seasonal_var(xs, d)), as.vector(tapply(xs, season, popvar)))
  # the seasonal autocovariance at lag 0 is the seasonal variance
  expect_equal(as.vector(seasonal_acf(xs, 0, d)), as.vector(seasonal_var(xs, d)))
})

test_that("Fourier coefficients of the mean", {
  m <- mean_coeff(xs, d, c(0, 1 / d))
  expect_length(m, 2)
  expect_equal(Re(m[1]), mean(xs))
  expect_equal(Im(m[1]), 0)
  a <- acf_coeff(xs, c(0, 1), d, c(0, 1 / d))
  expect_equal(dim(a), c(2L, 2L))
})

test_that("seasonal statistics work on embb samples", {
  e <- embb_sample(xs, 2 * d)
  expect_s3_class(e, "embb")
  expect_length(seasonal_mean(e, d), d)
  expect_length(seasonal_var(e, d), d)
})
