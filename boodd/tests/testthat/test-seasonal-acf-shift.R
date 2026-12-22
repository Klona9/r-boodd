# seasonal_acf() must not depend on the level of the series (referee remark:
# the series used to be padded with zeros before centering)

set.seed(41)
d <- 12
n <- 120          # multiple of the period: the case where padding is needed
x <- as.numeric(cos(2 * pi * (1:n) / d) + arima.sim(list(ar = 0.5), n))
tau <- 0:3

test_that("seasonal_acf.default is shift-invariant", {
  a <- seasonal_acf(x, tau, d)
  expect_equal(seasonal_acf(x + 100, tau, d), a)
  expect_equal(seasonal_acf(x - 7.5, tau, d), a)
  # same result as for the series centered by its seasonal means
  xc <- x - seasonal_mean(x, d)[(seq_along(x) - 1) %% d + 1]
  expect_equal(seasonal_acf(xc, tau, d), a)
  # and for n not multiple of the period
  y <- x[1:117]
  expect_equal(seasonal_acf(y + 100, tau, d), seasonal_acf(y, tau, d))
})

test_that("seasonal_acf.default agrees with the formula 1/w sum over complete pairs", {
  w <- n %/% d
  mu <- seasonal_mean(x, d)
  h <- 2; s <- 11
  t1 <- s + (0:(w - 1)) * d
  ok <- t1 + h <= n
  ref <- sum((x[t1[ok]] - mu[s]) * (x[t1[ok] + h] - mu[(s + h - 1) %% d + 1])) / w
  expect_equal(seasonal_acf(x, h, d)[s], ref)
})

test_that("seasonal_acf.ts is shift-invariant", {
  xt <- ts(x, frequency = d)
  expect_equal(seasonal_acf(xt + 100, tau), seasonal_acf(xt, tau))
})

test_that("native seasonal ACF agrees with the R version", {
  expect_equal(unname(boodd:::.boodd_seasonalACF_default_native(x + 100, tau, d)),
               unname(seasonal_acf(x, tau, d)))
})

test_that("seasonal_acf.embb is shift-invariant", {
  set.seed(2)
  e <- embb_sample(x, d)
  e2 <- e
  e2[, 1] <- e2[, 1] + 100
  expect_equal(seasonal_acf(e2, tau, d), seasonal_acf(e, tau, d))
})
