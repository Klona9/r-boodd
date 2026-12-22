# Optimal block length for periodically correlated series (bopt_circy)

set.seed(5)
n <- 500; d <- 4
b <- arima.sim(n = n, list(ar = c(0.2, 0, 0, 0.3, 0.2, -0.1), ma = c(0.2, 0.5)))
X <- b * cos(2 * pi * (1:n) / d) + cos(2 * pi * (1:n) / d) + rnorm(n)

test_that("bopt_circy returns admissible block lengths", {
  for (tr in c("flat-top", "average")) {
    g <- bopt_circy(X, d, parameter = "mean", method = "GSBB", truncation = tr)
    expect_true(is.numeric(g) && length(g) == 1 && g >= 1)
    expect_equal(boodd:::.bopt_gcd(g, d), 1)
    e <- bopt_circy(X, d, parameter = "mean", method = "EMBB", truncation = tr,
                    equal_means = FALSE)
    expect_equal(e %% d, 0)
    s <- bopt_circy(X, d, parameter = "seasonal mean", method = "CEMBB", truncation = tr)
    expect_true(s >= d)
  }
})

test_that("details = TRUE gives the constants", {
  r <- bopt_circy(X, d, parameter = "seasonal mean", method = "GSBB", details = TRUE)
  expect_named(r, c("b", "bhat", "G", "D", "sigma2", "M", "bmin", "rule"))
  expect_length(r$G, d)
  expect_equal(r$b, bopt_circy(X, d, parameter = "seasonal mean", method = "GSBB"))
})

test_that("invalid arguments are rejected", {
  expect_error(bopt_circy(X[1:10], d), "at least 4 periods")
  expect_error(bopt_circy(X, d, method = "XX"), "should be one of")
  expect_error(bopt_circy(X, d, truncation = "average", levels = c(5, 2)), "levels")
})
