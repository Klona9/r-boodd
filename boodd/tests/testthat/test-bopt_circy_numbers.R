# Numerical checks of bopt_circy() and of the seasonal autocovariances it relies on
# (the other tests of bopt_circy only check that the block length is admissible)

set.seed(54321)
n <- 400; d <- 4
b <- arima.sim(n = n, list(ar = c(0.2, 0, 0, 0.3, 0.2, -0.1), ma = c(0.2, 0.5)))
X <- as.vector(b * cos(2 * pi * (1:n) / d) + cos(2 * pi * (1:n) / d) + rnorm(n))
season <- (seq_len(n) - 1) %% d + 1
Xc <- X - tapply(X, season, mean)[season]   # series centred by its seasonal means

# direct computation of the seasonal autocovariances: B(s,h) = (1/w) sum_{k<w} Xc[s+kd] Xc[s+kd+h],
# w = n %/% d (the observations after the last one are replaced by 0)
direct_B <- function(x, h, d) {
  w <- length(x) %/% d
  xp <- c(x, rep(0, h))
  sapply(1:d, function(s) { i <- (0:(w - 1)) * d + s; sum(xp[i] * xp[i + h]) / w })
}

test_that("seasonal_acf is the seasonal autocovariance and does not depend on the level of the series", {
  B <- seasonal_acf(Xc, 0:10, d)
  for (h in c(0, 1, 5, 10)) expect_equal(unname(B[h + 1, ]), direct_B(Xc, h, d), tolerance = 1e-10)
  expect_equal(seasonal_acf(X + 100, 0:10, d), seasonal_acf(X, 0:10, d), tolerance = 1e-10)
})

test_that("the constants returned by bopt_circy are computed from the right autocovariances", {
  r <- bopt_circy(X, d, parameter = "mean", method = "CGSBB", details = TRUE)
  M <- r$M
  Bbar <- rowMeans(seasonal_acf(Xc, 0:M, d))
  w <- lam((0:M) / M)
  s2 <- unname(2 * sum(w * Bbar) - Bbar[1])
  expect_true(s2 > 0)
  expect_equal(r$G, 2 * sum(w * (0:M) * Bbar), tolerance = 1e-8)
  expect_equal(r$sigma2, s2, tolerance = 1e-8)
  expect_equal(r$D, 4 / 3 * s2^2, tolerance = 1e-8)
})

test_that("the block length is never smaller than the lower bound", {
  set.seed(1)
  for (dd in c(5, 8, 12)) {
    nn <- 600
    y <- arima.sim(n = nn, list(ar = c(0.6, -0.3))) * (1 + 0.5 * cos(2 * pi * (1:nn) / dd)) + 2 * cos(2 * pi * (1:nn) / dd)
    for (m in c("GSBB", "CGSBB", "EMBB", "CEMBB")) {
      r <- bopt_circy(y, dd, parameter = "mean", method = m, details = TRUE)
      expect_gte(r$b, r$bmin)
    }
  }
  expect_equal(boodd:::.bopt_pick(10, 8, "multiple", 10), 16)
  expect_equal(boodd:::.bopt_pick(8, 6, "coprime", 8), 11)
})

test_that("the default truncation levels are floor(n^(1/4)) and floor(n^(1/3)) plus 2 periods", {
  expect_equal(boodd:::.bopt_levels(1000, 4), c(13, 18))
})

test_that("missing values and several columns are refused", {
  expect_error(bopt_circy(replace(X, 5, NA), d), "missing")
  expect_error(bopt_circy(cbind(X, X), d), "one column")
})

test_that("an i.i.d. unit-variance series gives D close to 4/3 and G close to 0", {
  set.seed(2)
  z <- rnorm(4000)
  for (dd in c(1, 4)) {
    r <- bopt_circy(z, dd, method = "GSBB", details = TRUE)
    expect_equal(r$D, 4 / 3, tolerance = 0.1)
    expect_lt(abs(r$G), 0.2)
  }
})
