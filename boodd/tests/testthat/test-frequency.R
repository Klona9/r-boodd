# Frequency domain bootstrap: freqboot, aidedboot, tft_boot

set.seed(15)
x <- as.numeric(arima.sim(list(ar = 0.6), 150))
XI <- list(cos, function(z) 1)
g <- function(a, b) a / b

test_that("flat-top lag window", {
  expect_equal(lam(c(0, 0.3, 0.5, 0.75, 1, 1.5, -0.75)), c(1, 1, 1, 0.5, 0, 0, 0.5))
})

test_that("FDB and AR-AFB of the lag-1 autocorrelation", {
  f <- freqboot(x, XI, g, 49)
  a <- aidedboot(x, XI, g, 49)
  for (o in list(f, a)) {
    expect_s3_class(o, "boodd")
    expect_length(o$s, 49)
  }
  # same statistic for both methods, close to the sample autocorrelation
  expect_equal(f$Tn, a$Tn)
  expect_equal(f$Tn, acf(x, plot = FALSE)$acf[2], tolerance = 0.05)
  # explicit bandwidth
  expect_s3_class(aidedboot(x, XI, g, 19, bandwidth = 0.3), "boodd")
  expect_s3_class(freqboot(x, XI, g, 19, bandwidth = 0.3), "boodd")
})

test_that("TFT bootstrap with the three resampling options", {
  vc <- function(z) c(var(z), acf(z, plot = FALSE)$acf[2])
  for (o in c("local", "res", "wild")) {
    t <- tft_boot(x, func = vc, B = 19, option = o)
    expect_s3_class(t, "boodd")
    expect_equal(dim(t$s), c(19L, 2L))
    expect_equal(t$Tn, vc(x))
  }
  for (f in list(boot_local, boot_res, boot_wild)) {
    expect_length(f(x, bandwidth = 0.1, kernel = 1, t = 1), length(x))
  }
})

test_that("tft_boot with a scalar statistic returns a vector and a single interval", {
  r1 <- function(z) acf(z, plot = FALSE)$acf[2]
  t <- tft_boot(x, func = r1, B = 49)
  expect_true(is.vector(t$s))
  expect_length(t$s, 49)
  ci <- confint(t)
  expect_equal(dim(ci), c(1L, 2L))
  expect_false(anyNA(ci))
})

test_that("freqboot and aidedboot use Riemann sums of the integrals over (0, pi)", {
  set.seed(31)
  n <- 400
  z <- as.numeric(arima.sim(list(ar = 0.5), n))
  zc <- z - mean(z)
  one <- function(l) rep(1, length(l))
  id <- function(a) a
  # int_0^pi f = gamma(0)/2 and int_0^pi cos(w) f(w) dw = gamma(1)/2
  g0 <- sum(zc^2) / n
  g1 <- sum(zc[-1] * zc[-n]) / n
  for (fun in list(freqboot, aidedboot)) {
    a0 <- if (identical(fun, aidedboot)) fun(z, list(one), id, B = 5, order = 2) else fun(z, list(one), id, B = 5)
    expect_equal(a0$Tn, g0 / 2, tolerance = 0.02)
    a1 <- if (identical(fun, aidedboot)) fun(z, list(cos), id, B = 5, order = 2) else fun(z, list(cos), id, B = 5)
    expect_equal(a1$Tn, g1 / 2, tolerance = 0.02)
  }
  # ratios (e.g. the autocorrelation) are not affected by the normalisation
  r <- freqboot(z, list(cos, one), function(a, b) a / b, B = 5)
  expect_equal(r$Tn, g1 / g0, tolerance = 0.02)
  # the fast.random branch uses the same normalisation
  set.seed(1); f1 <- freqboot(z, list(one), id, B = 200)
  set.seed(1); f2 <- freqboot(z, list(one), id, B = 200, fast.random = TRUE)
  expect_equal(mean(f1$s), mean(f2$s), tolerance = 0.05)
})
