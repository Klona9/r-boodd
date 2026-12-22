# Generic methods for boodd objects: confint(), print(), summary(), plot(),
# and the bootstrap distributions boot_dist() and tboot_dist().

set.seed(11)
x <- as.numeric(arima.sim(list(ar = 0.5), 120))
b <- boots(x, mean, 199)

test_that("percentile intervals agree with the order statistics", {
  S <- sort(b$s)
  B <- length(S)
  q <- c(boodd:::valueForPos(S, (B + 1) * 0.025), boodd:::valueForPos(S, (B + 1) * 0.975))
  # "perc" is the percentile interval (boot.ci type "perc")
  expect_equal(as.vector(confint(b, method = "perc")), q)
  # "bperc" is the basic interval, reflected around the original statistic
  # (boot.ci type "basic")
  expect_equal(as.vector(confint(b, method = "bperc")), 2 * b$Tn - rev(q))
})

test_that("the default method is perc", {
  expect_equal(confint(b), confint(b, method = "perc"))
  expect_true(is.matrix(confint(b)))
})

test_that("asymptotic interval is Tn +- z * bootstrap standard error", {
  ci <- confint(b, method = "aboot", level = 0.9)
  expect_equal(as.vector(ci), b$Tn + qnorm(0.95) * sd(b$s) * c(-1, 1))
})

test_that("a higher level gives a wider interval", {
  w <- function(l) diff(as.vector(confint(b, method = "aboot", level = l)))
  expect_gt(w(0.99), w(0.9))
})

test_that("symmetric bootstrap-t uses the (1 - alpha)-quantile of |pivot|", {
  bj <- boots(x, jack_func(mean), 199)
  B <- nrow(bj$s)
  t <- sort(abs(bj$s[, 1] - bj$Tn[1]) / sqrt(bj$s[, 2]))
  q <- boodd:::valueForPos(t, (B + 1) * 0.95)
  ci <- confint(bj, method = "tsymboot", level = 0.95)
  expect_equal(as.vector(ci), bj$Tn[1] + c(-1, 1) * q * sqrt(bj$Tn[2]))
  # empirical coverage of the bootstrap pivots equals the nominal level
  expect_equal(mean(t <= q), 0.95, tolerance = 0.01)
})

test_that("bootstrap-t intervals need the jackknife variance", {
  bj <- boots(x, jack_func(mean), 99)
  for (m in c("tboot", "tsymboot")) {
    ci <- confint(bj, method = m)
    expect_true(ci[1, 1] < bj$Tn[1] && bj$Tn[1] < ci[1, 2])
  }
  expect_error(confint(b, method = "tboot"), "even number of columns")
  all <- suppressWarnings(confint(b, method = "all"))
  w <- character(0)
  withCallingHandlers(confint(b, method = "all"), warning = function(e) {
    w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning")
  })
  expect_match(w, "expects an even number of columns", all = TRUE)
  expect_length(w, 2)
  expect_named(all, c("perc", "bperc", "aboot", "tboot", "tsymboot"))
})

test_that("print, summary and plot work for one and several statistics", {
  b2 <- boots(x, function(z) c(mean(z), var(z)), 49)
  expect_output(print(b), "Bootstrap statistics")
  expect_output(print(b2), "t2")
  out <- capture.output(r <- withVisible(print(b2)))
  expect_false(r$visible)
  expect_identical(r$value, b2)
  pdf(NULL); on.exit(dev.off())
  expect_silent(plot(b))
  expect_silent(plot(b2))
})

test_that("boot_dist and tboot_dist return the (t-)bootstrap distribution", {
  pdf(NULL); on.exit(dev.off())
  d <- boot_dist(b, plot = FALSE, return_values = TRUE)
  expect_length(d, length(b$s))
  bj <- boots(x, jack_func(mean), 99)
  td <- tboot_dist(bj, plot = FALSE, return_values = TRUE)
  expect_length(td, 99)
  expect_true(all(is.finite(td)))
})

test_that("several methods give a list of intervals", {
  l <- confint(b, method = c("perc", "bperc", "aboot"))
  expect_named(l, c("perc", "bperc", "aboot"))
  expect_equal(l$bperc, confint(b, method = "bperc"))
  expect_equal(l$aboot, confint(b, method = "aboot"))
})
