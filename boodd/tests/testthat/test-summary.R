# summary() reports bias, variance and standard error of the bootstrap
# distribution for each component of the statistic.

set.seed(2)
x <- rnorm(50)

test_that("summary gives original, bias, variance and std. error", {
  mv <- function(z) c(mean(z), var(z))
  b <- boots(x, mv, 99)
  s <- summary(b)
  expect_s3_class(s, "summary.boodd")
  expect_equal(dim(s$table), c(2L, 8L))
  expect_equal(unname(s$table[, "original"]), mv(x))
  expect_equal(unname(s$table[, "bias"]), colMeans(b$s) - mv(x))
  expect_equal(unname(s$table[, "variance"]), apply(b$s, 2, var))
  expect_equal(unname(s$table[, "std. error"]), apply(b$s, 2, sd))
  expect_output(print(s), "bias")
})

test_that("summary of subsampling objects has no bias column", {
  b <- boots(x, mean, 50, moon = 10, replace = FALSE)
  s <- summary(b)
  if (s$subsampling) {
    expect_false("bias" %in% colnames(s$table))
    expect_true("std. dev." %in% colnames(s$table))
  }
  expect_equal(unname(s$table[, "mean"]), mean(b$s))
})

test_that("custom quantiles are reported", {
  s <- summary(blockboot(x, mean, 50, length.block = 5), probs = c(0.05, 0.95))
  expect_equal(colnames(s$table)[-(1:5)], c("5%", "95%"))
})
