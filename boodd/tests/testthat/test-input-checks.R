# Checks of the arguments: invalid input must give a clear error naming the
# argument, valid input must keep working.

set.seed(1)
x  <- as.numeric(arima.sim(list(ar = 0.5), 240))
xs <- ts(x + rep(1:12, 20), frequency = 12)
arr <- array(rnorm(400), c(20, 20))

test_that("block lengths must be numbers >= 1 smaller than the data", {
  expect_error(blockboot(x, mean, 10, length.block = 0), "'length.block' must be a number")
  expect_error(blockboot(x, mean, 10, length.block = -3), "'length.block' must be a number")
  expect_error(blockboot(x, mean, 10, length.block = NA), "'length.block' must be a number")
  expect_error(blockboot(x, mean, 10, length.block = "5"), "'length.block' must be a number")
  expect_error(blockboot(x, mean, 10, length.block = 240), "smaller than the length")
  expect_error(blockboot_seasonal(xs, mean, 10, length.block = 0, d = 12), "'length.block'")
  expect_error(jack_var_block(x, mean, 0), "'length.block'")
  expect_error(embb_sample(xs, -1), "'length.block'")
  expect_error(fieldboot(arr, mean, 10, length.block = c(3, 0)), "'length.block'")
  expect_error(fieldboot(arr, mean, 10, length.block = c(3, 4, 5)), "'length.block'")
  expect_error(fieldboot(arr, mean, 10, length.block = 21), "at most the dimensions")
  # Valid values, including non-integer ones and a block covering a whole
  # dimension of a random field, are still accepted
  expect_s3_class(blockboot(x, mean, 10, length.block = 10.5), "boodd")
  expect_s3_class(fieldboot(arr, mean, 5, length.block = 20), "boodd")
})

test_that("B and other counts must be positive integers", {
  expect_error(boots(x, mean, 0), "'B' must be a positive integer")
  expect_error(boots(x, mean, -5), "'B' must be a positive integer")
  expect_error(blockboot(x, mean, 2.5, length.block = 5), "'B' must be a positive integer")
  expect_error(sieveboot(x, mean, 10, order = 0), "'order' must be a positive integer")
  expect_error(blockboot_seasonal(xs, mean, 10, d = 0), "'d' must be a positive integer")
  expect_error(boots(x, mean, 10, moon = 0), "'moon'")
  expect_error(boots(x, mean, 10, moon = 500, replace = FALSE), "'moon'")
})

test_that("statistics must be functions", {
  expect_error(boots(x, "mean", 10), "'func' must be a function")
  expect_error(blockboot(x, 3, 10, length.block = 5), "'func' must be a function")
  expect_error(para_boot(x, mean, "rnorm", 0, B = 10), "'rdist' must be a function")
})

test_that("data must be non-empty, numeric where required, and not a data frame", {
  expect_error(boots(numeric(0), mean, 10), "'x' must not be empty")
  expect_error(boots(data.frame(a = 1:5), mean, 5), "not a data frame")
  expect_error(boots(letters, mean, 10, smooth = TRUE), "'x' must be numeric")
  expect_error(blockboot(letters, mean, 10, length.block = 3), "'x' must be numeric")
  expect_error(sieveboot(letters, mean, 10), "'x' must be numeric")
  expect_error(regenboot(letters, mean, 10), "'x' must be numeric")
  expect_error(fieldboot(x, mean, 10, length.block = 3), "at least 2 dimensions")
  expect_error(b_star("a"), "'x' must be numeric")
})

test_that("the i.i.d. bootstrap still accepts non-numeric data", {
  prop_a <- function(z) mean(z == "a")
  expect_s3_class(boots(letters, prop_a, 10), "boodd")
  # Subsampling of character data failed before with
  # "non-numeric argument to binary operator"
  b <- boots(letters, length, 10, moon = 5, replace = FALSE)
  expect_true(all(b$s == 5))
  expect_s3_class(boots(matrix(rnorm(20), 10), colMeans, 10), "boodd")
})

test_that("former function names still work, with a deprecation warning", {
  set.seed(3); a <- jack_var_block(x, mean, 10)
  set.seed(3); expect_warning(b <- jackVarBlock(x, mean, 10), "deprecated")
  expect_identical(a, b)
})

test_that("the stationary bootstrap works with length.block = 1", {
  set.seed(7)
  b1 <- blockboot(x, mean, 20, length.block = 1, method = "stationary")
  expect_s3_class(b1, "boodd")
  b2 <- blockboot(x, mean, 20, length.block = 1, method = "stationary", fast.random = TRUE)
  expect_equal(length(b2$s), 20)
})
