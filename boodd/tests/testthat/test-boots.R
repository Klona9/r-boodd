test_that("boots returns a valid boodd object", {
  set.seed(123)
  x <- rnorm(100)
  result <- boots(x, mean, B = 50)
  expect_s3_class(result, "boodd")
  expect_true(is.numeric(result$s))
  expect_length(result$s, 50)
  expect_equal(result$Tn, mean(x))
  expect_identical(attr(result, "kind"), "iid")
})


test_that("boots handles vector-valued statistics", {
  set.seed(123)
  x <- rnorm(100)
  stat <- function(x) {
    c(mean = mean(x), variance = var(x))
  }
  result <- boots(x, stat, B = 50)
  expect_s3_class(result, "boodd")
  expect_equal(dim(result$s), c(50, 2))
  expect_equal(colnames(result$s), c("mean", "variance"))
  expect_equal(result$Tn, stat(x))
})


test_that("boots handles matrix input", {
  set.seed(123)
  x <- matrix(rnorm(200), ncol = 2)
  stat <- function(x) {
    colMeans(x)
  }
  result <- boots(x, stat, B = 50)
  expect_s3_class(result, "boodd")
  expect_equal(dim(result$s), c(50, 2))
  expect_equal(result$Tn, colMeans(x))
})


test_that("boots passes additional arguments to func", {
  set.seed(123)
  x <- rnorm(100)
  stat <- function(x, a) {
    mean(x) + a
  }
  result <- boots(x, stat, B = 50, a = 10)
  expect_equal(result$Tn, mean(x) + 10)
})


test_that("boots rejects invalid statistic functions", {
  x <- rnorm(100)
  bad_stat <- function(x) {
    list(mean = mean(x))
  }
  expect_error( boots(x, bad_stat, B = 10), "Function 'func' must return a vector")
})


test_that("boots samples without replacement when mreplace is FALSE", {
  set.seed(123)
  x <- 1:100
  number_unique <- function(x) {
    length(unique(x))
  }
  result <- boots(x, number_unique, B = 50, moon = 30, replace = FALSE)
  expect_equal(result$s, rep(30, 50))
})


test_that("boots uses moonsize for moon bootstrap", {
  set.seed(123)
  x <- rnorm(100)
  sample_size <- function(x) {
    length(x)
  }
  result <- boots(x, sample_size, B = 50, moon = 30)
  expect_equal(result$s, rep(30, 50))
})
