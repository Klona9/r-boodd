test_that("fast.random works for all block bootstrap methods", {
  x <- rnorm(200)
  methods <- c(
    "movingblock",
    "nonoverlapping",
    "circular",
    "stationary"
  )
  for (method in methods) {
    set.seed(123)
    result <- blockboot(
      x,
      mean,
      B = 100,
      length.block = 5,
      method = method,
      replace = TRUE
    )
    expect_s3_class(result, "boodd")
    expect_length(result$s, 100)
    expect_equal(result$Tn, mean(x))
  }
})

test_that("fast.random works with vector-valued statistics", {
  set.seed(123)
  x <- rnorm(200)
  stat <- function(x) {
    c(mean = mean(x), variance = var(x))
  }
  result <- blockboot(
    x,
    stat,
    B = 100,
    length.block = 5,
    method = "movingblock",
    replace = TRUE
  )
  expect_equal(dim(result$s), c(100, 2))
  expect_equal(colnames(result$s),c("mean", "variance"))
  expect_equal(result$Tn,stat(x))
})


test_that("block bootstrap works without replacement", {
  x <- 1:100
  number_unique <- function(x) {
    length(unique(x))
  }
  result <- blockboot(
    x,
    number_unique,
    B = 100,
    length.block = 5,
    method = "movingblock",
    replace = FALSE
  )
  expect_true(all(result$s <= length(x)))
})

test_that("moon controls bootstrap sample size", {
  x <- rnorm(100)
  sample_size <- function(x) {
    length(x)
  }
  result <- blockboot(
    x,
    sample_size,
    B = 100,
    length.block = 5,
    method = "movingblock",
    moon = 30,
    replace = TRUE
  )
  expect_equal(result$s, rep(30, 100))
})

test_that("moon cannot be too large", {
  x <- rnorm(100)
  expect_error(
    blockboot(
      x,
      mean,
      B = 10,
      length.block = 5,
      method = "movingblock",
      moon = 96,
      replace = TRUE
    ),
    "moonsize or subsampling size should be much smaller than n"
  )
})

test_that("block length must be smaller than sample size", {
  x <- rnorm(100)
  expect_error(
    blockboot(
      x,
      mean,
      B = 10,
      length.block = 100,
      method = "movingblock"
    ),
    "'length.block' must be smaller than the length of the data"
  )
})

test_that("func must return a vector", {
  x <- rnorm(100)
  bad_stat <- function(x) {
    matrix(mean(x), nrow = 1)
  }
  expect_error(
    blockboot(
      x,
      bad_stat,
      B = 10,
      length.block = 5,
      method = "movingblock"
    ),
    "Function 'func' must return a vector"
  )
})
