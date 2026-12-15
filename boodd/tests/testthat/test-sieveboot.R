test_that("sieveboot returns a valid boodd object", {
  
  set.seed(123)
  x <- arima.sim(
    list(
      order = c(0, 0, 2),
      ma = c(0.5, -0.3)
    ),
    n = 100
  )
  B <- 30
  result <- sieveboot(
    x = x,
    func = mean,
    B = B,
    order = 5
  )
  
  expect_s3_class(result, "boodd")
  expect_equal(attr(result, "kind"), "sieve")
  expect_length(result$s, B)
  expect_length(result$Tn, 1)
  expect_equal(result$Tn, mean(x))
})

test_that("sieveboot handles vector-valued statistics", {
  
  set.seed(123)
  
  x <- arima.sim(
    list(
      order = c(0, 0, 2),
      ma = c(0.5, -0.3)
    ),
    n = 100
  )
  
  stat <- function(x) {
    c(
      mean = mean(x),
      variance = var(x)
    )
  }
  
  B <- 30
  
  result <- sieveboot(
    x = x,
    func = stat,
    B = B,
    order = 5
  )
  
  expect_s3_class(result, "boodd")
  expect_equal(attr(result, "kind"), "sieve")
  
  expect_equal(dim(result$s), c(B, 2))
  
  expect_equal(
    colnames(result$s),
    c("mean", "variance")
  )
  
  expect_equal(result$Tn, stat(x))
})

test_that("sieveboot accepts a valid AR order", {
  
  set.seed(123)
  
  x <- arima.sim(
    list(
      order = c(0, 0, 2),
      ma = c(0.5, -0.3)
    ),
    n = 50
  )
  
  expect_no_error(
    sieveboot(
      x = x,
      func = mean,
      B = 10,
      order = 5
    )
  )
})

test_that("sieveboot rejects an order greater than or equal to series length", {
  
  set.seed(123)
  
  x <- rnorm(20)
  
  expect_error(
    sieveboot(
      x = x,
      func = mean,
      B = 10,
      order = 20
    ),
    "length of series must be greater than order"
  )
  
  expect_error(
    sieveboot(
      x = x,
      func = mean,
      B = 10,
      order = 25
    ),
    "length of series must be greater than order"
  )
})


test_that("sieveboot passes additional arguments to func", {
  
  set.seed(123)
  
  x <- arima.sim(
    list(
      order = c(0, 0, 2),
      ma = c(0.5, -0.3)
    ),
    n = 100
  )
  
  stat <- function(x, trim) {
    mean(x, trim = trim)
  }
  
  B <- 20
  
  result <- sieveboot(
    x = x,
    func = stat,
    B = B,
    order = 5,
    trim = 0.1
  )
  
  expect_s3_class(result, "boodd")
  expect_length(result$s, B)
  
  expect_equal(
    result$Tn,
    mean(x, trim = 0.1)
  )
})
