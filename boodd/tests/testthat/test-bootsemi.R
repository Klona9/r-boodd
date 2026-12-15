test_that("bootsemi returns a boodd object", {
  set.seed(123)
  x <- arima.sim(
    model = list(ar = 0.5),
    n = 100
  )
  
  result <- bootsemi(
    x,
    mean,
    B = 50,
    model = "ARIMA",
    params = c(1, 0)
  )
  
  expect_s3_class(result, "boodd")
  expect_equal(result$Tn, mean(x))
  expect_equal(length(result$s), 50)
  expect_equal(dim(result$s), c(50, 1))
  expect_equal(attr(result, "kind"), "semi")
})

test_that("bootsemi handles vector-valued statistics", {
  set.seed(123)
  
  x <- arima.sim(
    model = list(ar = 0.5),
    n = 100
  )
  
  stat <- function(x) {
    c(
      mean = mean(x),
      variance = var(x)
    )
  }
  
  result <- bootsemi(
    x,
    stat,
    B = 50,
    model = "ARIMA",
    params = c(1, 0)
  )
  
  expect_s3_class(result, "boodd")
  expect_equal(result$Tn, stat(x))
  expect_equal(dim(result$s), c(50, 2))
  expect_equal(colnames(result$s), c("mean", "variance"))
})

test_that("bootsemi works with a generic model", {
  set.seed(123)
  x <- 1:100
  model.fit <- function(x, params) {
    list(
      residuals = x - mean(x),
      mean = mean(x)
    )
  }
  model.sim <- function(model, innovations, params) {
    model$mean + innovations
  }
  result <- bootsemi(
    x,
    mean,
    B = 50,
    params = NULL,
    model.fit = model.fit,
    model.sim = model.sim
  )
  expect_s3_class(result, "boodd")
  expect_equal(result$Tn, mean(x))
  expect_equal(dim(result$s), c(50, 1))
  expect_equal(attr(result, "kind"), "semi")
})

test_that("bootsemi requires both model.fit and model.sim", {
  x <- arima.sim(
    model = list(ar = 0.5),
    n = 100
  )
  
  model.fit <- function(x, params) {
    list(
      residuals = x - mean(x),
      mean = mean(x)
    )
  }
  
  expect_error(
    bootsemi(
      x,
      mean,
      B = 10,
      params = NULL,
      model.fit = model.fit
    ),
    "both arguments 'model.fit' and 'model.sim' are required"
  )
  
  expect_error(
    bootsemi(
      x,
      mean,
      B = 10,
      params = NULL,
      model.sim = function(model, innovations, params) innovations
    ),
    "both arguments 'model.fit' and 'model.sim' are required"
  )
})
test_that("bootsemi works with GARCH model", {
  set.seed(123)
  
  x <- rnorm(100)
  
  stat <- function(x, ...) mean(x)
  
  result <- bootsemi(
    x,
    stat,
    B = 20,
    model = "GARCH",
    params = c(1, 1)
  )
  
  expect_s3_class(result, "boodd")
  expect_equal(result$Tn, mean(x))
  expect_equal(dim(result$s), c(20, 1))
  expect_equal(attr(result, "kind"), "semi")
})

test_that("bootsemi checks the size of PAR0 under H0", {
  set.seed(123)
  
  x <- arima.sim(
    model = list(ar = 0.5),
    n = 100
  )
  
  expect_error(
    bootsemi(
      x,
      mean,
      B = 10,
      model = "ARIMA",
      params = c(1, 0),
      H0 = TRUE,
      PAR0 = c(0, 0)
    ),
    "Parameters under the null do not have the correct size"
  )
})
test_that("bootsemi supports ARIMA bootstrap under H0", {
  set.seed(123)
  
  x <- arima.sim(
    model = list(ar = 0.5),
    n = 100
  )
  
  result <- bootsemi(
    x,
    mean,
    B = 20,
    model = "ARIMA",
    params = c(1, 0),
    H0 = TRUE,
    PAR0 = 0
  )
  
  expect_s3_class(result, "boodd")
  expect_equal(dim(result$s), c(20, 1))
  expect_equal(attr(result, "kind"), "semi")
})
