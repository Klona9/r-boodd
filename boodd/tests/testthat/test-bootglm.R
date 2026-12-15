test_that("bootglm works for a linear model", {
  set.seed(123)
  x <- runif(50)
  y <- 1 + 2 * x + rnorm(50)
  data <- data.frame(x = x, y = y)
  model <- lm(y ~ x, data = data)
  coef_fun <- function(data) {
    coef(lm(y ~ x, data = data))
  }
  B <- 30
  result <- bootglm(
    model = model,
    data = data,
    func = coef_fun,
    B = B
  )
  expect_s3_class(result, "boodd")
  expect_equal(attr(result, "kind"), "bootglm")
  expect_equal(length(result$s), B * 2)
  expect_equal(dim(result$s), c(B, 2))
  expect_equal(result$Tn, coef_fun(data))
  expect_equal(names(result$Tn), c("(Intercept)", "x"))
})

test_that("bootglm works for a probit model", {
  
  set.seed(123)
  x <- runif(50)
  e <- rnorm(50)
  y <- x + e > 0
  data <- data.frame(x = x, y = y)
  model <- glm(
    y ~ x,
    family = binomial(link = "probit"),
    data = data
  )
  
  coef_fun <- function(data) {
    coef(
      glm(
        y ~ x,
        family = binomial(link = "probit"),
        data = data
      )
    )
  }
  B <- 30
  result <- bootglm(
    model = model,
    data = data,
    func = coef_fun,
    B = B
  )
  expect_s3_class(result, "boodd")
  expect_equal(attr(result, "kind"), "bootglm")
  expect_equal(dim(result$s), c(B, 2))
  expect_equal(result$Tn, coef_fun(data))
})

test_that("bootglm handles vector-valued statistics", {
  set.seed(123)
  x <- runif(50)
  y <- 1 + 2 * x + rnorm(50)
  data <- data.frame(x = x, y = y)
  model <- lm(y ~ x, data = data)
  stat <- function(data) {
    fit <- lm(y ~ x, data = data)
    c(intercept = coef(fit)[1],
      slope = coef(fit)[2],
      sigma = sigma(fit))
  }
  
  B <- 30
  result <- bootglm(
    model = model,
    data = data,
    func = stat,
    B = B
  )
  
  expect_s3_class(result, "boodd")
  expect_equal(dim(result$s), c(B, 3))
  expect_equal(result$Tn, stat(data))
})

test_that("bootglm passes additional arguments to func", {
  set.seed(123)
  x <- runif(50)
  y <- 1 + 2 * x + rnorm(50)
  data <- data.frame(x = x, y = y)
  model <- lm(y ~ x, data = data)
  stat <- function(data, component) {
    fit <- lm(y ~ x, data = data)
    coef(fit)[component]
  }
  B <- 30
  result <- bootglm(
    model = model,
    data = data,
    func = stat,
    B = B,
    component = 2
  )
  
  expect_s3_class(result, "boodd")
  expect_length(result$s, B)
  expect_equal(result$Tn, coef(model)[2])
})

test_that("bootglm rejects invalid model objects", {
  
  x <- 1:10
  y <- 1:10
  
  data <- data.frame(x = x, y = y)
  
  expect_error(
    bootglm(
      model = list(),
      data = data,
      func = mean,
      B = 10
    ),
    "'model' must be an object of class 'glm' or 'lm'"
  )
})
test_that("bootglm rejects a function that does not return a vector", {
  
  set.seed(123)
  
  x <- runif(20)
  y <- 1 + x + rnorm(20)
  
  data <- data.frame(x = x, y = y)
  
  model <- lm(y ~ x, data = data)
  
  bad_fun <- function(data) {
    data.frame(
      mean = mean(data$y),
      sd = sd(data$y)
    )
  }
  
  expect_error(
    bootglm(
      model = model,
      data = data,
      func = bad_fun,
      B = 10
    ),
    "Function 'func' must return a vector"
  )
})
