test_that("jackVar returns the jackknife variance for a scalar statistic", {
  
  x <- 1:10
  
  result <- jack_var(x, mean)
  
  # For the sample mean, the jackknife variance should
  # equal the usual variance estimate divided by n.
  expected <- var(x) / length(x)
  
  expect_type(result, "double")
  expect_length(result, 1)
  expect_equal(result, expected)
})

test_that("jackVar returns a covariance matrix for a vector statistic", {
  
  x <- 1:20
  
  stat <- function(x) {
    c(
      mean = mean(x),
      sd = sd(x)
    )
  }
  
  result <- jack_var(x, stat)
  
  expect_type(result, "double")
  expect_equal(dim(result), c(2, 2))
  
  expect_equal(
    rownames(result),
    c("mean", "sd")
  )
  
  expect_equal(
    colnames(result),
    c("mean", "sd")
  )
  
  # Covariance matrix must be symmetric
  expect_equal(result, t(result))
  
  # Variances must be non-negative
  expect_true(all(diag(result) >= 0))
})

test_that("jackVar works with matrix data", {
  
  x <- matrix(
    1:30,
    nrow = 10,
    ncol = 3
  )
  
  stat <- function(x) {
    colMeans(x)
  }
  
  result <- jack_var(x, stat)
  
  expect_equal(dim(result), c(3, 3))
  
})
test_that("jackVar rejects a non-vector statistic", {
  
  x <- 1:20
  
  bad_stat <- function(x) {
    data.frame(
      mean = mean(x),
      sd = sd(x)
    )
  }
  
  expect_error(
    jack_var(x, bad_stat),
    "Function 'func' must return a vector"
  )
})

test_that("jackVar needs at least 2 observations", {
  
  # at least 2 observations are needed; the number of statistics
  # returned by func is no longer limited by the length of x
  expect_error(jack_var(1, mean), "at least 2 observations")
  stat <- function(x) c(a = mean(x), b = sd(x), c = median(x))
  expect_equal(dim(jack_var(1:3, stat)), c(3, 3))
})

test_that("jack_var does not depend on the number of statistics (referee example)", {
  mv <- function(x) c(mean(x), var(x))
  x <- 1:10
  expect_equal(jack_var(x, mean), var(x) / length(x))
  expect_equal(jack_var(x, mv)[1, 1], jack_var(x, mean))
  expect_equal(jack_var(x, mv)[2, 2], jack_var(x, var))
  set.seed(3)
  y <- rnorm(50)
  f3 <- function(x) c(mean(x), sd(x), median(x))
  expect_equal(diag(jack_var(y, f3)),
               c(jack_var(y, mean), jack_var(y, sd), jack_var(y, median)))
})
