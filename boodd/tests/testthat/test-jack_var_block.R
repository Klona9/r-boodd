test_that("jackVarBlock returns a covariance matrix for a vector statistic", {
  
  x <- 1:30
  b <- 5
  
  stat <- function(x) {
    c(
      mean = mean(x),
      sd = sd(x)
    )
  }
  
  result <- jack_var_block(
    x = x,
    func = stat,
    length.block = b
  )
  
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
  
  # Covariance matrix should be symmetric
  expect_equal(result, t(result))
  
  # Variances cannot be negative
  expect_true(all(diag(result) >= 0))
})


