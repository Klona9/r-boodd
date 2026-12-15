# Jackknife estimators and the functions built by jack_func*

set.seed(14)
x <- as.numeric(arima.sim(list(ar = 0.5), 100))

test_that("the jackknife variance of the mean is var(x)/n", {
  expect_equal(jack_func(mean)(x), c(mean(x), var(x) / length(x)))
})

test_that("jack_func_block uses jack_var_block", {
  expect_equal(jack_func_block(mean, 5)(x), c(mean(x), jack_var_block(x, mean, 5)))
})

test_that("jackknife for random fields", {
  arr <- array(rnorm(400), c(20, 20))
  v1 <- jack_var_field(arr, mean, 1)
  # with blocks of size 1 it is close to the i.i.d. jackknife var(x)/N
  expect_equal(v1, var(as.vector(arr)) / 400, tolerance = 0.01)
  expect_true(jack_var_field(arr, mean, c(4, 5)) > 0)
  v2 <- jack_var_field(arr, function(a) c(mean(a), var(as.vector(a))), 4)
  expect_equal(dim(v2), c(2L, 2L))
})
