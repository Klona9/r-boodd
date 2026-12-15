# Parallel computation gives the same results as the sequential one, because
# the bootstrap samples are drawn in the master process.

set.seed(17)
x <- as.numeric(arima.sim(list(ar = 0.5), 100))

test_that("snow cluster gives the same result as sequential computation", {
  skip_on_cran()
  set.seed(1); a <- blockboot(x, mean, 50, length.block = 5)
  set.seed(1); b <- blockboot(x, mean, 50, length.block = 5, parallel = "snow", ncpus = 2)
  expect_equal(a$s, b$s)
  set.seed(1); a <- boots(x, mean, 50)
  set.seed(1); b <- boots(x, mean, 50, parallel = "snow", ncpus = 2)
  expect_equal(a$s, b$s)
})

test_that("multicore gives the same result as sequential computation", {
  skip_on_os("windows")
  skip_on_cran()
  set.seed(1); a <- blockboot(x, mean, 50, length.block = 5, method = "circular")
  set.seed(1); b <- blockboot(x, mean, 50, length.block = 5, method = "circular",
                              parallel = "multicore", ncpus = 2)
  expect_equal(a$s, b$s)
})
