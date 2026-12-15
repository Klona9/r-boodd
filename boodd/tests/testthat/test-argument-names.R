# Unified argument names: the former names are still accepted, with a
# deprecation warning, and give the same results.

set.seed(18)
x <- as.numeric(arima.sim(list(ar = 0.5), 120))
xs <- ts(x + rep(1:12, 10), frequency = 12)

test_that("former argument names give a warning and the same result", {
  same <- function(new, old) {
    set.seed(1); a <- new()
    w <- character(0)
    set.seed(1)
    b <- withCallingHandlers(old(), warning = function(e) {
      w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning")
    })
    expect_true(length(w) >= 1)
    expect_match(w, "is deprecated; please use", all = TRUE)
    expect_equal(a, b)
  }
  same(function() boots(x, mean, 20, moon = 30),
       function() boots(x, mean, 20, moonsize = 30))
  same(function() b_star(x), function() b_star(data = x))
  same(function() bandw1(x), function() bandw1(y = x))
  same(function() theta_rb(gen_mm1(200, 1, 2), atom = 0),
       function() theta_rb(gen_mm1(200, 1, 2), ato = 0))
  same(function() para_boot(x, mean, function(n, par) rnorm(n, par[1], par[2]), c(0, 1), B = 20),
       function() para_boot(X = x, func = mean, rdist = function(n, par) rnorm(n, par[1], par[2]),
                            param = c(0, 1), B = 20))
  same(function() rate_sub(x, mean, B = 19, plot = FALSE),
       function() rate_sub(X = x, func = mean, B = 19, PLT = FALSE))
  same(function() find_best_epsilon(x, s = 0, plot = FALSE),
       function() find_best_epsilon(x, s = 0, plotIt = FALSE))
  same(function() tft_boot(x, func = mean, B = 9, bandwidth = 0.1),
       function() tft_boot(X = x, func = mean, B = 9, h = 0.1))
})

test_that("new names are used in the formals", {
  expect_true(all(c("x", "plot") %in% names(formals(rate_sub))))
  expect_true(all(c("moon", "replace") %in% names(formals(boots))))
  # blockboot_seasonal keeps 'd': 'period' is passed to func through '...'
  expect_true("d" %in% names(formals(blockboot_seasonal)))
  expect_true("bandwidth" %in% names(formals(tft_boot)))
})
