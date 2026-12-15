# Functions giving a bootstrap or subsampling distribution of a statistic
# return an object of class boodd.

set.seed(4)
x <- as.numeric(arima.sim(list(ar = 0.5), 200))
arr <- array(rnorm(400), c(20, 20))

test_that("block_sub and field_sub return boodd subsampling objects", {
  b <- block_sub(x, mean, length.block = 10)
  expect_s3_class(b, "boodd")
  expect_true(isTRUE(attr(b, "subsampling")))
  expect_equal(length(b$s), length(x) - 10 + 1)
  expect_equal(b$s[1], mean(x[1:10]))
  expect_equal(b$Tn, mean(x))
  expect_equal(length(block_sub(x, mean, 10, method = "circular")$s), length(x))
  f <- field_sub(arr, mean, 5)
  expect_s3_class(f, "boodd")
  expect_equal(f$Tn, mean(arr))
  expect_error(confint(b), "subsampling")
  expect_output(print(summary(b)), "std. dev.")
})

test_that("per_boo and func_fdb return boodd objects with the frequencies", {
  p <- per_boo(x, 19)
  expect_s3_class(p, "boodd")
  expect_equal(ncol(p$s), length(p$freqs))
  expect_equal(length(p$Tn), length(p$freqs))
  f <- func_fdb(x, 19, plot = NULL)
  expect_s3_class(f, "boodd")
  expect_equal(ncol(f$s), length(f$Tn))
})

test_that("block subsampling helpers still work", {
  expect_true(is.numeric(best_block_sub_size(x, mean, plot = FALSE)))
  r <- rate_block_sub(x, mean, plot = FALSE)
  expect_s3_class(r[[3]], "boodd")
})

test_that("every function giving a bootstrap or subsampling distribution returns a consistent boodd object", {
  set.seed(19)
  y <- as.numeric(arima.sim(list(ar = 0.5), 120))
  ys <- ts(y + rep(1:12, 10), frequency = 12)
  q <- gen_mm1(200, 1, 2)
  arr <- array(rnorm(400), c(20, 20))
  XI <- list(cos, function(z) 1); g <- function(a, b) a / b
  dat <- data.frame(u = rnorm(50)); dat$v <- 1 + 2 * dat$u + rnorm(50)
  objs <- list(
    boots = boots(y, mean, 19),
    boots_moon = boots(y, mean, 19, moon = 50),
    mbb = blockboot(y, mean, 19, 5, method = "movingblock"),
    nbb = blockboot(y, mean, 19, 5, method = "nonoverlapping"),
    cbb = blockboot(y, mean, 19, 5, method = "circular"),
    sb = blockboot(y, mean, 19, 5, method = "stationary"),
    gsbb = blockboot_seasonal(ys, mean, 19, d = 12),
    rbb = regenboot(q, mean, 19, atom = 0),
    arbb = regenboot(y, mean, 19, small = find_best_epsilon(y, s = 0)),
    sieve = sieveboot(y, mean, 19),
    semi = bootsemi(y, mean, 19, model = "ARIMA", params = c(1, 0)),
    markov = mark_boot(y, mean, 19),
    param = para_boot(y, mean, function(n, par) rnorm(n, par[1], par[2]), c(0, 1), B = 19),
    tft = tft_boot(y, func = mean, B = 19),
    field = fieldboot(arr, mean, 19, length.block = 5),
    fdb = freqboot(y, XI, g, 19),
    afb = aidedboot(y, XI, g, 19),
    func_fdb = func_fdb(y, 19),
    per_boo = per_boo(y, 19),
    glm = bootglm(lm(v ~ u, data = dat), dat, function(d) coef(lm(v ~ u, data = d)), 19),
    block_sub = block_sub(y, mean, 10),
    field_sub = field_sub(arr, mean, 5),
    rate_sub = rate_sub(y, mean, B = 19, plot = FALSE)[[3]],
    rate_block_sub = rate_block_sub(y, mean, plot = FALSE)[[3]]
  )
  for (nm in names(objs)) {
    o <- objs[[nm]]
    info <- paste("function:", nm)
    expect_s3_class(o, "boodd")
    expect_true(all(c("s", "Tn") %in% names(o)), info = info)
    expect_true(is.numeric(o$s) && is.numeric(o$Tn), info = info)
    expect_true(is.character(attr(o, "kind")) && nchar(attr(o, "kind")[1]) > 0, info = info)
    # one column of replicates per component of the statistic
    expect_equal(NCOL(o$s), length(o$Tn), info = info)
    expect_true(NROW(o$s) >= 1, info = info)
    expect_output(print(o), "Object of class 'boodd'")
    expect_s3_class(summary(o), "summary.boodd")
  }
})
