# Regenerative (atomic and approximate) methods for Markov chains

set.seed(13)
q <- gen_mm1(200, 1, 2)
x <- as.numeric(arima.sim(list(ar = 0.5), 150))

test_that("MM1 queue and the decomposition into regenerative blocks", {
  expect_length(q, 201)
  expect_true(all(q >= 0))
  bl <- get_blocks(q, 0)
  expect_length(bl, 3)
  # regeneration times are the visits to the atom
  d <- bl[[1]]
  expect_true(all(d[d[, 4] == 1, 2] == 0))
  # complete blocks (the last one only if it ends at a regeneration time)
  expect_true(nrow(bl[[2]]) %in% c(bl[[3]] - 1, bl[[3]]))
})

test_that("jackknife and bootstrap for atomic chains", {
  v <- jack_var_regen_atom(q, mean, 0)
  expect_true(v > 0)
  expect_equal(jack_var_regen(q, mean, atom = 0), v)
  jf <- jack_func_regen(mean, atom = 0)
  expect_equal(jf(q), c(mean(q), v))
  r <- regenboot(q, jf, 49, atom = 0)
  expect_s3_class(r, "boodd")
  expect_equal(dim(r$s), c(49L, 2L))
  expect_true(all(is.finite(confint(r, method = "tboot"))))
})

test_that("small sets for general chains", {
  sm <- find_best_epsilon(x, s = 0)
  expect_s3_class(sm, "smallEnsemble")
  expect_named(sm, c("s", "epsilon", "delta", "trans"))
  expect_true(sm$epsilon > 0 && sm$delta > 0)
  se <- small_ensemble(0, 0.5, 0.1, fast_nadaraya(x, bandw1(x)))
  expect_named(se, c("s", "epsilon", "delta", "trans"))
  pb <- get_pseudo_blocks(x, sm$s, sm$epsilon, sm$delta, sm$trans)
  expect_length(pb, 3)
  expect_equal(nrow(pb[[1]]), length(x))
  fp <- f_pseudo_blocks(x, 0, sm$epsilon, sm$delta, sm$trans, func = max)
  expect_equal(ncol(fp), 2L)
  # the general function calls the small-ensemble version
  set.seed(1); a <- jack_var_regen(x, mean, small = sm)
  set.seed(1); b <- jack_var_regen_small_ensemble(x, mean, sm)
  expect_equal(a, b)
  rb <- regenboot(x, mean, 49, small = sm)
  expect_s3_class(rb, "boodd")
})

test_that("extremal index estimators and truncation", {
  expect_length(theta_rb(q, 0), 100)
  th <- theta_arbb(x)
  expect_true(all(th >= 0 & th <= 1, na.rm = TRUE))
  expect_length(ftrunc(q, 0, m = 0, trunc = 30), 5)
})

test_that("Markov bootstrap", {
  m <- mark_boot(x, mean, 29)
  expect_s3_class(m, "boodd")
  expect_length(m$s, 29)
  expect_equal(m$Tn, mean(x))
})

test_that("moon sets the length of the pseudo-trajectories, not the number of replicates", {
  set.seed(21)
  x <- as.numeric(arima.sim(list(ar = 0.5), 200))
  sm <- find_best_epsilon(x)
  # small set: full length n by default, moon observations otherwise, B replicates
  r1 <- regenboot(x, length, B = 30, small = sm)
  expect_equal(unique(r1$s), length(x))
  expect_length(r1$s, 30)
  r2 <- regenboot(x, length, B = 30, small = sm, moon = 50)
  expect_equal(unique(r2$s), 50)
  expect_length(r2$s, 30)
  # atomic case behaves in the same way
  y <- sample(1:3, 200, replace = TRUE)
  r3 <- regenboot(y, length, B = 30, atom = 1)
  expect_equal(unique(r3$s), length(y))
  r4 <- regenboot(y, length, B = 30, atom = 1, moon = 50)
  expect_equal(unique(r4$s), 50)
  expect_length(r4$s, 30)
})
