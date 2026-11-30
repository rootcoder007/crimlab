# Print and plot methods and the refusals of slwin(), pexcs() and
# pldalr() that the method tests leave out.

test_that("slwin prints and plots the best window", {
  r <- slwin(c(1, 1.1, 1.15, 1.6), 1, 2, win = 0.5, step = 0.5)
  # windows [1, 1.5] and [1.5, 2]: three and one collisions
  expect_identical(r$tab$n, c(3, 1))
  expect_identical(r$best, 1L)
  out <- capture.output(v <- withVisible(print(r)))
  expect_false(v$visible)
  expect_identical(out[1], "slwin: sliding window from 1 to 2 ")
  expect_match(out[length(out)], "^route represented by window 1-1.5: n = 3$")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_identical(withVisible(plot(r))$visible, FALSE)
})

test_that("slwin prints and plots when no window qualifies", {
  set.seed(1)
  x <- runif(10, 1.2, 2)
  r <- slwin(x, 1.2, 2, win = 0.4, meth = "peak", spf = 12, k = 0.2,
             cv = 1e-9)
  expect_true(is.na(r$best))
  expect_true(is.na(r$value))
  out <- capture.output(print(r))
  expect_identical(out[1], "slwin: peak searching from 1.2 to 2 ")
  expect_identical(out[length(out)], "no window qualifies")
  expect_identical(drw(plot(r)), r)
  expect_error(slwin(x, 1.2, 2, stat = "excess"), "`stat` excess needs `spf`")
})

pxx <- c(21, 2, 5, 2, 1, 2, 0, 12, 3, 9)
pxn <- c(35, 23, 34, 17, 17, 13, 11, 30, 20, 25)

test_that("pexcs prints by rank and plots the probabilities", {
  r <- pexcs(pxx, pxn, lim = 0.6)
  out <- capture.output(v <- withVisible(print(r)))
  expect_false(v$visible)
  expect_identical(out[1], paste("pexcs: probability of a crash type above",
                                 "its threshold, 10 sites"))
  k <- keeps(plot(r))
  expect_false(k$visible)
  expect_true(k$par)
  expect_identical(k$value, r)
})

test_that("pexcs takes named thresholds per population and refuses", {
  g <- rep(c("a", "b"), each = 5)
  r <- pexcs(pxx, pxn, grp = g, pstar = c(b = 0.2, a = 0.3))
  r1 <- pexcs(pxx[1:5], pxn[1:5], pstar = 0.3)
  # population a with threshold 0.3 alone gives the same probabilities
  expect_equal(r$tab$prob[1:5], r1$tab$prob)
  expect_error(pexcs(pxx, pxn, grp = g, pstar = c(0.2, 0.3)),
               "one per population, named")
  expect_error(pexcs(pxx, pxn, grp = g, pstar = c(a = 0.2, c = 0.3)),
               "one per population, named")
  expect_error(pexcs(pxx, pxn[-1]), "`n` must have one value per value")
  expect_error(pexcs(c(0, 0, 1, 2), c(0, 0, 3, 4), grp = c(1, 1, 2, 2)),
               "population 1 has no crashes")
})

test_that("pldalr prints, plots and refuses malformed input", {
  p1 <- pldalr(-1, -1.5, par = list(mu = 0, sw = 0.25, sb = 1))
  out <- capture.output(v <- withVisible(print(p1)))
  expect_false(v$visible)
  expect_identical(out[1], "Two-covariance PLDA, 1 dimension, 1 pair")
  p2 <- pldalr(cbind(c(0, 1)), cbind(c(0, 1)),
               par = list(mu = 0, sw = 0.25, sb = 1))
  expect_match(capture.output(print(p2))[1], "1 dimension, 2 pairs$")
  p3 <- pldalr(c(0, 0), c(1, 1), par = list(mu = c(0, 0), sw = diag(2),
                                            sb = diag(2)))
  expect_match(capture.output(print(p3))[1], "2 dimensions, 1 pair$")
  k <- keeps(plot(p1))
  expect_false(k$visible)
  expect_true(k$par)
  expect_identical(k$value, p1)
  par1 <- list(mu = 0, sw = 0.25, sb = 1)
  expect_error(pldalr(NA, 1, par = par1), "`vq` must hold finite numbers")
  expect_error(pldalr(0, 1, par = list(mu = 0, sw = c(1, 2), sb = 1)),
               "`par\\$sw` has the wrong size")
  set.seed(1)
  spk <- rep(1:5, each = 3)
  x <- cbind(rnorm(15))
  expect_error(pldalr(0, 1, x = cbind(x, x), spk = spk),
               "`x` must have 1 columns")
  expect_error(pldalr(0, 1, x = x, spk = spk[-1]),
               "`spk` must give the speaker of each row")
})
