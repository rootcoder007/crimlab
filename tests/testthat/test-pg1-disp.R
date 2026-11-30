# The formulas of the disp pages, from their definitions.

test_that("vodtst: odds ratio against the reference, Woolf interval", {
  d <- c(600, 400, 90)
  n <- c(700, 300, 60)
  r <- vodtst(d, n, ref = 1, level = 0.9)
  rt <- (d / d[1]) / (n / n[1])
  expect_equal(r$ratio, rt, tolerance = 1e-14)
  se <- sqrt(1 / d + 1 / d[1] + 1 / n + 1 / n[1])
  expect_equal(r$lo[2:3], exp(log(rt[2:3]) - qnorm(0.95) * se[2:3]),
               tolerance = 1e-12)
  expect_equal(r$shday, d / sum(d), tolerance = 1e-15)
})

test_that("orrisk: the two risks solve the rate and the odds ratio", {
  for (o in c(0.4, 1, 3.5)) {
    r <- orrisk(o, 0.3, 0.25)
    a <- unname(r["exposed"])
    b <- unname(r["unexposed"])
    expect_equal(0.25 * a + 0.75 * b, 0.3, tolerance = 1e-14)
    expect_equal((a / (1 - a)) / (b / (1 - b)), o, tolerance = 1e-12)
    expect_equal(unname(r["rr"]), a / b, tolerance = 1e-14)
  }
})

test_that("outtst, dspbm, dyadrt: closed forms", {
  q <- c(0.1, 0.4, 0.6, 0.9)
  w <- c(1, 2, 1, 1)
  r <- outtst(q, 0.5, w)
  expect_equal(unname(r["stop"]), 2 / 5, tolerance = testthat_tolerance())
  expect_equal(unname(r["hit"]), (0.6 + 0.9) / 2,
      tolerance = testthat_tolerance())
  b <- dspbm(c(1000, 500), c(100, 80), c(10, 12))
  rd <- (12 / 500) / (10 / 1000)
  expect_equal(b$rd[2], rd, tolerance = 1e-14)
  ct <- matrix(c(5, 3, 2, 4), 2, dimnames = list(c("a", "b"), c("a", "b")))
  p <- c(a = 800, b = 200)
  y <- dyadrt(ct, p)
  E <- outer(p, p) / 1000
  ev <- E[cbind(match(y$off, names(p)), match(y$vic, names(p)))]
  expect_equal(y$rtpair, y$count / ev, tolerance = 1e-14)
  expect_equal(y$rtoff, y$count / p[y$off], tolerance = 1e-14,
               ignore_attr = TRUE)
})
