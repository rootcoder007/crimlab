# Faults found by the tests job, each fixed in the code: the inputs that
# showed them, with the values the fixed code must give.

test_that("coxphr() refuses weights whose likelihood overflows", {
  tm <- 1:11
  ev <- c(1, 1, 1, 1, rep(0, 7))
  x <- c(0, 1, 0, 1, rep(0, 7))
  # the estimate does not depend on the scale of the weights
  est <- coxphr(tm, ev, x)$coef$est
  expect_equal(coxphr(tm, ev, x, w = rep(1e300, 11))$coef$est, est,
               tolerance = 1e-8)
  for (w in c(1e306, 1e308)) {
    expect_error(coxphr(tm, ev, x, w = rep(w, 11)),
                 "`w` is too large: the log partial likelihood overflows")
  }
})

test_that("dynprb() gives only its own warning for a separated panel", {
  # -H is not positive definite at the start; the curvature of the modes
  # stays positive, so no NaN warning leaks from sqrt()
  d <- data.frame(id = rep(1:5, each = 3), time = rep(1:3, 5),
                  y = c(0, 1, 0, 1, 0, 0, 0, 0, 0, 1, 1, 1, 0, 0, 0))
  w <- new.env()
  w$m <- character()
  withCallingHandlers(
    dynprb(d, "id", "y"),
    warning = function(e) {
      w$m <- c(w$m, conditionMessage(e))
      invokeRestart("muffleWarning")
    }
  )
  expect_length(w$m, 1L)
  expect_match(w$m, "the information matrix is not positive definite")
})

test_that("gtmp() keeps a match probability below the double range", {
  expect_equal(gtmp(p = 1e-200, hom = TRUE)$log10mp, -400,
               tolerance = 1e-14)
  r <- gtmp(p = cbind(a = 1e-200, b = 1e-180), hom = TRUE,
            w = c(a = 0.5, b = 0.5))
  expect_equal(r$sub$log10mp, c(-400, -360), tolerance = 1e-14)
  expect_equal(r$sub$post, c(1e-40, 1), tolerance = 1e-14)
  expect_equal(r$log10mp, -360 + log10(0.5), tolerance = 1e-14)
})

test_that("itsreg() Poisson stops at the rounding of large counts", {
  y <- c(1, 14, 197, 2768, 38868, 545746, 7662818, 107593635, 1510722379,
         21212055048)
  expect_no_warning(r <- itsreg(y, at = 7, mthd = "poisson"))
  expect_true(r$conv)
})

test_that("smacf() starts from its seed on the plain path", {
  set.seed(3)
  D <- as.matrix(dist(matrix(rnorm(20), 10)))
  expect_identical(smacf(D, seed = 42)$coords, smacf(D)$coords)
  # the start is the normal draw of the seed, as set.seed() takes it
  set.seed(7)
  X0 <- matrix(rnorm(20), 10)
  # the kernel's normal draws equal R's to the last bit only without fused
  # multiply-adds (arm64 fuses them); the iterations then agree to 1e-10
  expect_equal(smacf(D, seed = 7)$coords, smacf(D, init = X0)$coords,
               tolerance = 1e-10)
  expect_false(identical(smacf(D, seed = 7)$coords, smacf(D)$coords))
})

test_that("jpipe() labels its one group all without grp", {
  r <- jpipe(num = c(5, 7, 6, 9, 8, 10), den = c(20, 22, 19, 25, 24, 26),
             win = 3)
  expect_identical(unique(r$group), "all")
})
