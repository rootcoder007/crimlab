# Step halving and iteration caps of Newton-type fits, reached by data
# built so that the branch is taken whatever the rounding: a step that
# overshoots the maximum by a wide margin, or iterations that converge
# too slowly to settle within the cap.

test_that("coxphr() halves a Newton step that overshoots", {
  # one covariate, two events: at time 1 among ten zeros and the one,
  # at time 2 the one among nine zeros. Log partial likelihood
  # l(b) = -log(e^b + 10) + b - log(e^b + 9).
  tm <- 1:11
  ev <- c(1, 1, rep(0, 9))
  x <- c(0, 1, rep(0, 9))
  ll <- function(b) -log(exp(b) + 10) + b - log(exp(b) + 9)
  u0 <- -1 / 11 + 1 - 1 / 10
  i0 <- 10 / 121 + 9 / 100
  # the whole first step from 0 lowers the likelihood by about 0.16
  expect_lt(ll(u0 / i0), ll(0) - 0.1)
  f <- coxphr(tm, ev, x)
  b <- stats::optimize(ll, c(-5, 10), maximum = TRUE, tol = 1e-12)$maximum
  expect_identical(f$conv, 1L)
  expect_equal(f$coef$est, b, tolerance = 1e-6)
  h <- (ll(b + 1e-4) - 2 * ll(b) + ll(b - 1e-4)) / 1e-8
  expect_equal(f$coef$se, sqrt(-1 / h), tolerance = 1e-4)
})

test_that("acatlg() halves a Newton step that overshoots", {
  # all slopes free on one binary covariate: the fit reproduces the
  # proportions of each group, so the estimates are known exactly; the
  # second Newton step lowers the log-likelihood by about 1.4
  n0 <- c(18, 10, 1)
  n1 <- c(1, 1, 4)
  d <- data.frame(
    y = factor(rep(c("a", "b", "c", "a", "b", "c"), c(n0, n1)),
               c("a", "b", "c")),
    x = rep(c(0, 1), c(sum(n0), sum(n1)))
  )
  r <- acatlg(d, "y", "x")
  a <- log(n0[-1] / n0[-3])
  b <- log(n1[-1] / n1[-3]) - a
  expect_identical(r$fit[["conv"]], 1)
  expect_equal(r$coef$est, c(a, b), tolerance = 1e-8)
  ll <- sum(n0 * log(n0 / sum(n0))) + sum(n1 * log(n1 / sum(n1)))
  expect_equal(r$fit[["loglik"]], ll, tolerance = 1e-10)
})

test_that("mnlogt() halves a Newton step that overshoots", {
  # six levels, one holding 46 of the 51 rows in each group: from the
  # start (every probability 1/6) the second Newton step lowers the
  # log-likelihood by about 11
  lv <- letters[1:6]
  k <- c(46, 1, 1, 1, 1, 1)
  d <- data.frame(y = factor(rep(c(lv, lv), c(k, k)), lv),
                  x = rep(0:1, each = 51))
  r <- mnlogt(d, "y", "x")
  expect_identical(r$fit[["conv"]], 1)
  it <- r$coef$term == "(Intercept)"
  expect_equal(r$coef$est[it], rep(log(1 / 46), 5), tolerance = 1e-8)
  expect_equal(r$coef$est[!it], rep(0, 5), tolerance = 1e-8)
  expect_equal(r$fit[["loglik"]], 2 * sum(k * log(k / 51)),
               tolerance = 1e-10)
})

test_that("itsreg() warns when Prais-Winsten does not settle", {
  # the fixed-point iteration of rho contracts by about 0.94 a step:
  # after 200 steps rho still moves by about 2e-7, far above 1e-10
  y <- c(2.244, 3.27, 4.948, 4.126, 4.226, 3.754, 0.922, -0.481, 0.04,
         -0.533, -0.312, 0.65, -0.217, 0.146, 0.044, -1.089)
  expect_warning(
    r <- itsreg(y, at = 5, mthd = "pw"),
    "the Prais-Winsten iterations did not converge"
  )
  expect_gt(r$rho, 0.43)
  expect_lt(r$rho, 0.44)
})

test_that("vgfit() reports a fit that ran out of evaluations", {
  # three points and three variogram parameters: the simplex keeps
  # descending the ridge of the Gaussian model until its cap
  p <- cbind(c(0.414, 0.571, 0.336), c(0.487, 0.855, 0.751))
  v <- c(-0.698, 0.391, 0.613)
  r <- vgfit(p, v = v, model = "gaussian")
  expect_false(r$conv)
  expect_gt(r$nfn, 800)
  expect_output(print(r), "(not converged)", fixed = TRUE)
})
