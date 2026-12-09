# Standard errors that cannot be had are said so, never NaN or 1e18 in
# silence: gologt() warns when its Hessian is singular (as ordinal::clm()
# does); qntreg(se = "nid") refuses a singular sandwich (as summary.rq()).

test_that("gologt: a near-collinear pair has finite errors, or a warning", {
  set.seed(1234)
  n <- 240
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + x1 - 0.5 * x2 + rnorm(n)
  d <- data.frame(o = cut(y, c(-Inf, 0, 1.5, Inf)), a = x1,
                  b = x1 + 1e-5 * x2)
  # the columns orthogonalised (src/dstd.h): the Hessian is invertible,
  # clm's log-likelihood and estimate, errors 10 times those at 1e-4
  expect_silent(r <- gologt(d, "o", c("a", "b"), par = c("a", "b")))
  expect_equal(r$fit[["loglik"]], -194.08627202, tolerance = 1e-9)
  expect_equal(r$coef$est[3], 82300.1, tolerance = 1e-6)
  expect_equal(r$coef$se[3], 15028.68, tolerance = 1e-5)
  d$b <- x1 + 1e-4 * x2
  expect_silent(r <- gologt(d, "o", c("a", "b"), par = c("a", "b")))
  expect_equal(r$coef$se[3], 1502.91, tolerance = 1e-5)  # clm: 1502.91
})

test_that("qntreg nid refuses a singular sandwich, in its own words", {
  set.seed(1234)
  n <- 240
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + x1 - 0.5 * x2 + rnorm(n)
  w <- runif(n, 0.5, 2)
  X <- cbind(a = x1, b = c(1, rep(0, n - 1)))
  expect_error(qntreg(y, X, c(0.2, 0.7), se = "nid", w = w),
               "^qntreg: se = \"nid\": the sandwich is singular at tau")
  # iid gives finite errors for the same fit
  r <- qntreg(y, X, c(0.2, 0.7), se = "iid", w = w)
  expect_true(all(is.finite(r$coef$se)))
})
