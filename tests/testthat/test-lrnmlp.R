# Tests of R/lrnmlp.R (moved here from test-lrnk.R).

near <- function(a, b, tol) expect_lt(max(abs(a - b)), tol)

test_that("mlpfit: the objective, its gradient and nnet", {
  set.seed(1)
  n <- 80
  x <- matrix(round(rnorm(n * 3), 3), n)
  yb <- rbinom(n, 1, plogis(x[, 1] - x[, 2]^2))
  yc <- round(sin(x[, 1]) + x[, 2] + rnorm(n, sd = 0.2), 3)
  W <- rep(c(1, 2), n / 2)
  w0 <- runif(16, -0.5, 0.5)
  # the objective at the start (maxit = 0) from the definition
  fw <- function(th, x, ent) {
    h <- plogis(cbind(1, x) %*% matrix(th[1:12], 4))
    o <- drop(cbind(1, h) %*% th[13:16])
    if (ent) plogis(o) else o
  }
  a <- mlpfit(x, yb, 3, "binomial", decay = 0.05, w = W, wts = w0, maxit = 0)
  expect_output(print(a))
  p <- fw(w0, x, TRUE)
  near(a$value, -sum(W * (yb * log(p) + (1 - yb) * log(1 - p))) +
         0.05 * sum(w0^2), 1e-10)
  near(a$fit, p, 1e-14)
  b <- mlpfit(x, yc, 3, decay = 0.05, wts = w0, maxit = 0)
  near(b$value, sum((yc - fw(w0, x, FALSE))^2) + 0.05 * sum(w0^2), 1e-10)
  # nnet(x, y, size = 3, Wts = w0, decay = 0.05, ...), hard-coded value
  a <- mlpfit(x, yb, 3, "binomial", decay = 0.05, w = W, wts = w0,
              maxit = 200)
  near(a$value, 66.92989, 5e-5)
  near(predict(a, x), a$fit, 1e-14)
  # nnet() of nnet from two more starts (stored with them in ref/lrnk.txt
  # by dev/ref/lrnk.R). BFGS stops where its path stops, and the path
  # follows the last digits of exp() and log(): the bounds are the next
  # power of ten above the largest difference measured over builds with
  # gcc, fused multiply-adds, clang and libc++, musl, x87 and SSE2 on
  # 32 bits, and a libm 1 ulp off in four ways (mlpfit's help, The
  # finish). The iteration count follows the path and is not compared.
  rk <- refget("lrnk")
  expect_equal(c(sum(x), sum(yb)), rk$inp[2:3], tolerance = 1e-12,
               info = "inputs changed")
  for (e in rk$mlp) {
    a <- mlpfit(x, yb, 3, "binomial", decay = 0.05, w = W, wts = e$w0,
                maxit = 200)
    near(a$wts, e$wts, 1e-11)  # 5.9e-12 at most
    near(a$fit, e$fit, 1e-11)  # 5.4e-12
    b <- mlpfit(x, yc, 3, wts = e$w0, decay = 0.05, maxit = 200)
    near(b$value, e$value, 1e-10)  # 1.7e-11
  }
})

# The gradient of E by back-propagation, written here apart from the C++
# code: x (n x p), 0/1 or numeric y, weights W, decay, ent for entropy.
mlpgr <- function(th, x, y, W, decay, ent, h) {
  p <- ncol(x)
  A <- matrix(th[seq_len(h * (p + 1))], p + 1)
  cc <- th[h * (p + 1) + seq_len(h + 1)]
  z <- plogis(cbind(1, x) %*% A)
  o <- drop(cbind(1, z) %*% cc)
  d <- if (ent) W * (plogis(o) - y) else 2 * W * (o - y)
  gc <- drop(crossprod(cbind(1, z), d))
  e <- (d %o% cc[-1L]) * z * (1 - z)
  c(crossprod(cbind(1, x), e), gc) + 2 * decay * th
}

test_that("mlpfit: the Newton finish", {
  set.seed(1)
  n <- 80
  x <- matrix(round(rnorm(n * 3), 3), n)
  yb <- rbinom(n, 1, plogis(x[, 1] - x[, 2]^2))
  yc <- round(sin(x[, 1]) + x[, 2] + rnorm(n, sd = 0.2), 3)
  W <- rep(c(1, 2), n / 2)
  rk <- refget("lrnk")
  for (e in rk$mlp) {
    cs <- list(list(y = yb, fam = "binomial", w = W, ent = TRUE),
               list(y = yc, fam = "gaussian", w = rep(1, n), ent = FALSE))
    for (s in cs) {
      a <- mlpfit(x, s$y, 3, s$fam, decay = 0.05, w = s$w, wts = e$w0,
                  maxit = 200)
      b <- mlpfit(x, s$y, 3, s$fam, decay = 0.05, w = s$w, wts = e$w0,
                  maxit = 200, finish = "newton")
      expect_identical(c(a$finish, b$finish), c("bfgs", "newton"))
      expect_length(b$notes, 0)
      expect_identical(b$iter, a$iter)
      # no worse than BFGS, and the gradient at rounding: BFGS leaves it
      # at 1.7e-5 or more, Newton at 4.6e-14 at most over the builds
      expect_lte(b$value, a$value)
      g <- mlpgr(b$wts, x, s$y, s$w, 0.05, s$ent, 3)
      expect_lt(max(abs(g)), 1e-13)
      expect_gt(max(abs(mlpgr(a$wts, x, s$y, s$w, 0.05, s$ent, 3))),
                1e3 * max(abs(g)))
      # another BFGS stopping point (reltol 1e-12, 2e-8 away in the
      # weights) reaches the same weights to rounding: the end point does
      # not depend on the path (1.2e-14 and 1.3e-15 at most)
      d <- mlpfit(x, s$y, 3, s$fam, decay = 0.05, w = s$w, wts = e$w0,
                  maxit = 200, reltol = 1e-12, finish = "newton")
      expect_identical(d$finish, "newton")
      expect_lt(max(abs(d$wts - b$wts) / pmax(abs(b$wts), 1)), 1e-13)
      near(d$fit, b$fit, 1e-14)
    }
  }
  # BFGS stopped by maxit: no Newton finish, and the result says so
  x1 <- cbind(a = c(-2, -1, 0, 1, 2, 3))
  f <- suppressWarnings(mlpfit(x1, 1:6, 2, maxit = 2, finish = "newton"))
  expect_identical(f$finish, "bfgs")
  expect_match(f$notes, "did not converge")
  expect_output(print(f), "note: BFGS did not converge")
  expect_identical(mlpfit(x1, 1:6, 2, decay = 0.1)$notes, character(0))
  expect_error(mlpfit(x1, 1:6, finish = "lbfgs"), "finish")
})

test_that("mlpfit: seeds, classes, refusals", {
  x <- cbind(a = c(-2, -1, 0, 1, 2, 3))
  y <- c("n", "n", "y", "n", "y", "y")
  f <- mlpfit(x, y, 2, "binomial", decay = 0.1, seed = 4)
  expect_identical(mlpfit(x, y, 2, "binomial", decay = 0.1, seed = 4), f)
  expect_identical(levels(predict(f, x, "class")), c("n", "y"))
  expect_output(print(f), "one hidden layer of 2 units")
  expect_error(mlpfit(x, y), "must be numbers")
  expect_error(mlpfit(x, 1:6, wts = 1:3), "`wts` must have 7 values")
  expect_error(predict(mlpfit(x, 1:6, decay = 0.1), x, "class"),
               "two classes")
  expect_warning(mlpfit(x, 1:6, size = 3, maxit = 1), "no convergence")
})
