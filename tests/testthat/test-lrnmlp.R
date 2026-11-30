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
  # by dev/ref/lrnk.R)
  rk <- refget("lrnk")
  expect_equal(c(sum(x), sum(yb)), rk$inp[2:3], tolerance = 1e-12,
               info = "inputs changed")
  for (e in rk$mlp) {
    a <- mlpfit(x, yb, 3, "binomial", decay = 0.05, w = W, wts = e$w0,
                maxit = 200)
    near(a$wts, e$wts, 1e-8)
    near(a$fit, e$fit, 1e-9)
    b <- mlpfit(x, yc, 3, wts = e$w0, decay = 0.05, maxit = 200)
    near(b$value, e$value, 1e-8)
  }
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
