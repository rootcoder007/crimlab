# dnnfit(): back-propagated gradients against finite differences, and
# fits from given starting weights.

# the objective in plain R (an independent reference for the core's)
.tobj <- function(th, X, Y, w, dims, fam, act, decay) {
  A <- X
  at <- 0
  L <- length(dims) - 1L
  for (l in seq_len(L)) {
    k <- (dims[l] + 1) * dims[l + 1L]
    W <- matrix(th[at + seq_len(k)], dims[l] + 1)
    at <- at + k
    z <- cbind(1, A) %*% W
    A <- if (l == L) z else if (act == "logistic") 1 / (1 + exp(-z)) else
      pmax(z, 0)
  }
  ls <- switch(fam,
               gaussian = rowSums((Y - A)^2),
               binomial = pmax(A, 0) + log1p(exp(-abs(A))) - Y * A,
               multinom = {
                 mx <- apply(A, 1L, max)
                 mx + log(rowSums(exp(A - mx))) - rowSums(Y * A)
               })
  sum(w * ls) + decay * sum(th^2)
}

set.seed(21)
dx <- matrix(rnorm(40), 20)
dims <- c(2, 3, 2, 1)
nw <- sum((dims[-4] + 1) * dims[-1])

test_that("the gradient is the derivative of the objective", {
  w <- runif(20, 0.5, 2)
  th0 <- rnorm(nw, sd = 0.5)
  Ys <- list(gaussian = cbind(rnorm(20)),
             binomial = cbind(rbinom(20, 1, 0.5)))
  for (fam in names(Ys)) {
    for (act in c("logistic", "relu")) {
      f0 <- dnnfit(dx, Ys[[fam]][, 1], size = c(3, 2), fam = fam, act = act,
                   decay = 0.1, w = w, wts = th0, maxit = 0)
      g <- f0$grad
      expect_equal(f0$value, .tobj(th0, dx, Ys[[fam]], w, dims, fam, act,
                                   0.1), tolerance = 1e-12)
      num <- vapply(seq_len(nw), function(k) {
        e <- replace(numeric(nw), k, 1e-6)
        (.tobj(th0 + e, dx, Ys[[fam]], w, dims, fam, act, 0.1) -
           .tobj(th0 - e, dx, Ys[[fam]], w, dims, fam, act, 0.1)) / 2e-6
      }, 0)
      expect_equal(g, num, tolerance = 1e-5)
    }
  }
  d3 <- c(2, 4, 3)
  n3 <- sum((d3[-3] + 1) * d3[-1])
  s3 <- sample(rep(0:2, length.out = 20))
  Y3 <- outer(s3, 0:2, "==") * 1
  t3 <- rnorm(n3)
  g <- dnnfit(dx, s3, size = 4, fam = "multinom", w = w, wts = t3,
              maxit = 0)$grad
  num <- vapply(seq_len(n3), function(k) {
    e <- replace(numeric(n3), k, 1e-6)
    (.tobj(t3 + e, dx, Y3, w, d3, "multinom", "logistic", 0) -
       .tobj(t3 - e, dx, Y3, w, d3, "multinom", "logistic", 0)) / 2e-6
  }, 0)
  expect_equal(g, num, tolerance = 1e-5)
})

test_that("a fit from given weights lowers the objective", {
  y <- sin(dx[, 1]) + dx[, 2]
  th0 <- rnorm(nw, sd = 0.3)
  f <- dnnfit(dx, y, size = c(3, 2), wts = th0, maxit = 300, decay = 0.01)
  expect_output(print(f))
  expect_lt(f$value, .tobj(th0, dx, cbind(y), rep(1, 20), dims,
                            "gaussian", "logistic", 0.01))
  expect_equal(f$value, .tobj(unlist(f$wts), dx, cbind(y), rep(1, 20),
                               dims, "gaussian", "logistic", 0.01),
                                   tolerance = testthat_tolerance())
  expect_equal(predict(f, dx), f$fit, tolerance = testthat_tolerance())
  yc <- factor(sample(c("a", "b", "c"), 20, TRUE))
  m <- suppressWarnings(dnnfit(dx, yc, size = 3, fam = "multinom",
              wts = rnorm((2 + 1) * 3 + (3 + 1) * 3), maxit = 50))
  expect_equal(rowSums(m$fit), rep(1, 20), tolerance = testthat_tolerance())
  expect_identical(levels(m$class), c("a", "b", "c"))
  expect_error(dnnfit(dx, y, size = 3, wts = 1:3), "must have 13 values")
  expect_output(print(f), "hidden layers of 3, 2 units")
})

test_that("the kept model forecasts as predict() does, from JSON too", {
  yc <- factor(rep(c("a", "b"), 10))
  f <- suppressWarnings(dnnfit(dx, yc, size = c(2, 2),
                                fam = "binomial", maxit = 20, seed = 3))
  expect_identical(f$port$kind, "dnnfit")
  expect_equal(lrprd(lrmdl(f), dx)$pred, predict(f, dx), tolerance = 1e-14)
  expect_identical(lrprd(f, dx, "class")$pred, f$class)
  g <- suppressWarnings(dnnfit(dx, yc, size = c(2, 2),
                                fam = "binomial", maxit = 20, seed = 3))
  expect_identical(g$wts, f$wts)
})
