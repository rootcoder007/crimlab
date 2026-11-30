# dnnfit(): back-propagated gradients against finite differences, and
# fits from given starting weights.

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
      g <- .dngrad(th0, dx, Ys[[fam]], w, dims, fam, act, 0.1)
      num <- vapply(seq_len(nw), function(k) {
        e <- replace(numeric(nw), k, 1e-6)
        (.dnobj(th0 + e, dx, Ys[[fam]], w, dims, fam, act, 0.1) -
           .dnobj(th0 - e, dx, Ys[[fam]], w, dims, fam, act, 0.1)) / 2e-6
      }, 0)
      expect_equal(g, num, tolerance = 1e-5)
    }
  }
  d3 <- c(2, 4, 3)
  n3 <- sum((d3[-3] + 1) * d3[-1])
  Y3 <- outer(sample(0:2, 20, TRUE), 0:2, "==") * 1
  t3 <- rnorm(n3)
  g <- .dngrad(t3, dx, Y3, w, d3, "multinom", "logistic", 0)
  num <- vapply(seq_len(n3), function(k) {
    e <- replace(numeric(n3), k, 1e-6)
    (.dnobj(t3 + e, dx, Y3, w, d3, "multinom", "logistic", 0) -
       .dnobj(t3 - e, dx, Y3, w, d3, "multinom", "logistic", 0)) / 2e-6
  }, 0)
  expect_equal(g, num, tolerance = 1e-5)
})

test_that("a fit from given weights lowers the objective", {
  y <- sin(dx[, 1]) + dx[, 2]
  th0 <- rnorm(nw, sd = 0.3)
  f <- dnnfit(dx, y, size = c(3, 2), wts = th0, maxit = 300, decay = 0.01)
  expect_lt(f$value, .dnobj(th0, dx, cbind(y), rep(1, 20), dims,
                            "gaussian", "logistic", 0.01))
  expect_equal(f$value, .dnobj(unlist(f$wts), dx, cbind(y), rep(1, 20),
                               dims, "gaussian", "logistic", 0.01))
  expect_equal(predict(f, dx), f$fit)
  yc <- factor(sample(c("a", "b", "c"), 20, TRUE))
  m <- suppressWarnings(dnnfit(dx, yc, size = 3, fam = "multinom",
              wts = rnorm((2 + 1) * 3 + (3 + 1) * 3), maxit = 50))
  expect_equal(rowSums(m$fit), rep(1, 20))
  expect_identical(levels(m$class), c("a", "b", "c"))
  expect_error(dnnfit(dx, y, size = 3, wts = 1:3), "must have 13 values")
  expect_output(print(f), "hidden layers of 3, 2 units")
})
