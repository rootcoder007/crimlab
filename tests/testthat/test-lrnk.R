# svmfit(), mlpfit(), bartfx(): hand cases, definitions computed from the
# results, 'e1071' 1.7 and 'nnet' 7.3 (hard-coded and live), and the exact
# posteriors of conjugate special cases for the sampler.

near <- function(a, b, tol) expect_lt(max(abs(a - b)), tol)

kdat <- function() {
  set.seed(3)
  n <- 150
  x <- matrix(round(rnorm(n * 2), 3), n)
  y <- factor(ifelse(x[, 1]^2 + x[, 2]^2 + rnorm(n, sd = 0.3) > 1.2, "b",
                     "a"))
  list(x = x, y = y)
}

test_that("svmfit: two points and the dual by hand", {
  # two points, one of each class: alpha = 1 / (1 - K) when below the
  # bound, rho = 0 by symmetry, f(x_i) = +-1
  x <- rbind(c(0, 0), c(1, 0))
  f <- svmfit(x, c("a", "b"), cost = 10, gamma = 1, eps = 1e-12)
  K <- exp(-1)
  near(abs(f$coef), rep(1 / (1 - K), 2), 1e-10)
  near(f$rho, 0, 1e-12)
  near(f$dec, c(-1, 1), 1e-10)
  # at a bound below that: alpha = C, f(x_i) = +-C (1 - K)
  f <- svmfit(x, c("a", "b"), cost = 0.5, gamma = 1)
  near(f$dec, c(-0.5, 0.5) * (1 - K), 1e-12)
})

test_that("svmfit: the optimality conditions and the decision values", {
  d <- kdat()
  f <- svmfit(d$x, d$y, cost = 2, gamma = 0.5, cw = c(a = 1, b = 3),
              eps = 1e-10)
  K <- exp(-0.5 * as.matrix(dist(d$x))^2)
  al <- numeric(150)
  al[f$sv] <- abs(f$coef)
  yy <- ifelse(d$y == "b", 1, -1)
  C <- 2 * ifelse(d$y == "b", 3, 1)
  near(sum(yy * al), 0, 1e-12)
  expect_true(all(al >= 0 & al <= C + 1e-12))
  dec <- drop(K %*% (yy * al)) - f$rho
  near(f$dec, dec, 1e-10)
  # KKT: y f >= 1 at alpha = 0, = 1 when free, <= 1 at the bound
  m <- yy * dec
  expect_true(all(m[al == 0] > 1 - 1e-6))
  fr <- al > 1e-9 & al < C - 1e-9
  near(m[fr], 1, 1e-6)
  expect_true(all(m[al >= C - 1e-9] < 1 + 1e-6))
  near(f$obj, 0.5 * sum(outer(yy * al, yy * al) * K) - sum(al), 1e-8)
  expect_identical(predict(f, d$x), f$class)
  near(predict(f, d$x[1:5, ], "dec"), f$dec[1:5], 1e-12)
})

test_that("svmfit: e1071 (hard-coded and live)", {
  d <- kdat()
  f <- svmfit(d$x, d$y, cost = 2, gamma = 0.5, eps = 1e-8)
  # svm(x, y, scale = FALSE, kernel = "radial", gamma = 0.5, cost = 2,
  # tolerance = 1e-8): rho and the number of support vectors
  near(f$rho, -1.640641, 5e-6)
  expect_identical(length(f$sv), 50L)
  skip_if_not_installed("e1071")
  for (cw in list(c(a = 1, b = 1), c(a = 1, b = 4))) {
    e <- e1071::svm(d$x, d$y, scale = FALSE, kernel = "radial", gamma = 0.5,
                    cost = 2, tolerance = 1e-8, class.weights = cw)
    f <- svmfit(d$x, d$y, cost = 2, gamma = 0.5, cw = cw, eps = 1e-8)
    de <- attr(predict(e, d$x, decision.values = TRUE), "decision.values")
    near(f$dec, de[, 1], 1e-5)
    near(f$rho, e$rho, 1e-5)
    expect_identical(sort(f$sv), sort(as.integer(e$index)))
  }
})

test_that("svmfit: weights, refusals", {
  d <- kdat()
  f <- svmfit(d$x, d$y, w = rep(c(1, 0), 75), eps = 1e-10)
  g <- svmfit(d$x[c(TRUE, FALSE), ], d$y[c(TRUE, FALSE)], eps = 1e-10)
  near(f$rho, g$rho, 1e-10)
  expect_output(print(f), "radial kernel")
  expect_error(svmfit(d$x, rep(1:3, 50)), "two classes")
  expect_error(svmfit(d$x, d$y, cost = 0), "`cost`")
  expect_error(svmfit(d$x, d$y, cw = c(a = 1, b = -1)), "`cw` must be")
  expect_error(svmfit(data.frame(g = letters[1:150]), d$y), "categorical")
  expect_warning(svmfit(d$x, d$y, maxit = 2), "no convergence")
})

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
  skip_if_not_installed("nnet")
  for (s in 1:2) {
    w0 <- runif(16, -0.5, 0.5)
    e <- nnet::nnet(x, yb, size = 3, Wts = w0, decay = 0.05, entropy = TRUE,
                    trace = FALSE, weights = W, maxit = 200)
    a <- mlpfit(x, yb, 3, "binomial", decay = 0.05, w = W, wts = w0,
                maxit = 200)
    near(a$wts, e$wts, 1e-8)
    near(a$fit, drop(fitted(e)), 1e-9)
    e <- nnet::nnet(x, yc, size = 3, Wts = w0, decay = 0.05, linout = TRUE,
                    trace = FALSE, maxit = 200)
    b <- mlpfit(x, yc, 3, wts = w0, decay = 0.05, maxit = 200)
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

test_that("bartfx: one tree that cannot split is the conjugate model", {
  set.seed(4)
  n <- 25
  x <- cbind(a = runif(n))
  y <- round(rnorm(n, 1, 2), 2)
  f <- bartfx(x, y, ntree = 1, ndpost = 20000, nskip = 500, base = 1e-12,
              seed = 3)
  # the exact posterior means of f and sigma, by integrating over sigma^2
  sc <- diff(range(y))
  ys <- (y - min(y)) / sc - 0.5
  S <- sum(ys)
  Q <- sum(ys^2)
  t2 <- 0.25^2
  lam <- (sd(y) / sc)^2 * qchisq(0.1, 3) / 3
  lp <- function(s2) {
    -2.5 * log(s2) - 3 * lam / (2 * s2) - (n - 1) / 2 * log(s2) -
      0.5 * log(s2 + n * t2) - (Q - t2 * S^2 / (s2 + n * t2)) / (2 * s2)
  }
  g <- exp(seq(log(1e-4), log(10), length.out = 20001))
  lw <- lp(g) + log(g)
  wt <- exp(lw - max(lw))
  em <- sum(wt * t2 * S / (g + n * t2)) / sum(wt)
  es <- sum(wt * sqrt(g)) / sum(wt)
  near(mean(f$fit$est), (em + 0.5) * sc + min(y), 0.012)
  near(mean(f$sigma), es * sc, 0.012)
  expect_true(all(abs(f$fit$est - f$fit$est[1]) < 1e-12))
  # probit: E Phi(c + mu) under the exact posterior of mu
  yb <- rbinom(n, 1, 0.3)
  g2 <- bartfx(x, yb, "binomial", ntree = 1, ndpost = 20000, nskip = 500,
               base = 1e-12, seed = 3)
  c0 <- qnorm(mean(yb))
  h <- function(m) {
    dnorm(m, 0, 1.5) * pnorm(c0 + m)^sum(yb) * pnorm(-(c0 + m))^(n - sum(yb))
  }
  ex <- integrate(function(m) h(m) * pnorm(c0 + m), -10, 10)$value /
    integrate(h, -10, 10)$value
  near(mean(g2$fit$est), ex, 0.003)
  expect_equal(g2$off, c0)
})

test_that("bartfx: without information the trees follow the prior", {
  # weights near 0: the likelihood is flat, so a tree is a single leaf with
  # the prior probability 1 - base
  set.seed(5)
  x <- cbind(a = runif(200))
  f <- bartfx(x, rnorm(200), w = rep(1e-12, 200), ntree = 1, ndpost = 20000,
              nskip = 100, base = 0.5, numcut = 9, seed = 2)
  one <- apply(f$dtr, 1L, function(v) diff(range(v)) < 1e-12)
  near(mean(one), 0.5, 0.02)
})

test_that("bartfx: summaries from the draws, a step, seeds, refusals", {
  set.seed(2)
  n <- 200
  x <- cbind(a = runif(n), b = runif(n))
  mu <- 2 * (x[, 1] > 0.5)
  y <- mu + rnorm(n, sd = 0.3)
  f <- bartfx(x, y, ntree = 50, ndpost = 400, nskip = 200, level = 0.9,
              newx = x[1:5, ])
  near(f$fit$est, colMeans(f$dtr), 1e-12)
  near(f$fit$lo, apply(f$dtr, 2, quantile, 0.05, names = FALSE), 1e-12)
  near(f$pred$est, f$fit$est[1:5], 1e-12)
  expect_lt(sqrt(mean((f$fit$est - mu)^2)), 0.2)
  expect_gt(mean(f$fit$lo < mu & mu < f$fit$hi), 0.8)
  expect_identical(bartfx(x, y, ntree = 5, ndpost = 20, seed = 9)$dtr,
                   bartfx(x, y, ntree = 5, ndpost = 20, seed = 9)$dtr)
  expect_output(print(f), "50 trees, 400 draws")
  expect_error(bartfx(x, rep(1, n)), "`y` is constant")
  expect_error(bartfx(x, y, base = 1), "strictly between")
  expect_error(bartfx(x, y, "binomial"), "two classes")
})
