# rdloc() and rddens() against their formulas.

test_that("rdloc() with a window is the OLS jump with HC1 errors", {
  set.seed(5)
  d <- data.frame(r = runif(400, -1, 1))
  d$y <- 1 + 0.8 * d$r + 0.5 * (d$r >= 0) + rnorm(400, 0, 0.3)
  f <- rdloc(d, "y", "r", bw = "user", h = 0.4, kern = "uni",
             ci = "conventional")
  expect_output(print(f))
  w <- abs(d$r) <= 0.4
  s <- d[w, ]
  D <- as.numeric(s$r >= 0)
  X <- cbind(1, D, s$r, D * s$r)
  b <- solve(crossprod(X), crossprod(X, s$y))
  e <- s$y - X %*% b
  m <- nrow(X)
  B <- solve(crossprod(X))
  V <- B %*% crossprod(X * c(e)) %*% B
  cv <- f$coef[f$coef$method == "conventional", ]
  expect_equal(cv$est, b[2], tolerance = 1e-10)
  expect_equal(cv$se^2 / (m / (m - ncol(X))), V[2, 2], tolerance = 1e-8)
})

test_that("rddens() theta and se are McCrary's equation 5", {
  set.seed(6)
  r <- runif(2000, -1, 1)
  b <- 0.05
  h <- 0.5
  o <- rddens(r, b = b, h = h)
  j <- floor(r / b)
  js <- seq(min(j), max(j))
  X <- js * b + b / 2
  Y <- as.vector(table(factor(j, js))) / (2000 * b)
  side <- function(s) {
    k <- if (s > 0) X > 0 else X < 0
    wt <- pmax(0, 1 - abs(X[k]) / h)
    coef(lm(Y[k] ~ X[k], weights = wt))[[1]]
  }
  fp <- side(1)
  fm <- side(-1)
  expect_equal(o$tab$theta, log(fp) - log(fm), tolerance = 1e-8)
  expect_equal(o$tab$se, sqrt(24 / 5 / (2000 * h) * (1 / fp + 1 / fm)),
               tolerance = 1e-8)
})
