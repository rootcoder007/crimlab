# The formulas of the exprspplr() page, computed from their definitions.

test_that("exprspplr: cross-fitted theta, sandwich se, type-7 interval", {
  set.seed(3)
  n <- 40
  d <- data.frame(x1 = rnorm(n), x2 = runif(n))
  d$e <- 1 + d$x1 + rnorm(n)
  d$y <- 2 + 0.5 * d$e - d$x2 + rnorm(n)
  d$y[c(5, 17)] <- NA
  # theta and se on a sample of rows, folds by position
  fit <- function(rows) {
    m <- length(rows)
    k <- wseed(1, sample(rep_len(1:5, m)))
    s <- d[rows, ]
    u <- v <- numeric(m)
    for (f in 1:5) {
      te <- k == f
      xt <- cbind(1, s$x1[!te], s$x2[!te])
      xs <- cbind(1, s$x1[te], s$x2[te])
      u[te] <- s$y[te] - xs %*% qr.solve(xt, s$y[!te])
      v[te] <- s$e[te] - xs %*% qr.solve(xt, s$e[!te])
    }
    th <- sum(v * u) / sum(v^2)
    c(th, sqrt(sum(v^2 * (u - th * v)^2)) / sum(v^2))
  }
  ok <- stats::complete.cases(d)
  r <- exprspplr(d, "y", "e", c("x1", "x2"), nboot = 12, rstate = 7)
  f0 <- fit(which(ok))
  expect_equal(r$ate, f0[1], tolerance = 1e-10)
  expect_equal(r$seana, f0[2], tolerance = 1e-10)
  idx <- wseed(7, lapply(1:12, function(b) {
    sample.int(n, n, replace = TRUE)
  }))
  bt <- vapply(idx, function(i) fit(i[ok[i]])[1], 0)
  expect_equal(r$nboot, 12L, tolerance = testthat_tolerance())
  expect_equal(r$seboot, sqrt(sum((bt - mean(bt))^2) / 11),
               tolerance = 1e-10)
  q7 <- function(p) {
    x <- sort(bt)
    h <- 1 + (length(x) - 1) * p
    x[floor(h)] + (h - floor(h)) * (x[ceiling(h)] - x[floor(h)])
  }
  expect_equal(c(r$cilobs, r$ciupbs), c(q7(0.025), q7(0.975)),
               tolerance = 1e-10)
})
