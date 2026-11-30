test_that("gpdmle GPD matches an independent maximisation", {
  set.seed(11)
  x <- c(rexp(400, 0.4), 10 + rexp(30, 0.1))
  r <- gpdmle(x, u = 4, rp = c(50, 500))
  expect_output(print(r))
  expect_no_error(drw(plot(r)))
  y <- x[x > 4] - 4
  nl <- function(t) {
    s <- exp(t[1])
    xi <- t[2]
    w <- 1 + xi * y / s
    if (any(w <= 0)) return(1e10)
    length(y) * log(s) + (1 + 1 / xi) * sum(log(w))
  }
  o <- optim(c(0, 0.2), nl, method = "BFGS", control = list(reltol = 1e-14))
  expect_equal(unname(r$par$est), c(exp(o$par[1]), o$par[2]),
               tolerance = 1e-5)
  expect_equal(r$loglik, -o$value, tolerance = 1e-8)
  expect_true(r$conv)
  # return level formula, eq. 4.13
  s <- r$par$est[1]
  xi <- r$par$est[2]
  z <- length(y) / length(x)
  expect_equal(r$rl$est, 4 + s / xi * ((c(50, 500) * z)^xi - 1),
               tolerance = 1e-12)
  # standard errors from the inverse of a finite-difference information
  h <- optimHess(c(s, xi), function(p) {
    w <- 1 + p[2] * y / p[1]
    length(y) * log(p[1]) + (1 + 1 / p[2]) * sum(log(w))
  })
  expect_equal(r$par$se, sqrt(diag(solve(h))), tolerance = 1e-3)
})

test_that("gpdmle exponential excesses give a shape near 0", {
  set.seed(5)
  r <- gpdmle(rexp(5000, 2), u = 0.5, rp = 100)
  expect_lt(abs(r$par$est[2]), 0.06)
  expect_equal(r$par$est[1], 0.5, tolerance = 0.06)
})

test_that("gpdmle GEV matches an independent maximisation", {
  set.seed(7)
  m <- apply(matrix(rexp(50 * 60), 60), 1, max)
  r <- gpdmle(m, type = "gev", rp = c(10, 100))
  nl <- function(t) {
    s <- exp(t[2])
    z <- (m - t[1]) / s
    w <- 1 + t[3] * z
    if (any(w <= 0)) return(1e10)
    length(m) * log(s) + (1 + 1 / t[3]) * sum(log(w)) + sum(w^(-1 / t[3]))
  }
  o <- optim(c(4, 0, 0.05), nl, method = "BFGS",
             control = list(reltol = 1e-14))
  expect_equal(r$loglik, -o$value, tolerance = 1e-7)
  e <- r$par$est
  yp <- -log(1 - 1 / c(10, 100))
  expect_equal(r$rl$est, e[1] - e[2] / e[3] * (1 - yp^(-e[3])),
               tolerance = 1e-12)
})

test_that("gpdmle refusals", {
  expect_error(gpdmle(1:10), "`u` is needed")
  expect_error(gpdmle(1:10, u = 8), "fewer than 5")
  expect_error(gpdmle(1:4, type = "gev"), "fewer than 5")
  expect_error(gpdmle(rep(2, 6), type = "gev"), "constant")
  expect_error(gpdmle(1:100, u = 50, rp = 1), "mean spacing")
})

test_that("gpdmle return-level gradient at xi = 0 is the limit", {
  v <- matrix(c(0.1, 0.01, 0.01, 0.02), 2)
  a <- .gprl(c(sigma = 2, xi = 0), v, 200, "gpd", 1, 0.1, 1000)
  b <- .gprl(c(sigma = 2, xi = 1e-5), v, 200, "gpd", 1, 0.1, 1000)
  expect_equal(a$se, b$se, tolerance = 1e-4)
  m <- log(20)
  g <- c(2 / 0.1, m, 2 * m^2 / 2)
  vv <- rbind(c(0.1 * 0.9 / 1000, 0, 0), cbind(0, v))
  expect_equal(a$se, sqrt(drop(g %*% vv %*% g)), tolerance = 1e-12)
  w <- diag(c(0.05, 0.1, 0.02))
  a <- .gprl(c(mu = 1, sigma = 2, xi = 0), w, 50, "gev", NULL, 1, 1)
  b <- .gprl(c(mu = 1, sigma = 2, xi = 1e-5), w, 50, "gev", NULL, 1, 1)
  expect_equal(a$se, b$se, tolerance = 1e-4)
})
