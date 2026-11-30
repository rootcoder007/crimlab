# scrlr(): the handbook's worked example (section 20.7: a = 1, b = 2, LR
# 7.39 at 0.5), and each formula of the help computed from its definition.

test_that("scrlr gauss reproduces a = 1, b = 2 and LR(0.5) = 7.39", {
  # class means 0.5 and -1.5, pooled variance (2 + 2) / (6 - 2) = 1
  s <- c(-0.5, 0.5, 1.5)
  d <- c(-2.5, -1.5, -0.5)
  r <- scrlr(0.5, s, d, "gauss")
  expect_equal(unname(r[["par"]]), c(1, 2), tolerance = 1e-14)
  expect_equal(r[["tab"]][["lr"]], exp(2), tolerance = 1e-14)
  expect_equal(round(r[["tab"]][["lr"]], 2), 7.39)
  # the ratio of the two normal densities, equation 20.19
  expect_equal(r[["tab"]][["lr"]],
               stats::dnorm(0.5, 0.5, 1) / stats::dnorm(0.5, -1.5, 1),
               tolerance = 1e-14)
})

test_that("scrlr gauss interval is the delta method of the help", {
  s <- c(0.3, 1.2, 0.8, 2.1, 1.7)
  d <- c(-1.1, -0.2, -1.9, 0.4)
  x <- c(-1, 0.7, 3)
  r <- scrlr(x, s, d, "gauss", level = 0.9)[["tab"]]
  ms <- mean(s)
  md <- mean(d)
  s2 <- (sum((s - ms)^2) + sum((d - md)^2)) / 7
  l <- (ms - md) / s2 * (x - (ms + md) / 2)
  se <- sqrt((x - ms)^2 / (s2 * 5) + (x - md)^2 / (s2 * 4) + 2 * l^2 / 7)
  expect_equal(r[["llr"]], l, tolerance = 1e-13)
  expect_equal(r[["lo"]], exp(l - stats::qnorm(0.95) * se), tolerance = 1e-13)
  expect_equal(r[["hi"]], exp(l + stats::qnorm(0.95) * se), tolerance = 1e-13)
  expect_identical(r[["extrap"]], c(FALSE, FALSE, TRUE))
})

test_that("scrlr logit is glm with equal-prior weights and a sandwich", {
  s <- c(0.3, 1.2, 0.8, 2.1, 1.7, -0.4)
  d <- c(-1.1, -0.2, -1.9, 0.4, 0.9, -0.7, -1.3, 0.1)
  x <- c(-1, 0.5, 2)
  r <- scrlr(x, s, d)
  y <- rep(1:0, c(6, 8))
  w <- rep(c(14 / 12, 14 / 16), c(6, 8))
  g <- suppressWarnings(stats::glm(y ~ c(s, d), family = stats::binomial(),
                                   weights = w))
  expect_equal(unname(r[["par"]]), unname(stats::coef(g)), tolerance = 1e-8)
  z <- cbind(1, c(s, d))
  p <- stats::fitted(g)
  ai <- solve(t(z) %*% diag(w * p * (1 - p)) %*% z)
  v <- ai %*% (t(z) %*% diag(w^2 * (y - p)^2) %*% z) %*% ai
  se <- sqrt(diag(cbind(1, x) %*% v %*% t(cbind(1, x))))
  expect_equal(log(r[["tab"]][["hi"]] / r[["tab"]][["lr"]]),
               stats::qnorm(0.975) * se, tolerance = 1e-7)
  # equal priors: the weights do not change with the class sizes' ratio
  r2 <- scrlr(x, rep(s, 2), d)
  expect_equal(r2[["par"]], r[["par"]], tolerance = 1e-8)
})

test_that("scrlr kde is the ratio of the two kernel densities", {
  s <- c(0.3, 1.2, 0.8, 2.1, 1.7)
  d <- c(-1.1, -0.2, -1.9, 0.4)
  r <- scrlr(c(0, 1), s, d, "kde", bw = c(0.5, 0.7))[["tab"]]
  fs <- stats::density(s, bw = 0.5, from = 0, to = 1, n = 2)$y
  fd <- stats::density(d, bw = 0.7, from = 0, to = 1, n = 2)$y
  expect_equal(r[["lr"]], fs / fd, tolerance = 1e-3) # density() bins
  fk <- function(u) {
    mean(stats::dnorm(u, s, 0.5)) / mean(stats::dnorm(u, d, 0.7))
  }
  want <- vapply(c(0, 1), fk, 0)
  expect_equal(r[["lr"]], want, tolerance = 1e-13)
  expect_true(all(is.na(r[["lo"]])))
  r <- scrlr(0, s, d, "kde")
  expect_equal(unname(r[["par"]]), c(stats::bw.nrd0(s), stats::bw.nrd0(d)),
      tolerance = testthat_tolerance())
})

test_that("scrlr does not depend on the order of the scores", {
  s <- c(0.3, 1.2, 0.8, 2.1, 1.7, -0.4)
  d <- c(-1.1, -0.2, -1.9, 0.4, 0.9, -0.7)
  a <- scrlr(0.2, s, d)[["tab"]]
  b <- scrlr(0.2, rev(s), rev(d))[["tab"]]
  expect_equal(a, b, tolerance = 1e-10)
})

test_that("scrlr refuses bad input", {
  e <- function(expr, m) expect_error(expr, m, fixed = TRUE)
  e(scrlr(0, c(1, 2), c(-1, 0)), "are separated")
  e(scrlr(0, c(1, 2), c(2, 3)), "are separated")
  e(scrlr(0, 1, c(-1, 0)), "at least two scores each")
  e(scrlr(0, c(1, 1), c(1, 1)), "scrlr: the calibration scores do not vary.")
  e(scrlr(0, c(1, 1), c(0, 0), "gauss"),
    "scrlr: the scores do not vary within the classes.")
  e(scrlr(NA, c(1, 2), c(0, 3)), "scrlr: `x` must be finite")
  e(scrlr(0, c(1, 2), c(0, 3), "kde", bw = c(1, 2, 3)),
    "scrlr: `bw` must be one or two numbers.")
  e(scrlr(0, c(1, 2), c(0, 3), level = 1), "scrlr: `level` must be in (0, 1).")
})
