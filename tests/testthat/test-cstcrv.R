# cstcrv(): the curve and the area of six rows by hand, the trapezoid
# written out, the Qini identity with equal costs, ties, the half-sample
# standard error from its definition, and the refusals.

test_that("cstcrv: six rows by hand", {
  # priority order: scores 4, 3, -1, 2, -2, 0; costs 1, 2, 1, 2, 1, 1
  g <- c(4, 3, -1, 2, -2, 0)
  cs <- c(1, 2, 1, 2, 1, 1)
  r <- cstcrv(6:1, score = g, cost = cs, q = (1:6) / 6, nboot = 0)
  expect_s3_class(r, "cstcrv")
  expect_equal(r$curve$gain, c(4, 7, 6, 8, 6, 6) / 6, tolerance = 1e-13)
  expect_equal(r$curve$cost, c(1, 3, 4, 6, 7, 8) / 6, tolerance = 1e-13)
  # x = (0, 1, 3, 4, 6, 7, 8) / 8, y = (0, 4, 7, 6, 8, 6, 6) / 6:
  # trapezoids sum to 0.96875
  expect_equal(r$est$est, 0.46875, tolerance = 1e-13)
  expect_equal(unname(r$tot), c(1, 8 / 6), tolerance = 1e-13)
  expect_true(is.na(r$est$se))
  o <- c(3, 6, 1, 5, 2, 4)
  r2 <- cstcrv((6:1)[o], score = cbind(1, 1 + g)[o, ], cost = cs[o],
               q = (1:6) / 6, nboot = 0)
  expect_equal(r2$curve, r$curve, tolerance = 1e-13)
  expect_equal(r2$est$est, 0.46875, tolerance = 1e-13)
  # within a row: share 0.25 is 1.5 rows
  r3 <- cstcrv(6:1, score = g, cost = cs, q = 0.25, nboot = 0)
  expect_equal(r3$curve$gain, (4 + 1.5) / 6, tolerance = 1e-13)
  expect_equal(r3$curve$cost, (1 + 1) / 6, tolerance = 1e-13)
  # equal costs: the area is the Qini coefficient over the mean score
  ra <- cstcrv(6:1, score = g, nboot = 0)
  expect_equal(ra$est$est, (16 / 36) / 1, tolerance = 1e-13)
  # ties: scores and costs averaged within a tie
  rt <- cstcrv(c(2, 2, 2, 1, 1, 1), score = g, cost = cs, q = (1:6) / 6,
               nboot = 0)
  expect_equal(rt$curve$gain, cumsum(c(2, 2, 2, 0, 0, 0)) / 6,
               tolerance = 1e-13)
  expect_equal(rt$curve$cost, cumsum(rep(4 / 3, 6)) / 6, tolerance = 1e-13)
  expect_equal(cstcrv(rep(1, 6), score = g, cost = cs, nboot = 0)$est$est,
               0, tolerance = 1e-13)
})

test_that("cstcrv: definitions, bootstrap and the Qini identity", {
  set.seed(9)
  n <- 300
  x <- runif(n)
  d <- rbinom(n, 1, 0.5)
  y <- d * 2 * x + rnorm(n)
  cs <- 1 + 3 * (x > 0.7)
  g <- 1 + d * (y - 1) / 0.5 - (1 - d) * y / 0.5
  pri <- 2 * x / cs
  r <- cstcrv(pri, y, d, m1 = 1, m0 = 0, ps = 0.5, cost = cs, nboot = 60,
              seed = 4)
  o <- order(pri, decreasing = TRUE)
  cg <- cumsum(g[o])
  cc <- cumsum(cs[o])
  expect_equal(r$curve$gain, cg[seq(30, 300, 30)] / n, tolerance = 1e-12)
  expect_equal(r$curve$cost, cc[seq(30, 300, 30)] / n, tolerance = 1e-12)
  ar <- function(g, cs, pri) {
    o <- order(pri, decreasing = TRUE)
    xx <- c(0, cumsum(cs[o])) / sum(cs)
    yy <- c(0, cumsum(g[o])) / sum(g)
    sum(diff(xx) * (yy[-1] + yy[-length(yy)]) / 2) - 0.5
  }
  expect_equal(r$est$est, ar(g, cs, pri), tolerance = 1e-12)
  set.seed(4)
  b <- replicate(60, {
    i <- sample.int(n, 150)
    ar(g[i], cs[i], pri[i])
  })
  expect_equal(r$est$se, sd(b), tolerance = 1e-12)
  expect_equal(r$est$z, r$est$est / sd(b), tolerance = 1e-12)
  expect_equal(r$est$lo, r$est$est - qnorm(0.975) * sd(b),
               tolerance = 1e-12)
  expect_equal(r$curve$lo, r$curve$gain - qnorm(0.975) * r$curve$se,
               tolerance = 1e-12)
  expect_gt(r$curve$se[10], 0)
  # equal costs: area times the mean score is ratetc()'s Qini
  q1 <- ratetc(x, score = g, nboot = 0)
  expect_no_error(drw(plot(q1)))
  a1 <- cstcrv(x, score = g, nboot = 0)
  expect_equal(a1$est$est * a1$tot[["gain"]], q1$est$est[2],
               tolerance = 1e-12)
  # ranking by effect per cost buys more at the same spend than by effect
  f <- function(p) {
    z <- cstcrv(p, score = 2 * x, cost = cs, q = (1:300) / 300, nboot = 0)
    approx(z$curve$cost, z$curve$gain, 0.6)$y
  }
  expect_gt(f(pri), f(2 * x))
  expect_silent({
    pdf(NULL)
    plot(r)
    plot(r, by = "share")
    dev.off()
  })
  expect_output(print(r), "cstcrv: gain and cost of treating by priority")
})

test_that("cstcrv: refusals", {
  g <- c(4, 3, -1, 2, -2, 0)
  expect_error(cstcrv(1:6, score = g, cost = c(1, 1, -1, 1, 1, 1)),
               "cstcrv: `cost` must not be negative")
  expect_error(cstcrv(1:6, score = g, cost = 0),
               "cstcrv: `cost` must be positive for some row")
  expect_error(cstcrv(1:6, score = g, cost = c(1, 2)),
               "cstcrv: `cost` must have one value or one per observation")
  expect_error(cstcrv(1:5, score = g), "cstcrv: `pri` must have one value")
  expect_error(cstcrv(1:3, score = g[1:3]),
               "cstcrv: at least four rows are needed, got 3")
  expect_error(cstcrv(1:6, score = g, q = 2),
               "cstcrv: `q` must be above 0 and at most 1")
  expect_error(cstcrv(c(NA, 2:6), score = g),
               "cstcrv: `pri` must be finite, with no missing values")
  expect_error(plot(cstcrv(1:6, score = g, nboot = 0), by = "x"),
               "cstcrv: `by` must be one of")
})
