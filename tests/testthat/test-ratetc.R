# ratetc(): the TOC, AUTOC and Qini of six scores by hand, the
# definitions written out, ties, grf's fit (ref/ratetc.txt), the
# half-sample standard error against its definition, and the refusals.

test_that("ratetc: six scores by hand", {
  # in priority order 4, 3, -1, 2, -2, 0: mean 1; running means 4, 3.5,
  # 2, 2, 1.2, 1; TOC 3, 2.5, 1, 1, 0.2, 0
  g <- c(4, 3, -1, 2, -2, 0)
  r <- ratetc(6:1, score = g, q = (1:6) / 6, nboot = 0)
  expect_s3_class(r, "ratetc")
  expect_equal(r$toc$est, c(3, 2.5, 1, 1, 0.2, 0), tolerance = 1e-13)
  expect_equal(r$est$est, c(7.7 / 6, 16 / 36), tolerance = 1e-13)
  expect_equal(r$est$est, c(1.283333, 0.444444), tolerance = 1e-6)
  expect_identical(r$est$term, c("autoc", "qini"))
  expect_true(all(is.na(r$est$se)))
  expect_identical(r$ate, 1)
  # any order of the rows, two-column scores
  o <- c(3, 6, 1, 5, 2, 4)
  expect_equal(ratetc((6:1)[o], score = cbind(0, g)[o, ], q = (1:6) / 6,
                      nboot = 0)$est$est, r$est$est, tolerance = 1e-13)
  # between rows: TOC(0.25) = (4 + 0.5 * 3) / 1.5 - 1
  expect_equal(ratetc(6:1, score = g, q = 0.25, nboot = 0)$toc$est,
               5.5 / 1.5 - 1, tolerance = 1e-13)
})

test_that("ratetc: ties share their mean score", {
  g <- c(4, 3, -1, 2, -2, 0)
  # priorities 3, 3, 2, 2, 2, 1: scores become 3.5, 3.5, -1/3 x 3, 0
  r <- ratetc(c(3, 3, 2, 2, 2, 1), score = g, q = (1:6) / 6, nboot = 0)
  gt <- c(3.5, 3.5, -1 / 3, -1 / 3, -1 / 3, 0)
  toc <- cumsum(gt) / 1:6 - 1
  expect_equal(r$toc$est, toc, tolerance = 1e-13)
  expect_equal(r$est$est, c(mean(toc), mean(1:6 / 6 * toc)),
               tolerance = 1e-13)
  # constant priorities: no ranking, TOC 0
  r0 <- ratetc(rep(1, 6), score = g, nboot = 0)
  expect_equal(r0$est$est, c(0, 0), tolerance = 1e-13)
  expect_equal(r0$toc$est, rep(0, 10), tolerance = 1e-13)
})

test_that("ratetc: scores from nuisances, bootstrap, grf", {
  set.seed(8)
  n <- 400
  x <- runif(n)
  d <- rbinom(n, 1, 0.5)
  y <- d * 2 * x + rnorm(n)
  g <- 1 + d * (y - 1) / 0.5 - (1 - d) * y / 0.5
  r <- ratetc(x, y, d, m1 = 1, m0 = 0, ps = 0.5, nboot = 100, seed = 3)
  o <- order(x, decreasing = TRUE)
  toc <- cumsum(g[o]) / seq_len(n) - mean(g)
  expect_equal(r$est$est, c(mean(toc), mean(seq_len(n) / n * toc)),
               tolerance = 1e-12)
  expect_equal(r$toc$est, toc[seq(40, 400, 40)], tolerance = 1e-12)
  # the half-sample standard error from its definition, same draws
  set.seed(3)
  b <- replicate(100, {
    i <- sample.int(n, 200)
    oi <- order(x[i], decreasing = TRUE)
    mean(cumsum(g[i][oi]) / 1:200 - mean(g[i]))
  })
  expect_equal(r$est$se[1], sd(b), tolerance = 1e-12)
  expect_equal(r$est$z[1], r$est$est[1] / sd(b), tolerance = 1e-12)
  expect_equal(r$est$p[1], 2 * pnorm(-abs(r$est$est[1] / sd(b))),
               tolerance = 1e-12)
  expect_equal(r$est$hi[1], r$est$est[1] + qnorm(0.975) * sd(b),
               tolerance = 1e-12)
  # true AUTOC of tau = 2x ranked by x: int_0^1 (2 - u) du - 1 = 0.5;
  # Qini: int u (1 - u) du = 1/6
  expect_lt(abs(r$est$est[1] - 0.5), 4 * r$est$se[1])
  expect_lt(abs(r$est$est[2] - 1 / 6), 4 * r$est$se[2])
  # a reversed rule has the opposite sign
  expect_lt(ratetc(-x, score = g, nboot = 0)$est$est[1], 0)
  set.seed(1)
  a <- runif(1)
  set.seed(1)
  ratetc(x, score = g, nboot = 5)
  expect_identical(runif(1), a)
  expect_silent({
    pdf(NULL)
    plot(r)
    dev.off()
  })
  expect_output(print(r), "ratetc: rank-weighted average treatment")
  # rank_average_treatment_effect.fit() of grf (estimate and bootstrap
  # error), stored in ref/ratetc.txt by dev/ref/ratetc.R
  f <- refget("ratetc")
  expect_equal(c(sum(x), sum(g)), f$inp, tolerance = 1e-12,
               info = "inputs changed")
  for (k in 1:2) {
    e <- f[[c("AUTOC", "QINI")[k]]]
    expect_equal(r$est$est[k], e[1], tolerance = 1e-10)
    expect_lt(abs(r$est$se[k] / e[2] - 1), 0.3)
  }
  expect_equal(r$toc$est, f$toc, tolerance = 1e-10)
  xt <- round(x, 1)
  expect_equal(ratetc(xt, score = g, nboot = 0)$est$est[1], f$round,
               tolerance = 1e-10)
})

test_that("ratetc: refusals", {
  g <- c(4, 3, -1, 2, -2, 0)
  expect_error(ratetc(1:5, score = g), "ratetc: `pri` must have one value")
  expect_error(ratetc(c(1:5, NA), score = g),
               "ratetc: `pri` must be finite, with no missing values")
  expect_error(ratetc(1:3, score = g[1:3]),
               "ratetc: at least four rows are needed, got 3")
  expect_error(ratetc(1:6, score = g, q = c(0.5, 1.2)),
               "ratetc: `q` must be above 0 and at most 1")
  expect_error(ratetc(1:6, score = g, q = 0), "ratetc: `q` must be positive")
  expect_error(ratetc(1:6, score = g, nboot = 1.5),
               "ratetc: `nboot` must be a whole number")
  expect_error(ratetc(1:6), "ratetc: `y` must be numeric, got NULL")
  expect_error(ratetc(1:6, score = g, seed = "a"), "ratetc: `seed` must be")
})
