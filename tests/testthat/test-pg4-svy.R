# svypci(), svyqual() and svymx() recomputed from the formulas of their help.

test_that("svypci() intervals are those of its help", {
  p <- c(0.12, 0.4, 0.03)
  s <- c(0.03, 0.05, 0.02)
  n <- c(150, 80, 400)
  df <- c(30, 20, 60)
  ne <- p * (1 - p) / s^2
  nes <- pmin(ne * (qt(0.975, n - 1) / qt(0.975, df))^2, n)
  x <- p * nes
  b <- svypci(p, s, n, df, method = "beta")
  expect_equal(b$neff, nes, tolerance = 1e-12)
  expect_equal(b$lo, qbeta(0.025, x, nes - x + 1), tolerance = 1e-10)
  expect_equal(b$hi, qbeta(0.975, x + 1, nes - x), tolerance = 1e-10)
  l <- svypci(p, s, n, df, method = "logit")
  h <- qt(0.975, df) * s / (p * (1 - p))
  expect_equal(l$lo, plogis(qlogis(p) - h), tolerance = 1e-12)
  w <- svypci(p, s, n, df, method = "wald")
  expect_equal(w$hi, p + qt(0.975, df) * s, tolerance = 1e-12)
  u <- svypci(p, s, n, df, trunc = FALSE)
  expect_equal(u$neff, ne * (qt(0.975, n - 1) / qt(0.975, df))^2,
               tolerance = 1e-12)
})

test_that("svyqual() applies the rule of its help", {
  g <- svyqual(cv = c(10, 20, 40, 10, 10), n = c(20, 20, 20, 5, 20),
               d = c(60, 60, 60, 60, 30))
  expect_identical(g, c("acceptable", "marginal", "unacceptable",
                        "unacceptable", "unacceptable"))
})

test_that("svymx() mean and its linearised variance are those of its help", {
  set.seed(1)
  n <- 60
  h <- rep(1:3, each = 20)
  ps <- paste(h, rep(1:5, each = 4, times = 3))
  w <- runif(n, 1, 3)
  y <- rnorm(n, h)
  r <- svymx(y, w = w, strata = h, psu = ps, stat = "mean")
  mu <- sum(w * y) / sum(w)
  u <- w * (y - mu) / sum(w)
  ut <- tapply(u, ps, sum)
  hs <- tapply(h, ps, `[`, 1)
  v <- 0
  for (k in 1:3) {
    uk <- ut[hs == k]
    v <- v + length(uk) / (length(uk) - 1) * sum((uk - mean(uk))^2)
  }
  expect_equal(r$est$est, mu, tolerance = 1e-12)
  expect_equal(r$est$se, sqrt(v), tolerance = 1e-12)
  expect_equal(r$est$lo, mu - qt(0.975, 15 - 3) * sqrt(v), tolerance = 1e-12)
  expect_equal(r$des$effn, sum(w)^2 / sum(w^2), tolerance = 1e-12)
})
