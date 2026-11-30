# pmeta(): inverse-variance meta-analysis and weighted ANOVA.

t214 <- function() {
  list(y = c(1.31112, 1.72983, 0.92546, 1.87643, 1.49344, 1.22774, 1.08798,
             1.58875, 1.70316, 0.98262, 0.65719, 1.49344),
       w = c(47.6, 33.3, 55.6, 45.5, 47.6, 47.6, 52.6, 41.7, 38.5, 58.8, 66.7,
             55.6),
       m = data.frame(proc = rep(c("SIM", "Seq2", "Seq5"), each = 4),
                      weapon = rep(rep(c("Yes", "No"), each = 2), 3),
                      feature = rep(c("Yes", "No"), 6)))
}

test_that("pmeta reproduces Handbook Table 21.5 from Table 21.4", {
  d <- t214()
  a <- pmeta(d$y, w = d$w, mod = d$m, ord = 2)$anova
  expect_identical(a$term, c("proc", "weapon", "feature", "proc:weapon",
                         "proc:feature", "weapon:feature", "Residuals"))
  expect_equal(a$df, c(2, 1, 1, 2, 2, 1, 2), tolerance = testthat_tolerance())
  # printed sums of squares (two decimals, from rounded inputs)
  expect_lt(max(abs(a$ss - c(8.04, 2.94, 14.72, 0.59, 10.41, 34.80,
                              7.12))), 0.03)
  expect_lt(max(abs(a$p[1:6] - c(0.470, 0.460, 0.179, 0.923, 0.406,
                                 0.089))), 0.0015)
  # independent: lm() with weights and its sequential anova()
  dd <- d$m
  dd$y <- d$y
  ref <- stats::anova(stats::lm(y ~ proc + weapon + feature + proc:weapon +
                                  proc:feature + weapon:feature, dd,
                                weights = d$w))
  expect_equal(a$ss, ref[["Sum Sq"]], tolerance = 1e-10)
  expect_equal(a$p[1:6], ref[["Pr(>F)"]][1:6], tolerance = 1e-10)
})

test_that("pmeta fixed and DerSimonian-Laird pooling by hand", {
  y <- c(0.2, 0.5, 0.1, 0.4, 0.9)
  s <- c(0.1, 0.2, 0.15, 0.1, 0.3)
  v <- 1 / s^2
  f <- pmeta(y, se = s)
  expect_no_error(drw(plot(f)))
  m <- sum(v * y) / sum(v)
  expect_equal(f$pool$est, m, tolerance = 1e-14)
  expect_equal(f$pool$se, sqrt(1 / sum(v)), tolerance = 1e-14)
  q <- sum(v * (y - m)^2)
  expect_equal(f$het$q, q, tolerance = 1e-12)
  expect_equal(f$het$i2, max(0, (q - 4) / q), tolerance = 1e-12)
  t2 <- max(0, (q - 4) / (sum(v) - sum(v^2) / sum(v)))
  expect_equal(f$het$tau2, t2, tolerance = 1e-12)
  r <- pmeta(y, se = s, method = "dl")
  ws <- 1 / (s^2 + t2)
  expect_equal(r$pool$est, sum(ws * y) / sum(ws), tolerance = 1e-14)
  expect_equal(r$pool$se, sqrt(1 / sum(ws)), tolerance = 1e-14)
  z <- stats::qnorm(0.975)
  expect_equal(c(r$pool$lo, r$pool$hi), r$pool$est + c(-z, z) * r$pool$se,
               tolerance = 1e-14)
  # rma(method = "DL") of metafor, stored in ref/pmeta.txt by
  # the generator dev/ref/pmeta.R
  mr <- refget("pmeta")
  expect_equal(r$pool$est, mr$est, tolerance = 1e-10)
  expect_equal(r$het$tau2, mr$tau2, tolerance = 1e-10)
})

test_that("pmeta meta-regression with known variances", {
  y <- c(0.2, 0.5, 0.1, 0.4, 0.9, 0.3)
  s <- c(0.1, 0.2, 0.15, 0.1, 0.3, 0.2)
  g <- data.frame(g = c("a", "a", "b", "b", "c", "c"))
  r <- pmeta(y, se = s, mod = g)
  v <- 1 / s^2
  x <- stats::model.matrix(~ g, g)
  b <- solve(crossprod(x, x * v), crossprod(x, v * y))
  expect_equal(r$coef$est, unname(drop(b)), tolerance = 1e-12)
  expect_equal(r$coef$se, unname(sqrt(diag(solve(crossprod(x, x * v))))),
               tolerance = 1e-12)
  rss0 <- sum(v * (y - sum(v * y) / sum(v))^2)
  rss1 <- sum(v * (y - x %*% b)^2)
  expect_equal(r$anova$ss, rss0 - rss1, tolerance = 1e-12)
  expect_equal(r$anova$p, stats::pchisq(rss0 - rss1, 2, lower.tail = FALSE),
               tolerance = 1e-12)
  expect_identical(r$test, "chisq")
})

test_that("pmeta edge cases and refusals", {
  expect_equal(pmeta(c(1, 1, 1), se = c(1, 2, 3))$het$tau2, 0,
      tolerance = testthat_tolerance())
  expect_error(pmeta(1, se = 1), "at least two")
  expect_error(pmeta(c(1, 2)), "one of")
  expect_error(pmeta(c(1, 2), se = c(1, 1), w = c(1, 1)), "one of")
  expect_error(pmeta(c(1, 2), w = c(1, 1), method = "dl"), "random")
  expect_error(pmeta(c(1, 2), se = c(1, 0)), "positive")
  expect_error(pmeta(c(1, 2), se = c(1, 1), mod = data.frame(a = 1:3)),
               "one complete row")
  expect_error(pmeta(c(1, 2, 3), w = c(1, 1, 1),
                     mod = data.frame(a = c("x", "y", "z"))), "residual")
  expect_error(pmeta(c(1, 2, 3, 4), se = rep(1, 4),
                     mod = data.frame(a = 1:4, b = 2 * (1:4))), "collinear")
})

test_that("pmeta forest plot", {
  pdf(NULL)
  on.exit(dev.off())
  r <- pmeta(c(0.2, 0.5, 0.1), se = c(0.1, 0.2, 0.15),
             lab = c("A", "B", "C"))
  d <- plot(r)
  expect_identical(d$label, c("A", "B", "C", "Pooled"))
  expect_equal(d$hi[1], 0.2 + stats::qnorm(0.975) * 0.1, tolerance = 1e-14)
})
