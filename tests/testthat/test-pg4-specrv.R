# specrv(): each specification's estimate, standard errors and interval,
# and the three summaries with their p-values, recomputed in R.

test_that("specrv() specifications and summaries are those of its help", {
  set.seed(7)
  n <- 60
  d <- data.frame(t = rbinom(n, 1, 0.5), a = runif(n), b = rpois(n, 2),
                  c = rnorm(n))
  d$y1 <- 0.4 * d$t + 0.2 * d$b + rnorm(n) * (1 + d$t)
  d$y2 <- 0.1 * d$t + rnorm(n)
  for (se in c("hc1", "iid")) {
    s <- specrv(d, c("y1", "y2"), "t", x = "c", opt = c("a", "b"),
                se = se, level = 0.9, nsim = 50, seed = 3)
    sub <- list(character(0), "a", "b", c("a", "b"))
    k <- 0
    for (yy in c("y1", "y2")) for (u in sub) {
      k <- k + 1
      xm <- cbind(1, as.matrix(d[, c("c", u), drop = FALSE]))
      rd <- lm.fit(xm, d$t)$residuals
      ry <- lm.fit(xm, d[[yy]])$residuals
      b <- sum(rd * ry) / sum(rd^2)
      e <- ry - b * rd
      nu <- n - ncol(xm) - 1
      v <- if (se == "hc1") n / nu * sum(rd^2 * e^2) / sum(rd^2)^2 else
        sum(e^2) / nu / sum(rd^2)
      f <- lm(d[[yy]] ~ xm[, -1] + d$t)
      expect_equal(s$spec$est[k], unname(coef(f)[length(coef(f))]),
                   tolerance = 1e-10)
      expect_equal(s$spec$se[k], sqrt(v), tolerance = 1e-10)
      tt <- b / sqrt(v)
      expect_equal(s$spec$p[k], 2 * pt(-abs(tt), nu), tolerance = 1e-10)
      expect_equal(s$spec$lo[k], b - qt(0.95, nu) * sqrt(v),
                   tolerance = 1e-10)
    }
    est <- s$spec$est
    sg <- if (median(est) >= 0) 1 else -1
    expect_equal(s$sign, sg, tolerance = testthat_tolerance())
    ob <- c(median(est), sum(s$spec$p < 0.1 & sg * est > 0),
            sum(s$spec$stat) / sqrt(8))
    expect_equal(s$test$obs, ob, tolerance = 1e-12)
    ds <- s$dist[stats::complete.cases(s$dist), , drop = FALSE]
    pv <- c((1 + sum(sg * ds[, 1] >= sg * ob[1] - 1e-9 * abs(ob[1]))),
            (1 + sum(ds[, 2] >= ob[2])),
            (1 + sum(sg * ds[, 3] >= sg * ob[3] - 1e-9 * abs(ob[3])))) /
      (1 + nrow(ds))
    expect_equal(s$test$p, pv, tolerance = 1e-12)
  }
})
