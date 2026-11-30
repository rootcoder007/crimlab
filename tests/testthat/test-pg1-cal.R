# The formulas of the calaud, scrdsp, catcal and cateq pages, from their
# definitions.

test_that("calaud: ranks, gaps, Spearman and the between sum of squares", {
  set.seed(3)
  ar <- rep(letters[1:8], each = 3)
  rk <- runif(24)
  oc <- rbinom(24, 1, 0.4)
  gp <- rep(rep(c("x", "y"), 4), each = 3)
  r <- calaud(ar, rk, oc, gp, nperm = 0)
  rs <- tapply(rk, ar, mean)
  rt <- tapply(oc, ar, mean)
  R <- rank(-rs)
  Q <- rank(-rt)
  g <- Q - R
  expect_equal(r$areas$gap, unname(g[r$areas$area]),
      tolerance = testthat_tolerance())
  expect_equal(unname(r$spear["rho"]), cor(R, Q), tolerance = 1e-14)
  expect_equal(unname(r$spear["s"]), sum((R - Q)^2),
      tolerance = testthat_tolerance())
  ga <- tapply(rep(c("x", "y"), 4), letters[1:8], identity)
  gh <- tapply(g, ga[names(g)], mean)
  mh <- table(ga)
  expect_equal(unname(r$between["ss"]), sum(mh * gh^2), tolerance = 1e-12)
})

test_that("scrdsp: gaps with the pooled variance, ANOVA and Welch", {
  set.seed(7)
  g <- rep(c("x", "y", "z"), c(10, 12, 8))
  s <- rnorm(30, c(x = 0, y = 0.5, z = 1)[g])
  r <- scrdsp(s, g, ref = "x")
  m <- tapply(s, g, mean)
  v <- tapply(s, g, var)
  n <- table(g)
  sp2 <- sum((n - 1) * v) / (30 - 3)
  se <- sqrt(sp2 * (1 / n + 1 / n[["x"]]))
  expect_equal(r$tab$gap[2:3], as.numeric(m[2:3] - m[1]), tolerance = 1e-14)
  expect_equal(r$tab$lo[2], unname(m[2] - m[1] - qt(0.975, 27) * se[2]),
               tolerance = 1e-12)
  a <- anova(lm(s ~ g))
  expect_equal(unname(r$anova["f"]), a$`F value`[1], tolerance = 1e-12)
  w <- oneway.test(s ~ g)
  expect_equal(unname(r$welch["f"]), unname(w$statistic), tolerance = 1e-12)
  expect_equal(unname(r$welch["df2"]), unname(w$parameter[2]),
               tolerance = 1e-12)
})

test_that("catcal: no-intercept regression with HC3, one-sided p", {
  set.seed(4)
  n <- 60
  d <- rbinom(n, 1, 0.5)
  tau <- rnorm(n, 1, 0.5)
  y <- 1 + d * tau + rnorm(n)
  m <- rep(1.5, n)
  e <- rep(0.5, n)
  tb <- mean(tau)
  z <- cbind(tb * (d - e), (tau - tb) * (d - e))
  r0 <- y - m
  b <- solve(crossprod(z), crossprod(z, r0))
  u <- drop(r0 - z %*% b)
  zi <- solve(crossprod(z))
  h <- rowSums((z %*% zi) * z)
  v <- zi %*% crossprod(z * (u / (1 - h))) %*% zi
  r <- catcal(y, d, tau, m = m, ps = e)
  expect_equal(r$coef$est, drop(b), tolerance = 1e-12)
  expect_equal(r$coef$se, sqrt(diag(v)), tolerance = 1e-12)
  expect_equal(r$coef$p, pt(drop(b) / sqrt(diag(v)), n - 2,
                            lower.tail = FALSE), tolerance = 1e-12)
})

test_that("cateq: groups by ranks within folds, means and HC2 errors", {
  set.seed(5)
  n <- 100
  tau <- rnorm(n)
  fold <- rep(1:2, 50)
  sc <- tau + rnorm(n)
  r <- cateq(tau, fold, score = sc, q = 4, nrep = 0)
  gr <- integer(n)
  for (k in 1:2) {
    i <- fold == k
    gr[i] <- pmin(4, ceiling(4 * rank(tau[i]) / sum(i)))
  }
  expect_equal(r$group, gr, tolerance = testthat_tolerance())
  th <- tapply(sc, gr, mean)
  se <- sqrt(tapply(sc, gr, var) / table(gr))
  expect_equal(r$grp$est, unname(as.numeric(th)), tolerance = 1e-14)
  expect_equal(r$grp$se, unname(as.numeric(se)), tolerance = 1e-14)
})
