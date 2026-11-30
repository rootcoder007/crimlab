# cfrst(): honesty across folds and within trees, the estimate and the
# little-bag variance recomputed in R from the stored forest by the
# formulas of the help, the AIPW scores, grf's values (ref/cfrst.txt), the
# refusals.

# The forest of one fold as cfrst() grows it, for the checks below.
cfone <- function(x, yr, dr, ntree = 20, minnode = 5, frac = 0.5,
                  hon = TRUE, seed = 7) {
  .pqcfr("cfrst", x, yr, dr, c(ntree, ncol(x), minnode, frac, hon + 0,
                               0.05, seed))
}

# The leaf (or deepest ancestor with estimation rows) of row xr in tree t.
cfleaf <- function(f, t, xr) {
  at <- f$off[t] + 1L
  use <- NA_integer_
  repeat {
    if (f$st[5L * (at - 1L) + 1L] > 0) use <- at
    j <- f$var[at]
    if (j < 0L) break
    at <- (if (xr[j + 1L] <= f$thr[at]) f$lc[at] else f$rc[at]) + 1L
  }
  use
}

# tau and var at one row by the formulas of the help.
cfhand <- function(f, xr) {
  nt <- length(f$off) - 1L
  lv <- t(vapply(seq_len(nt), function(t) {
    k <- cfleaf(f, t, xr)
    s <- f$st[5L * (k - 1L) + 1:5]
    s[2:5] / s[1L]
  }, numeric(4)))
  a <- colMeans(lv)
  if (f$reg == 1L) {
    th <- a[2L]
    psi <- lv[, 2L] - th
  } else {
    den <- a[3L] - a[1L]^2
    th <- (a[4L] - a[1L] * a[2L]) / den
    mu <- a[2L] - a[1L] * th
    p1 <- lv[, 4L] - lv[, 3L] * th - lv[, 1L] * mu
    p2 <- lv[, 2L] - lv[, 1L] * th - mu
    psi <- (p1 - a[1L] * p2) / den
  }
  gb <- (psi[c(TRUE, FALSE)] + psi[c(FALSE, TRUE)]) / 2
  vb <- mean(gb^2)
  vw <- mean(psi^2) - vb
  v <- vb - vw
  s <- max(vb, vw) * sqrt(2 / length(gb))
  c(th, v + s * dnorm(v / s) / pnorm(v / s))
}

cfdat <- function(n = 400, seed = 3) {
  set.seed(seed)
  x <- matrix(rnorm(n * 3), n)
  d <- rbinom(n, 1, 0.5)
  tau <- 1 + (x[, 2] > 0)
  y <- x[, 1] + d * tau + rnorm(n)
  list(x = x, d = d, y = y, tau = tau, m = x[, 1] + 0.5 * tau)
}

test_that("cfrst: the estimate and variance by the formulas of the help", {
  z <- cfdat(300)
  f <- cfone(z$x, z$y - z$m, z$d - 0.5)
  nx <- z$x[1:6, ]
  k <- .pqcfp("cfrst", f, nx)
  h <- t(apply(nx, 1L, function(r) cfhand(f, r)))
  expect_equal(k[, 1L], h[, 1L], tolerance = 1e-12)
  expect_equal(k[, 2L], h[, 2L], tolerance = 1e-10)
  # the regression forest of effect scores
  g <- z$tau + rnorm(300)
  fr <- cfone(z$x, g, NULL)
  expect_identical(fr$reg, 1L)
  kr <- .pqcfp("cfrst", fr, nx)
  hr <- t(apply(nx, 1L, function(r) cfhand(fr, r)))
  expect_equal(kr, unname(hr), tolerance = 1e-10)
})

test_that("cfrst: honest trees fill leaves with the other half only", {
  z <- cfdat(200)
  for (hon in c(TRUE, FALSE)) {
    f <- cfone(z$x, z$y - z$m, z$d - 0.5, ntree = 6, hon = hon)
    s <- floor(0.5 * 200)
    root <- f$st[5L * f$off[1:6] + 1L]
    expect_equal(root, rep(if (hon) s - ceiling(s / 2) else s, 6),
        tolerance = testthat_tolerance())
    # every estimation row reaches exactly one leaf of each tree
    lf <- which(f$var < 0L)
    tr <- findInterval(lf - 1L, f$off)
    expect_equal(as.vector(tapply(f$st[5L * (lf - 1L) + 1L], tr, sum)),
                 root, tolerance = testthat_tolerance())
  }
  # one row's outcome moved far: in no honest tree does it both move a
  # split and enter the leaf sums (the root's sum of outcomes); without
  # honesty some tree does both
  both <- function(hon) {
    f1 <- cfone(z$x, z$y - z$m, z$d - 0.5, ntree = 20, hon = hon)
    n <- 0L
    for (r in 1:40) {
      y2 <- z$y - z$m
      y2[r] <- y2[r] + 50
      f2 <- cfone(z$x, y2, z$d - 0.5, ntree = 20, hon = hon)
      for (t in 1:20) {
        i1 <- (f1$off[t] + 1L):f1$off[t + 1L]
        i2 <- (f2$off[t] + 1L):f2$off[t + 1L]
        sp <- !identical(list(f1$var[i1], f1$thr[i1]),
                         list(f2$var[i2], f2$thr[i2]))
        es <- f1$st[5L * f1$off[t] + 3L] != f2$st[5L * f2$off[t] + 3L]
        n <- n + (sp && es)
      }
    }
    n
  }
  expect_identical(both(TRUE), 0L)
  expect_gt(both(FALSE), 0L)
})

test_that("cfrst: no row's effect uses an outcome of its own fold", {
  z <- cfdat(400)
  fo <- rep(1:2, length.out = 400)
  a <- cfrst(z$y, z$d, z$x, fo, m = z$m, ps = 0.5, ntree = 40)
  expect_output(print(a))
  y2 <- z$y
  y2[fo == 1] <- y2[fo == 1] + rnorm(200, sd = 3)
  b <- cfrst(y2, z$d, z$x, fo, m = z$m, ps = 0.5, ntree = 40)
  expect_identical(a$tau[fo == 1], b$tau[fo == 1])
  expect_identical(a$var[fo == 1], b$var[fo == 1])
  expect_false(isTRUE(all.equal(a$tau[fo == 2], b$tau[fo == 2])))
  # the same with scores
  g <- cbind(0, z$tau + rnorm(400))
  s1 <- cfrst(x = z$x, fold = fo, score = g, ntree = 40)
  g[fo == 2, 2] <- g[fo == 2, 2] + 10
  s2 <- cfrst(x = z$x, fold = fo, score = g, ntree = 40)
  expect_identical(s1$tau[fo == 2], s2$tau[fo == 2])
  expect_equal(s2$tau[fo == 1], s1$tau[fo == 1] + 10, tolerance = 1e-9)
})

test_that("cfrst: effects, scores and average effect", {
  z <- cfdat(1200, seed = 5)
  fo <- rep(1:3, length.out = 1200)
  r <- cfrst(z$y, z$d, z$x, fo, m = z$m, ps = 0.5, ntree = 200)
  expect_s3_class(r, "cfrst")
  expect_identical(r$mthd, "rlearner")
  expect_gt(cor(r$tau, z$tau), 0.85)
  # the two groups of the true effect, 1 and 2
  expect_equal(mean(r$tau[z$tau == 1]), 1, tolerance = 0.15)
  expect_equal(mean(r$tau[z$tau == 2]), 2, tolerance = 0.15)
  expect_true(all(r$var > 0))
  q <- qnorm(0.975)
  expect_equal(r$lo, r$tau - q * sqrt(r$var), tolerance = 1e-14)
  expect_named(r$imp, paste0("x", 1:3))
  expect_identical(which.max(r$imp), c(x2 = 2L))
  expect_equal(sum(r$imp), 1, tolerance = 1e-12)
  # the AIPW scores as written in the help
  m0 <- z$m - 0.5 * r$tau
  m1 <- z$m + 0.5 * r$tau
  g1 <- m1 + z$d * (z$y - m1) / 0.5
  g0 <- m0 + (1 - z$d) * (z$y - m0) / 0.5
  expect_equal(unname(r$score), unname(cbind(g0, g1)), tolerance = 1e-13)
  expect_equal(r$ate$est, mean(g1 - g0), tolerance = 1e-13)
  expect_equal(r$ate$se, sd(g1 - g0) / sqrt(1200), tolerance = 1e-13)
  expect_equal(r$ate$est, 1.5, tolerance = 0.15)
  # newx is the mean of the fold forests; the same seed, the same forest
  r2 <- cfrst(z$y, z$d, z$x, fo, m = z$m, ps = 0.5, ntree = 200,
              newx = z$x[1:5, ])
  expect_identical(r2$tau, r$tau)
  expect_equal(dim(r2$new), c(5L, 2L), tolerance = testthat_tolerance())
  expect_output(print(r), "cfrst: causal forest, 1200 rows in 3 folds")
})

test_that("cfrst: nuisance forests, scores and R's random state", {
  z <- cfdat(600, seed = 8)
  fo <- rep(1:2, length.out = 600)
  set.seed(42)
  st <- .Random.seed
  r <- cfrst(z$y, z$d, z$x, fo, ntree = 60)
  expect_identical(.Random.seed, st)
  expect_true(all(r$pred[, "ps"] >= 0.01 & r$pred[, "ps"] <= 0.99))
  expect_gt(cor(r$tau, z$tau), 0.5)
  s <- cfrst(x = z$x, fold = fo, score = r$score, ntree = 60)
  expect_identical(s$mthd, "drlearner")
  expect_null(s$pred)
  expect_equal(s$ate$est, r$ate$est, tolerance = 1e-13)
  sv <- cfrst(x = z$x, fold = fo, score = r$score[, 2] - r$score[, 1],
              ntree = 60)
  expect_identical(sv$tau, s$tau)
  expect_identical(colnames(sv$score), "g")
})

test_that("cfrst: grf", {
  z <- cfdat(1500, seed = 11)
  # the predictions and average effect of a causal_forest() of grf (600
  # trees, seed 1), stored in ref/cfrst.txt by dev/ref/cfrst.R
  cf <- refget("cfrst")
  expect_equal(c(sum(z$x), sum(z$y)), cf$inp, tolerance = 1e-12,
               info = "inputs changed")
  fo <- rep(1:5, length.out = 1500)
  r <- cfrst(z$y, z$d, z$x, fo, ntree = 300)
  expect_gt(cor(r$tau, cf$tau), 0.9)
  expect_lt(abs(r$ate$est - cf$ate[1]), 3 * cf$ate[2])
})

test_that("cfrst: refusals", {
  z <- cfdat(100)
  fo <- rep(1:2, 50)
  expect_error(cfrst(z$y, z$d + 1, z$x, fo), "`d` must be 0 or 1")
  expect_error(cfrst(z$y, rep(1, 100), z$x, fo), "both present")
  expect_error(cfrst(z$y, z$d, z$x, rep(1, 100)), "at least two folds")
  expect_error(cfrst(z$y, z$d, z$x, fo, m = z$m), "give both `m` and `ps`")
  expect_error(cfrst(z$y, z$d, z$x, fo, m = z$m, ps = 1),
               "`ps` must be above 0")
  expect_error(cfrst(x = z$x, fold = fo, score = cbind(0, z$y), ps = 0.5),
               "not both")
  expect_error(cfrst(z$y, z$d, z$x, fo, frac = 0.7), "`frac` must be")
  expect_error(cfrst(z$y, z$d, z$x, fo, newx = z$x[, 1:2]),
               "`newx` must have the 3 columns")
  expect_error(cfrst(z$y, z$d, z$x, fo, minnode = 30), "too few rows")
  expect_error(cfrst(z$y, z$d, z$x[1:50, ], fo), "one row per observation")
})
