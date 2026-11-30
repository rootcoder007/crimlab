# Quantile regression (qntreg()), checked against rq() of quantreg and its
# summary (values kept here as numbers, and in ref/qntreg.txt), the
# enumeration of every vertex, order statistics, and the
# standard-error formulas written out.

qnw <- function() {
  data.frame(y = c(12, 24, 18, 36, 60, 30, 48, 120, 6, 72, 24, 96),
             x = c(1, 2, 1, 3, 4, 2, 3, 5, 1, 4, 2, 5),
             g = c(0, 0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 1))
}

# 61 rows without ties, built from formulas (no generator)
qnd <- function() {
  i <- 1:61
  d <- data.frame(x1 = (i * sqrt(2)) %% 3, x2 = as.numeric(i %% 4 == 0))
  d$y <- 2 + 1.5 * d$x1 - d$x2 +
    (1 + 0.3 * d$x1) * qt(((i * 17) %% 61 + 0.5) / 61, 5) + sin(i^2) / 50
  d
}

rho <- function(r, tau) sum(r * (tau - (r < 0)))

# the least objective over every fit through p rows
qnbf <- function(X, y, tau) {
  cb <- utils::combn(nrow(X), ncol(X))
  min(apply(cb, 2, function(h) {
    b <- tryCatch(solve(X[h, , drop = FALSE], y[h]), error = function(e) NULL)
    if (is.null(b)) Inf else rho(y - X %*% b, tau)
  }))
}

test_that("qntreg() reproduces the worked example", {
  d <- qnw()
  r <- qntreg(d$y, d[c("x", "g")], se = "iid")
  cf <- matrix(r$coef$est, 3)
  # quantreg's rq(y ~ x + g, tau); unique at 0.25 and 0.75
  expect_equal(cf[, 1], c(-12, 18, 0), tolerance = 1e-10)
  expect_equal(cf[, 3], c(-16, 22, 12), tolerance = 1e-10)
  # at the median several fits share the minimum: the objective decides
  expect_equal(r$fit$obj, c(30, 40, 35), tolerance = 1e-10)
  X <- cbind(1, d$x, d$g)
  for (k in 1:3) {
    tau <- c(0.25, 0.5, 0.75)[k]
    expect_equal(rho(d$y - X %*% cf[, k], tau), r$fit$obj[k],
        tolerance = testthat_tolerance())
    expect_equal(r$fit$obj[k], qnbf(X, d$y, tau), tolerance = 1e-10)
  }
  expect_false(r$fit$uniq[2])
  expect_match(r$notes[1], "tau 0.5: the minimum may not be unique")
  expect_s3_class(r, "qntreg")
  expect_named(r, c("coef", "fit", "eq", "ols", "vcov", "n", "se", "nboot",
                    "seed", "ncl", "level", "notes"))
  expect_equal(r$coef$tau, rep(c(0.25, 0.5, 0.75), each = 3),
      tolerance = testthat_tolerance())
  expect_equal(r$coef$term, rep(c("(Intercept)", "x", "g"), 3),
      tolerance = testthat_tolerance())
  expect_equal(unname(r$ols), unname(coef(lm(y ~ x + g, d))),
      tolerance = testthat_tolerance())
  expect_identical(rownames(r$vcov)[c(1, 5)], c("0.25:(Intercept)", "0.5:x"))
  # tau in any order is reported sorted
  r2 <- qntreg(d$y, d[c("x", "g")], tau = c(0.75, 0.25), se = "iid")
  expect_equal(matrix(r2$coef$est, 3), cf[, c(1, 3)],
      tolerance = testthat_tolerance())
})

test_that("qntreg() finds the minimum over all vertices", {
  # ties, repeated rows and indicator columns: heavy degeneracy
  for (s in 1:6) {
    set.seed(s)
    n <- 14
    X <- cbind(1, rbinom(n, 1, 0.5), sample(0:2, n, TRUE))
    y <- sample(c(6, 12, 18, 24, 36), n, TRUE)
    if (qr(X)$rank < 3) next
    for (tau in c(0.2, 0.5, 0.8)) {
      r <- qntreg(y, X[, -1], tau = tau, se = "iid")
      expect_equal(r$fit$obj, qnbf(X, y, tau), tolerance = 1e-10)
      expect_equal(rho(y - X %*% r$coef$est, tau), r$fit$obj,
          tolerance = testthat_tolerance())
    }
  }
  # one indicator: the quantiles of the two groups, by order statistics
  set.seed(7)
  g <- rep(0:1, c(23, 18))
  y <- round(rexp(41, 0.05), 3)
  for (tau in c(0.1, 0.3, 0.6, 0.9)) {
    q0 <- sort(y[g == 0])[ceiling(23 * tau)]
    q1 <- sort(y[g == 1])[ceiling(18 * tau)]
    r <- qntreg(y, data.frame(g = g), tau = tau, se = "iid")
    expect_equal(r$coef$est, c(q0, q1 - q0), tolerance = 1e-10)
    expect_true(r$fit$uniq)
    # the intercept alone: the quantile of all
    q <- sort(y)[ceiling(41 * tau)]
    expect_equal(r$fit$obj0, rho(y - q, tau), tolerance = testthat_tolerance())
    expect_equal(r$fit$r1, 1 - r$fit$obj / r$fit$obj0,
        tolerance = testthat_tolerance())
  }
})

test_that("qntreg() equals rq() of quantreg on data without ties", {
  d <- qnd()
  r <- qntreg(d$y, d[c("x1", "x2")], tau = c(0.3, 0.7), se = "nid")
  # quantreg 6.1: coef(rq(y ~ x1 + x2, c(.3, .7))) and summary(se = "nid")
  expect_equal(r$coef$est,
               c(1.5528918770, 1.3016799312, -1.1909598950, 2.7153569704,
                 1.6245660317, -1.4330716657), tolerance = 1e-9)
  expect_equal(r$coef$se,
               c(0.51640497336, 0.46401408760, 0.61321412738,
                 0.69180086866, 0.32500771385, 0.50281075495),
               tolerance = 1e-8)
  expect_true(all(r$fit$uniq))
  expect_length(r$notes, 0)
  expect_equal(r$fit$obj, c(37.048363040, 36.625040728), tolerance = 1e-9)
  expect_equal(r$fit$r1, c(0.10826644497, 0.29616276809), tolerance = 1e-9)
  # anova.rq(..., se = "nid"): F times its numerator df
  expect_equal(r$eq$stat, c(0.50337905755, 0.15798651331, 2 * 0.25531231123),
               tolerance = 1e-7)
  expect_identical(r$eq$term, c("x1", "x2", "(all)"))
  expect_equal(r$eq$df, c(1, 1, 2), tolerance = testthat_tolerance())
  expect_equal(r$eq$p, pchisq(r$eq$stat, r$eq$df, lower.tail = FALSE),
      tolerance = testthat_tolerance())
  z <- qnorm(0.975)
  expect_equal(r$coef$lo, r$coef$est - z * r$coef$se,
      tolerance = testthat_tolerance())
  expect_equal(r$coef$p, 2 * pnorm(-abs(r$coef$est / r$coef$se)),
      tolerance = testthat_tolerance())
  expect_equal(r$coef$se, unname(sqrt(diag(r$vcov))),
      tolerance = testthat_tolerance())
  set.seed(12)
  n <- 157
  x <- data.frame(a = rnorm(n), b = rexp(n), c = rbinom(n, 1, 0.37))
  y <- 1 + x$a - x$b + (1 + 0.5 * x$c) * rt(n, 4)
  w <- runif(n, 0.5, 2)
  tau <- c(0.11, 0.42, 0.5, 0.83)
  # rq() and summary.rq() of quantreg, stored in ref/qntreg.txt by
  # the generator dev/ref/qntreg.R
  f <- refget("qntreg")
  expect_equal(c(sum(y), sum(w)), f$inp, tolerance = 1e-12,
               info = "inputs changed")
  r <- qntreg(y, x, tau = tau, se = "nid")
  expect_equal(matrix(r$coef$est, 4), f$est, tolerance = 1e-8)
  expect_equal(matrix(r$coef$se, 4), f$se, tolerance = 1e-7)
  rw <- qntreg(y, x, tau = 0.42, se = "nid", w = w)
  expect_equal(rw$coef$est, f$w$est, tolerance = 1e-8)
  expect_equal(rw$coef$se, f$w$se, tolerance = 1e-7)
  expect_equal(rw$fit$obj, rho(w * f$w$res, 0.42), tolerance = 1e-9)
  # the iid errors: another estimate of the same sparsity, so near
  ri <- qntreg(y, x, tau = 0.42, se = "iid")
  expect_lt(max(abs(ri$coef$se / f$iid - 1)), 0.35)
  # and where the data have ties the objective is no worse than rq()'s
  rt <- qntreg(round(y), x["c"], tau = 0.5, se = "iid")
  expect_lte(rt$fit$obj, f$tie + 1e-9)
})

test_that("qntreg() fits satisfy the duality certificate", {
  d <- qnd()
  X <- cbind(1, d$x1, d$x2)
  w <- 1 + (1:61 %% 4) / 3
  for (tau in c(0.15, 0.5, 0.85)) {
    for (wt in list(rep(1, 61), w)) {
      r <- qntreg(d$y, d[c("x1", "x2")], tau = tau, se = "iid", w = wt)
      Xs <- X * wt
      res <- wt * d$y - drop(Xs %*% r$coef$est)
      h <- which(abs(res) < 1e-9)
      expect_length(h, 3)
      a <- as.numeric(res > 0)
      ah <- solve(t(Xs[h, ]),
                  (1 - tau) * colSums(Xs) - colSums(Xs[-h, ] * a[-h]))
      expect_true(all(ah > 0 & ah < 1))
      # the dual objective equals the primal one
      a[h] <- ah
      expect_equal(sum(wt * d$y * a) - (1 - tau) * sum(wt * d$y), r$fit$obj,
                   tolerance = 1e-9)
      expect_true(r$fit$uniq)
    }
  }
})

test_that("qntreg() standard errors follow their formulas", {
  d <- qnd()
  n <- 61
  X <- cbind(1, d$x1, d$x2)
  tau <- c(0.3, 0.7)
  bw <- function(t) {
    n^(-1 / 3) * qnorm(0.975)^(2 / 3) *
      (1.5 * dnorm(qnorm(t))^2 / (2 * qnorm(t)^2 + 1))^(1 / 3)
  }
  # iid: tau (1 - tau) s^2 (X'X)^-1, s from the residuals' quantiles
  r <- qntreg(d$y, d[c("x1", "x2")], tau = tau, se = "iid")
  xxi <- solve(crossprod(X))
  sp <- vapply(1:2, function(k) {
    e <- d$y - drop(X %*% r$coef$est[(k - 1) * 3 + 1:3])
    e <- e[abs(e) >= sqrt(.Machine$double.eps)]
    expect_length(e, n - 3)
    h <- bw(tau[k])
    diff(quantile(e, c(tau[k] - h, tau[k] + h), names = FALSE)) / (2 * h)
  }, 0)
  expect_equal(r$coef$se[1:3], sqrt(0.21 * sp[1]^2 * diag(xxi)),
               tolerance = 1e-10)
  expect_equal(r$coef$se[4:6], sqrt(0.21 * sp[2]^2 * diag(xxi)),
               tolerance = 1e-10)
  # between the two tau: (min - product) s1 s2 (X'X)^-1
  expect_equal(unname(r$vcov[1:3, 4:6]), 0.09 * sp[1] * sp[2] * xxi,
               tolerance = 1e-10)
  # the tests of equal slopes, from the joint covariance
  b <- r$coef$est
  v <- r$vcov
  R <- rbind(c(0, -1, 0, 0, 1, 0), c(0, 0, -1, 0, 0, 1))
  w1 <- (b[5] - b[2])^2 / (v[2, 2] + v[5, 5] - 2 * v[2, 5])
  expect_equal(r$eq$stat[1], w1, tolerance = 1e-10)
  e <- drop(R %*% b)
  expect_equal(r$eq$stat[3], sum(e * solve(R %*% v %*% t(R), e)),
               tolerance = 1e-10)
  expect_null(qntreg(d$y, d[c("x1", "x2")], tau = 0.4, se = "iid")$eq)
  # nid: the sandwich with the densities from the fits at tau +- h
  r2 <- qntreg(d$y, d[c("x1", "x2")], tau = 0.3, se = "nid")
  h <- bw(0.3)
  bb <- qntreg(d$y, d[c("x1", "x2")], tau = c(0.3 - h, 0.3 + h), se = "iid")
  dy <- drop(X %*% (bb$coef$est[4:6] - bb$coef$est[1:3]))
  fi <- pmax(0, 2 * h / (dy - sqrt(.Machine$double.eps)))
  hi <- solve(crossprod(sqrt(fi) * X))
  expect_equal(unname(r2$vcov), 0.21 * hi %*% crossprod(X) %*% hi,
               tolerance = 1e-9)
  # the level
  r9 <- qntreg(d$y, d[c("x1", "x2")], tau = 0.3, se = "nid", level = 0.9)
  expect_equal(r9$coef$hi, r2$coef$est + qnorm(0.95) * r2$coef$se,
      tolerance = testthat_tolerance())
})

test_that("qntreg() bootstrap is the refits of the drawn rows", {
  d <- qnd()
  x <- d[c("x1", "x2")]
  tau <- c(0.3, 0.7)
  r <- qntreg(d$y, x, tau = tau, nboot = 25, seed = 7)
  expect_identical(r$se, "boot")
  expect_equal(r$nboot, 25, tolerance = testthat_tolerance())
  expect_equal(r$seed, 7, tolerance = testthat_tolerance())
  u <- cunif(25 * 61, 7)
  est <- t(vapply(1:25, function(k) {
    i <- floor(u[(k - 1) * 61 + 1:61] * 61) + 1
    qntreg(d$y[i], x[i, ], tau = tau, se = "iid")$coef$est
  }, numeric(6)))
  expect_equal(unname(r$vcov), cov(est), tolerance = 1e-9)
  expect_equal(r$coef$se, sqrt(diag(cov(est))), tolerance = 1e-9)
  expect_equal(r$coef$est,
               qntreg(d$y, x, tau = tau, se = "iid")$coef$est,
                   tolerance = testthat_tolerance())
  # the seed is honoured, and R's generator when there is none
  expect_identical(qntreg(d$y, x, tau = tau, nboot = 25, seed = 7)$coef,
                   r$coef)
  r8 <- qntreg(d$y, x, tau = tau, nboot = 25, seed = 8)
  expect_false(isTRUE(all.equal(r8$coef$se, r$coef$se)))
  set.seed(3)
  a <- qntreg(d$y, x, tau = 0.5, nboot = 10)
  set.seed(3)
  b <- qntreg(d$y, x, tau = 0.5, nboot = 10)
  expect_identical(a$coef, b$coef)
  expect_equal(a$seed, b$seed, tolerance = testthat_tolerance())
  # whole clusters are drawn with `clus`
  cl <- rep(letters[1:12], length.out = 61)
  x1 <- d["x1"]
  rc <- qntreg(d$y, x1, tau = 0.5, nboot = 20, clus = cl, seed = 5)
  expect_equal(rc$ncl, 12, tolerance = testthat_tolerance())
  rows <- split(1:61, match(cl, unique(cl)))
  uc <- cunif(20 * 12, 5)
  ec <- t(vapply(1:20, function(k) {
    i <- unlist(rows[floor(uc[(k - 1) * 12 + 1:12] * 12) + 1])
    qntreg(d$y[i], x1[i, , drop = FALSE], tau = 0.5, se = "iid")$coef$est
  }, numeric(2)))
  expect_equal(rc$coef$se, sqrt(diag(cov(ec))), tolerance = 1e-9)
  expect_match(capture.output(print(rc))[1], "20 cluster bootstrap samples")
  # many samples: near the analytic errors
  set.seed(1)
  n <- 400
  z <- data.frame(a = rnorm(n))
  y <- 1 + z$a + rnorm(n)
  rb <- qntreg(y, z, tau = 0.5, nboot = 300, seed = 2)
  rn <- qntreg(y, z, tau = 0.5, se = "nid")
  expect_lt(max(abs(rb$coef$se / rn$coef$se - 1)), 0.25)
  # theory: se of the median slope, sqrt(pi / 2) sigma / sqrt(n sxx / n)
  expect_lt(abs(rb$coef$se[2] / (sqrt(pi / 2) / sqrt(sum((z$a - mean(z$a))^2)))
                - 1), 0.25)
})

test_that("qntreg() weights are case weights; order is immaterial", {
  d <- qnd()
  x <- d[c("x1", "x2")]
  w <- rep(c(1, 2, 3), length.out = 61)
  tau <- 0.37
  r <- qntreg(d$y, x, tau = tau, se = "iid", w = w)
  i <- rep(1:61, w)
  r2 <- qntreg(d$y[i], x[i, ], tau = tau, se = "iid")
  expect_equal(r$fit$obj, r2$fit$obj, tolerance = 1e-10)
  expect_equal(r$fit$obj0, r2$fit$obj0, tolerance = 1e-10)
  X <- cbind(1, d$x1, d$x2)
  expect_equal(sum(w * (d$y - X %*% r$coef$est) *
                     (tau - (d$y - X %*% r$coef$est < 0))), r$fit$obj,
                         tolerance = testthat_tolerance())
  expect_equal(unname(r$ols), unname(coef(lm(d$y ~ d$x1 + d$x2, weights = w))),
      tolerance = testthat_tolerance())
  # rows of weight 0 are left out
  w0 <- as.numeric(seq_len(61) %% 5 != 0)
  r3 <- qntreg(d$y, x, tau = tau, se = "nid", w = w0)
  r4 <- qntreg(d$y[w0 > 0], x[w0 > 0, ], tau = tau, se = "nid")
  expect_equal(r3$coef, r4$coef, tolerance = testthat_tolerance())
  expect_equal(r3$n, sum(w0), tolerance = testthat_tolerance())
  # rows shuffled: the unique minimum and its errors do not move
  set.seed(6)
  o <- sample(61)
  a <- qntreg(d$y, x, tau = c(0.3, 0.7), se = "nid")
  b <- qntreg(d$y[o], x[o, ], tau = c(0.3, 0.7), se = "nid")
  expect_equal(b$coef$est, a$coef$est, tolerance = 1e-10)
  expect_equal(b$coef$se, a$coef$se, tolerance = 1e-8)
  expect_equal(b$fit$obj, a$fit$obj, tolerance = 1e-10)
})

test_that("qntreg() takes factors and matrices; exact fits", {
  d <- qnd()
  d$f <- rep(c("lo", "mid", "hi"), length.out = 61)
  r <- qntreg(d$y, d[c("x1", "f")], tau = 0.45, se = "iid")
  expect_identical(r$coef$term, c("(Intercept)", "x1", "flo", "fmid"))
  m <- cbind(x1 = d$x1, flo = d$f == "lo", fmid = d$f == "mid")
  r2 <- qntreg(d$y, m, tau = 0.45, se = "iid")
  expect_equal(r2$coef$est, r$coef$est, tolerance = testthat_tolerance())
  expect_identical(qntreg(d$y, cbind(d$x1), 0.5, se = "iid")$coef$term,
               c("(Intercept)", "V1"))
  # an outcome that is exactly linear: fitted exactly, no density to
  # estimate
  y <- 1 + 2 * d$x1
  p <- qntreg(y, d["x1"], tau = c(0.2, 0.8), se = "iid")
  expect_equal(p$coef$est, c(1, 2, 1, 2), tolerance = 1e-10)
  expect_equal(p$fit$obj, c(0, 0), tolerance = 1e-10)
  expect_equal(p$fit$r1, c(1, 1), tolerance = testthat_tolerance())
  expect_true(all(is.na(p$coef$se)))
  expect_true(any(grepl("no standard errors", p$notes, fixed = TRUE)))
  pn <- qntreg(y, d["x1"], tau = 0.5, se = "nid")
  expect_true(all(is.na(pn$coef$se)))
  # a constant outcome: nothing to explain
  k <- qntreg(rep(3, 61), d["x1"], tau = 0.5, se = "iid")
  expect_equal(k$coef$est, c(3, 0), tolerance = 1e-12)
  expect_true(is.na(k$fit$r1))
  # a bootstrap sample that loses a rare level is left out and counted
  rare <- as.numeric(seq_len(61) == 9 | seq_len(61) == 40)
  rb <- qntreg(d$y, data.frame(x1 = d$x1, rare = rare), tau = 0.5,
               nboot = 30, seed = 1)
  expect_lt(rb$nboot, 30)
  expect_match(rb$notes[length(rb$notes)], "left out: design not of full")
})

test_that("qntreg() refuses bad input in words", {
  d <- qnd()
  x <- d[c("x1", "x2")]
  errs("qntreg", list(
    list("`y` must be finite, with no missing values",
         replace(d$y, 3, NA), x),
    list("`y` must be numeric, got character", as.character(d$y), x),
    list("`y` must have at least one value", numeric(0), x[0, ]),
    list("data frame or numeric matrix with 61 row", d$y, x[-1, ]),
    list("column `x1` of `x` must be finite numbers", d$y,
         data.frame(x1 = replace(d$x1, 1, NA))),
    list("column\\(s\\) x3 of the design: constant, or a combination", d$y,
         data.frame(x, x3 = d$x1 - d$x2)),
    list("column\\(s\\) k of the design", d$y, data.frame(x, k = 1)),
    list("2 row\\(s\\) for 2 columns of the design: too few", d$y[1:2],
         x[1:2, "x1", drop = FALSE]),
    list("`tau` must be distinct numbers strictly between 0 and 1", d$y, x,
         tau = 1),
    list("`tau` must be distinct", d$y, x, tau = c(0.5, 0.5)),
    list("`tau` must be numeric", d$y, x, tau = "a"),
    list("`se` must be one of", d$y, x, se = "rank"),
    list("`nboot` must be between 2 and 1e\\+05", d$y, x, nboot = 1),
    list("`seed` must be one whole number from 0", d$y, x, seed = -1),
    list("`clus` is for the cluster bootstrap", d$y, x, se = "iid",
         clus = rep(1:2, length.out = 61)),
    list("`clus` must give a cluster for every row", d$y, x, clus = 1:3),
    list("`clus` must hold at least two clusters", d$y, x,
         clus = rep(1, 61)),
    list("`w` must have one value per row", d$y, x, w = 1:2),
    list("`w` must be at least 0", d$y, x, w = rep(-1, 61)),
    list("`w` is 0 throughout", d$y, x, w = rep(0, 61)),
    list("`level` must be one number strictly between 0 and 1", d$y, x,
         level = 95)
  ))
})

test_that("plot.qntreg() and print.qntreg() show the process", {
  d <- qnd()
  r <- qntreg(d$y, d[c("x1", "x2")], tau = c(0.2, 0.4, 0.6, 0.8), se = "nid")
  p <- drw(plot(r))
  expect_equal(p$tau, c(0.2, 0.4, 0.6, 0.8))
  k <- r$coef[r$coef$term == "x1", ]
  expect_equal(p$est, k$est, tolerance = testthat_tolerance())
  expect_equal(p$lo, k$lo, tolerance = testthat_tolerance())
  expect_equal(p$hi, k$hi, tolerance = testthat_tolerance())
  expect_equal(p$ols, rep(r$ols[["x1"]], 4), tolerance = testthat_tolerance())
  p2 <- drw(plot(r, term = "x2", main = "trial"))
  expect_equal(p2$est, r$coef$est[r$coef$term == "x2"],
      tolerance = testthat_tolerance())
  expect_error(drw(plot(r, term = "zz")), "`term` must be one of")
  expect_error(drw(plot(structure(list(), class = "qntreg"))),
               "not a complete qntreg result")
  out <- capture.output(q <- print(r))
  expect_identical(q, r)
  expect_match(out[1], "qntreg: quantile regression, 61 rows")
  expect_true(any(grepl("^R1: ", out)))
  expect_true(any(grepl("equal slopes across tau: Wald", out, fixed = TRUE)))
})
