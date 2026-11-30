# Tests of R/coxphr.R (moved here from test-evt.R).

cxt <- c(2, 3, 3, 5, 6, 7, 8, 8, 9, 12)

cxe <- c(1, 1, 0, 1, 1, 0, 1, 1, 0, 1)

cxx <- data.frame(
  x = c(1, 0, 1, 1, 0, 0, 1, 0, 0, 1),
  a = c(30, 25, 41, 22, 35, 50, 28, 33, 45, 38)
)

# Freireich et al. (1963): weeks in remission, 6-MP against placebo
gh <- data.frame(
  t = c(6, 6, 6, 7, 10, 13, 16, 22, 23, 6, 9, 10, 11, 17, 19, 20, 25, 32,
        32, 34, 35, 1, 1, 2, 2, 3, 4, 4, 5, 5, 8, 8, 8, 8, 11, 11, 12, 12,
        15, 17, 22, 23),
  e = c(rep(1, 9), rep(0, 12), rep(1, 21)),
  g = rep(c("drug", "placebo"), c(21, 21)),
  stringsAsFactors = FALSE
)

# the log partial likelihood, score and information of the help page,
# term by term: rows (s, t, e, w) of one stratum, covariates X
cxlit <- function(b, s, t, e, w, X, efron = TRUE) {
  p <- ncol(X)
  r <- exp(drop(X %*% b))
  ll <- 0
  U <- numeric(p)
  I <- matrix(0, p, p)
  H <- NULL
  for (tj in sort(unique(t[e == 1]))) {
    D <- which(t == tj & e == 1)
    R <- which(s < tj & tj <= t)
    dj <- length(D)
    wb <- sum(w[D]) / dj
    ll <- ll + sum(w[D] * (X[D, , drop = FALSE] %*% b))
    U <- U + colSums(w[D] * X[D, , drop = FALSE])
    h <- 0
    for (k in if (efron) 0:(dj - 1) else 0) {
      f <- k / dj
      om <- if (efron) wb else dj * wb
      phi <- sum(w[R] * r[R]) - f * sum(w[D] * r[D])
      m <- (colSums(w[R] * r[R] * X[R, , drop = FALSE]) -
              f * colSums(w[D] * r[D] * X[D, , drop = FALSE])) / phi
      S2 <- crossprod(X[R, , drop = FALSE] * (w[R] * r[R]),
                      X[R, , drop = FALSE]) -
        f * crossprod(X[D, , drop = FALSE] * (w[D] * r[D]),
                      X[D, , drop = FALSE])
      ll <- ll - om * log(phi)
      U <- U - om * m
      I <- I + om * (S2 / phi - tcrossprod(m))
      h <- h + om / phi
    }
    H <- c(H, h)
  }
  list(ll = ll, U = U, I = I, H = cumsum(H))
}

test_that("coxphr: Efron and Breslow fits are coxph's", {
  r <- coxphr(cxt, cxe, cxx)
  expect_output(print(r))
  expect_s3_class(r, "coxphr")
  expect_identical(r$coef$term, c("x", "a"))
  expect_equal(r$coef$est, c(-1.13931170039312, -0.231943251905723),
               tolerance = 1e-10)
  expect_equal(r$coef$se, c(1.01887554594894, 0.112826322207809),
               tolerance = 1e-10)
  expect_equal(unname(r$loglik), c(-10.7223859384016, -6.77085744198088),
               tolerance = 1e-12)
  expect_equal(r$test$stat, c(2 * (10.7223859384016 - 6.77085744198088),
                              6.46130743592752, 4.22805194245564),
               tolerance = 1e-10)
  expect_identical(r$test$df, rep(2L, 3L))
  expect_equal(r$zph$chisq, c(0.442574207990656, 0.328236242353956,
                              1.45477461078899), tolerance = 1e-9)
  expect_identical(r$zph$term, c("x", "a", "GLOBAL"))
  expect_equal(unname(r$conc[c("c", "se")]), c(0.8125, 0.104048598452088),
               tolerance = 1e-12)
  expect_equal(r$coef$hr, exp(r$coef$est), tolerance = testthat_tolerance())
  expect_equal(r$coef$lo, exp(r$coef$est - qnorm(0.975) * r$coef$se),
      tolerance = testthat_tolerance())
  expect_identical(c(r$n, r$nevent, r$ncl, r$conv), c(10L, 7L, 0L, 1L))
  expect_identical(r$var, r$nvar)
  b <- coxphr(cxt, cxe, cxx, ties = "breslow")
  expect_equal(b$coef$est, c(-1.08738224968642, -0.222780002740149),
               tolerance = 1e-10)
  expect_equal(b$coef$se, c(1.02116639935808, 0.113242299656725),
               tolerance = 1e-10)
  expect_equal(unname(b$loglik), c(-11.0100680108534, -7.38911599802921),
               tolerance = 1e-12)
  expect_equal(b$test$stat[2:3], c(5.85610821832451, 3.87404847624474),
               tolerance = 1e-10)
  expect_equal(b$zph$chisq, c(0.424162693007231, 0.242260233557519,
                              1.30546056242783), tolerance = 1e-9)
  expect_output(print(r), "coxphr: 10 rows, 7 events; efron ties")
})

test_that("coxphr: the remission data of Freireich et al.", {
  r <- coxphr(gh$t, gh$e, gh["g"])
  expect_identical(r$coef$term, "gplacebo")
  expect_equal(r$coef$est, 1.57212514882907, tolerance = 1e-10)
  expect_equal(r$coef$se, 0.412396717709455, tolerance = 1e-10)
  expect_equal(unname(r$loglik), c(-93.1842699968477, -85.0084245773717),
               tolerance = 1e-12)
  expect_equal(r$test$stat[2L], 17.2465367957166, tolerance = 1e-10)
  expect_equal(r$zph$chisq[1L], 0.022863378052822, tolerance = 1e-8)
  expect_equal(unname(r$conc[c("c", "se")]),
               c(0.690042075736325, 0.0411353889478791), tolerance = 1e-12)
  b <- coxphr(gh$t, gh$e, gh["g"], ties = "breslow")
  expect_equal(b$coef$est, 1.50919141258588, tolerance = 1e-10)
  expect_equal(b$test$stat[2L], 15.9305395640327, tolerance = 1e-10)
  # the placebo indicator given as a number, a logical or a factor
  for (v in list(as.numeric(gh$g == "placebo"), gh$g == "placebo",
                 factor(gh$g))) {
    expect_equal(coxphr(gh$t, gh$e, v)$coef$est, r$coef$est,
        tolerance = testthat_tolerance())
  }
})

test_that("coxphr: clusters, weights, truncation, baseline", {
  cl <- c(1, 1, 2, 2, 3, 3, 4, 4, 5, 5)
  r <- coxphr(cxt, cxe, cxx, clus = cl)
  expect_equal(r$coef$se, c(0.915972393128399, 0.0991789984634763),
               tolerance = 1e-10)
  expect_equal(sqrt(diag(r$nvar)), c(1.01887554594894, 0.112826322207809),
               ignore_attr = TRUE, tolerance = 1e-10)
  expect_identical(r$ncl, 5L)
  w <- coxphr(cxt, cxe, cxx, start = c(0, 1, 0, 2, 3, 0, 4, 2, 5, 6),
              w = c(1, 2, 1, 1.5, 1, 1, 2, 1, 1, 0.5))
  expect_equal(w$coef$est, c(-0.838778181307751, -0.183701116564394),
               tolerance = 1e-10)
  expect_equal(w$coef$se, c(0.979634021469637, 0.10874985599942),
               tolerance = 1e-10)
  expect_equal(unname(w$loglik), c(-13.5099659387043, -10.4113417215298),
               tolerance = 1e-12)
  # the baseline at x = 0, a = 0, as basehaz(centered = FALSE)
  b0 <- coxphr(cxt, cxe, cxx)$base
  expect_identical(b0$time, c(2, 3, 5, 6, 8, 12))
  expect_identical(b0$nevent, c(1L, 1L, 1L, 1L, 2L, 1L))
  expect_equal(b0$nrisk, c(10, 9, 7, 6, 4, 1), tolerance = testthat_tolerance())
  expect_equal(b0$haz, c(150.425174530416, 308.065420067387,
                         612.203537927987, 1357.28051970488,
                         4122.63272456315, 25141.0694912342),
               tolerance = 1e-9)
  expect_equal(b0$surv, exp(-b0$haz), tolerance = testthat_tolerance())
  expect_equal(coxphr(cxt, cxe, cxx)$means, colMeans(cxx),
      tolerance = testthat_tolerance())
  # an integer weight is the row repeated, with Breslow's ties
  k <- c(1, 2, 1, 3, 1, 1, 2, 1, 1, 1)
  i <- rep(seq_along(cxt), k)
  a <- coxphr(cxt, cxe, cxx, w = k, ties = "breslow")
  b <- coxphr(cxt[i], cxe[i], cxx[i, ], ties = "breslow")
  expect_equal(a$coef$est, b$coef$est, tolerance = 1e-10)
  expect_equal(a$coef$se, b$coef$se, tolerance = 1e-10)
})

test_that("coxphr: agrees with survival on synthetic data", {
  set.seed(11)
  n <- 300
  z1 <- rnorm(n)
  z2 <- rbinom(n, 1, 0.4)
  g <- c("a", "b", "c")[1 + (seq_len(n) %% 3)]
  tt <- ceiling(rexp(n, 0.05 * exp(0.6 * z1 - 0.5 * z2)))
  cn <- 5 + (seq_len(n) * 7) %% 36
  tm <- pmin(tt, cn)
  ev <- as.numeric(tt <= cn)
  ww <- runif(n, 0.5, 2)
  cl <- 1 + (seq_len(n) * 13) %% 50
  st <- c("s1", "s2")[1 + (seq_len(n) %% 2)]
  t0 <- pmax(tm - 1 - (seq_len(n) %% 9), 0) - 0.5
  X <- data.frame(z1, z2, g)
  # coxph() of survival (eps 1e-13) with cox.zph(), concordance(), the
  # Schoenfeld residuals and basehaz(), stored in ref/evt.txt by
  # the generator dev/ref/evt.R
  ref <- refget("evt")$cox
  expect_equal(c(sum(z1), sum(tm), sum(ww)), ref$inp, tolerance = 1e-12,
               info = "inputs changed")
  cmp <- function(r, m) {
    expect_equal(r$coef$est, m$est, tolerance = 1e-8)
    expect_equal(r$var, m$var, ignore_attr = TRUE, tolerance = 1e-7)
    expect_equal(unname(r$loglik), m$loglik, tolerance = 1e-10)
    expect_equal(r$test$stat[2L], m$score, tolerance = 1e-8)
    expect_equal(r$zph$chisq, m$zchi, tolerance = 1e-7)
    expect_equal(r$zph$p, m$zp, tolerance = 1e-7)
    expect_equal(r$conc[["c"]], m$conc[1], tolerance = 1e-10)
    expect_equal(r$conc[["se"]], m$conc[2], tolerance = 1e-8)
    s1 <- sort(as.matrix(r$sch[, -(1:2)]))
    expect_equal(s1, m$sch, tolerance = 1e-7)
    if (!is.null(m$nvar)) {
      expect_equal(r$nvar, m$nvar, ignore_attr = TRUE, tolerance = 1e-7)
    }
    b <- m$base
    k <- match(paste(r$base$strata, r$base$time), paste(b$lab, b$time))
    expect_equal(r$base$haz, b$haz[k], tolerance = 1e-7)
  }
  cmp(coxphr(tm, ev, X), ref$efron)
  cmp(coxphr(tm, ev, X, ties = "breslow"), ref$bres)
  cmp(coxphr(tm, ev, X, strata = st, w = ww, clus = cl), ref$strat)
  cmp(coxphr(tm, ev, X, start = t0), ref$entry)
  cmp(coxphr(tm, ev, X, start = t0, strata = st, w = ww, clus = cl,
             ties = "breslow"), ref$all)
  # a covariate that changes over time: each person split at time 6
  late <- tm > 6
  id <- c(seq_len(n), which(late))
  s2 <- c(rep(0, n), rep(6, sum(late))) - 0.5
  e2 <- c(ifelse(late, 0, ev), ev[late])
  t2 <- c(pmin(tm, 6), tm[late])
  X2 <- rbind(cbind(X[c("z1", "z2")], per = 0),
              cbind(X[late, c("z1", "z2")], per = 1))
  X2$zl <- X2$z1 * X2$per
  r <- coxphr(t2, e2, X2[c("z1", "z2", "zl")], start = s2, clus = id)
  expect_equal(r$coef$est, ref$tv$est, tolerance = 1e-8)
  expect_equal(r$coef$se, ref$tv$se, tolerance = 1e-7)
})

test_that("coxphr: order of rows, labels, edge cases", {
  set.seed(2)
  n <- 80
  z <- rnorm(n)
  tm <- round(rexp(n, exp(0.5 * z)), 1)
  ev <- rbinom(n, 1, 0.7)
  st <- rep(c("u", "v"), n / 2)
  cl <- rep(1:20, 4)
  r <- coxphr(tm, ev, z, strata = st, clus = cl)
  o <- sample(n)
  q <- coxphr(tm[o], ev[o], z[o], strata = st[o], clus = cl[o])
  expect_equal(q$coef, r$coef, tolerance = 1e-10)
  expect_equal(q$zph, r$zph, tolerance = 1e-9)
  expect_equal(q$conc, r$conc, tolerance = 1e-10)
  expect_equal(q$base, r$base, tolerance = 1e-10)
  expect_equal(q$lp[order(o)], r$lp, tolerance = 1e-10)
  expect_identical(r$coef$term, "x")
  expect_equal(coxphr(tm, ev == 1, z, strata = factor(st),
                      clus = as.character(cl))$coef, r$coef,
                          tolerance = testthat_tolerance())
  # a matrix without names, a list
  m <- cbind(z, z^2)
  expect_identical(coxphr(tm, ev, unname(m))$coef$term, c("x1", "x2"))
  expect_identical(coxphr(tm, ev, list(a = z, b = st))$coef$term,
                   c("a", "bv"))
  # one event: its covariate against the mean of the risk set
  one <- suppressWarnings(coxphr(c(1, 2, 3, 4), c(0, 1, 0, 0),
                                 c(1, 2, 4, 3)))
  expect_identical(one$nevent, 1L)
  expect_identical(one$conv, 0L)
  # time 0 is allowed
  expect_identical(coxphr(c(0, 1, 2, 3, 4, 5), c(1, 1, 0, 1, 1, 1),
                          c(1, 0, 1, 0, 0, 1))$conv, 1L)
})

test_that("coxphr: a monotone likelihood is reported", {
  tm <- c(1, 2, 3, 4, 5, 6, 7, 8)
  z <- c(8, 7, 6, 5, 4, 3, 2, 1)
  u <- c(1, 0, 1, 1, 0, 1, 0, 0)
  expect_warning(
    r <- coxphr(tm, rep(1, 8), data.frame(z, u)),
    "coxphr: the likelihood has no maximum in z.*monotone likelihood"
  )
  expect_identical(r$conv, 0L)
  expect_equal(r$conc[["c"]], 1, tolerance = testthat_tolerance())
  expect_warning(coxphr(gh$t, gh$e, gh["g"], maxit = 1),
                 "coxphr: no convergence in 1 iterations")
})

test_that("coxphr: refusals", {
  x <- cxx
  errs("coxphr", list(
    list("`time` must have at least one value", numeric(), numeric(),
         numeric()),
    list("`time` must be finite, with no missing values",
         c(1, NA, 3), c(1, 1, 0), c(1, 2, 3)),
    list("`time` must be at least 0", c(-1, 2, 3), c(1, 1, 0), c(1, 2, 3)),
    list("`event` must be 0 or 1", cxt, replace(cxe, 2, NA), x),
    list("`event` must be 0 or 1", cxt, cxe + 1, x),
    list("`event` must have one value per row, 10", cxt, cxe[-1], x),
    list("`event` has no events", c(1, 2, 3), c(0, 0, 0), c(1, 2, 3)),
    list("column `a` of `x` has missing values", cxt, cxe,
         transform(x, a = replace(a, 3, NA))),
    list("`x` must hold covariates, one row per time", cxt, cxe, x[-1, ]),
    list("`x` must be a data frame", cxt, cxe, NULL),
    list("column `k` of `x` is constant or a linear combination", cxt,
         cxe, cbind(x, k = 1)),
    list("column `s` of `x` is constant or a linear combination", cxt,
         cxe, cbind(x, s = x$x + 2 * x$a)),
    list("`x` has no column that varies", cxt, cxe, rep("a", 10)),
    list("`start` must be below `time`", cxt, cxe, x, start = cxt),
    list("`w` must be positive", cxt, cxe, x, w = c(0, rep(1, 9))),
    list("`strata` must be labels", cxt, cxe, x,
         strata = replace(rep("a", 10), 4, NA)),
    list("`clus` must have at least two clusters", cxt, cxe, x,
         clus = rep(1, 10)),
    list("`ties` must be one of", cxt, cxe, x, ties = "exact"),
    list("`level` must be one number strictly between 0 and 1", cxt, cxe,
         x, level = 1),
    list("`maxit` must be at least 1", cxt, cxe, x, maxit = 0),
    list("`tol` must be positive", cxt, cxe, x, tol = 0)
  ))
  # constant within strata is as bad as constant
  expect_error(coxphr(cxt, cxe, rep(0:1, each = 5),
                      strata = rep(0:1, each = 5)),
               "constant within strata")
})

test_that("coxphr: the concordance by tree is the count of pairs", {
  set.seed(31)
  n <- 150
  z <- round(rnorm(n), 1)
  tm <- ceiling(rexp(n, 0.2 * exp(0.5 * z)))
  ev <- rbinom(n, 1, 0.7)
  st <- rep(c("u", "v", "w"), 50)
  w <- 1 + seq_len(n) %% 3
  r <- coxphr(tm, ev, z, strata = st, w = w)
  # every pair, by brute force
  con <- dis <- tie <- 0
  for (i in which(ev == 1)) {
    ok <- st == st[i] & (tm > tm[i] | (tm == tm[i] & ev == 0))
    con <- con + w[i] * sum(w[ok & r$lp < r$lp[i]])
    dis <- dis + w[i] * sum(w[ok & r$lp > r$lp[i]])
    tie <- tie + w[i] * sum(w[ok & r$lp == r$lp[i]])
  }
  expect_equal(unname(r$conc[c("con", "dis", "tie")]), c(con, dis, tie),
      tolerance = testthat_tolerance())
  expect_equal(r$conc[["c"]], (con + tie / 2) / (con + dis + tie),
      tolerance = testthat_tolerance())
  # late entry at -1 for everyone takes the other path to the same pairs
  q <- coxphr(tm, ev, z, strata = st, w = w, start = rep(-1, n))
  expect_equal(q$conc, r$conc, tolerance = 1e-12)
  expect_equal(q$coef, r$coef, tolerance = 1e-10)
})

test_that("coxphr: w alone is a frequency, with clus a sampling weight", {
  set.seed(32)
  n <- 120
  z <- rnorm(n)
  u <- rbinom(n, 1, 0.5)
  tm <- ceiling(rexp(n, 0.1 * exp(0.4 * z - 0.3 * u)))
  ev <- rbinom(n, 1, 0.8)
  k <- 1 + seq_len(n) %% 4
  i <- rep(seq_len(n), k)
  X <- data.frame(z, u)
  a <- coxphr(tm, ev, X, w = k, ties = "breslow")
  b <- coxphr(tm[i], ev[i], X[i, ], ties = "breslow")
  expect_equal(a$coef$est, b$coef$est, tolerance = 1e-10)
  expect_equal(a$nvar, b$nvar, tolerance = 1e-9)
  expect_equal(unname(a$loglik[["fit"]] - a$loglik[["null"]]),
               unname(b$loglik[["fit"]] - b$loglik[["null"]]),
               tolerance = 1e-9)
  expect_equal(a$conc[c("c", "con", "dis", "tie")],
               b$conc[c("c", "con", "dis", "tie")],
                   tolerance = testthat_tolerance())
  # the sandwich of the weighted rows is that of the copies clustered
  # on their row
  s <- coxphr(tm, ev, X, w = k, ties = "breslow", clus = seq_len(n))
  e <- coxphr(tm[i], ev[i], X[i, ], ties = "breslow", clus = i)
  expect_equal(s$var, e$var, tolerance = 1e-9)
  expect_false(isTRUE(all.equal(s$var, s$nvar)))
  # coxph(weights = k, robust = TRUE) of survival, ref/evt.txt
  m <- refget("evt")$cox$rob
  expect_equal(c(sum(z), sum(tm), sum(ev)), m$inp, tolerance = 1e-12,
               info = "inputs changed")
  s2 <- coxphr(tm, ev, X, w = k, clus = seq_len(n))
  expect_equal(s2$var, m$var, ignore_attr = TRUE, tolerance = 1e-8)
  expect_equal(s2$nvar, m$nvar, ignore_attr = TRUE, tolerance = 1e-8)
})

test_that("coxphr: the documented formulas, computed from their text", {
  s <- c(0, 1, 0, 2, 3, 0, 4, 2, 5, 6) - 0.5
  w <- c(1, 2, 1, 1.5, 1, 1, 2, 1, 1, 0.5)
  X <- as.matrix(cxx)
  for (ef in c(TRUE, FALSE)) {
    r <- coxphr(cxt, cxe, cxx, start = s, w = w,
                ties = if (ef) "efron" else "breslow")
    b <- r$coef$est
    f <- cxlit(b, s, cxt, cxe, w, X, ef)
    f0 <- cxlit(c(0, 0), s, cxt, cxe, w, X, ef)
    expect_equal(unname(r$loglik), c(f0$ll, f$ll), tolerance = 1e-12)
    expect_lt(max(abs(f$U)), 1e-8)
    expect_equal(r$nvar, solve(f$I), ignore_attr = TRUE, tolerance = 1e-9)
    expect_equal(r$test$stat, c(2 * (f$ll - f0$ll),
                                sum(f0$U * solve(f0$I, f0$U)),
                                sum(b * solve(r$var, b))),
                 tolerance = 1e-9)
    expect_equal(r$test$p, pchisq(r$test$stat, 2, lower.tail = FALSE),
        tolerance = testthat_tolerance())
    expect_equal(r$base$haz, f$H, tolerance = 1e-9)
    expect_equal(r$lp, drop(sweep(X, 2, colMeans(X)) %*% b),
                 tolerance = 1e-12)
  }
})

test_that("coxphr: score residuals, sandwich and the test of PH by hand", {
  # Breslow's ties, no late entry: every piece from its definition
  X <- as.matrix(cxx)
  cl <- c(1, 1, 2, 2, 3, 3, 4, 4, 5, 5)
  r <- coxphr(cxt, cxe, cxx, ties = "breslow", clus = cl)
  b <- r$coef$est
  rr <- exp(drop(X %*% b))
  tj <- sort(unique(cxt[cxe == 1]))
  S0 <- vapply(tj, function(u) sum(rr[cxt >= u]), 0)
  mj <- t(vapply(tj, function(u) {
    colSums(rr[cxt >= u] * X[cxt >= u, , drop = FALSE]) / sum(rr[cxt >= u])
  }, numeric(2)))
  dj <- vapply(tj, function(u) sum(cxt == u & cxe == 1), 0)
  L <- t(vapply(seq_along(cxt), function(i) {
    k <- which(tj <= cxt[i])
    v <- -rr[i] * colSums((dj[k] / S0[k]) *
                            (matrix(X[i, ], length(k), 2, byrow = TRUE) -
                               mj[k, , drop = FALSE]))
    if (cxe[i] == 1) v <- v + X[i, ] - mj[match(cxt[i], tj), ]
    v
  }, numeric(2)))
  expect_lt(max(abs(colSums(L))), 1e-8)
  D <- rowsum(L, cl) %*% r$nvar
  expect_equal(r$var, crossprod(D), ignore_attr = TRUE, tolerance = 1e-9)
  expect_equal(r$coef$se, unname(sqrt(diag(crossprod(D)))),
               tolerance = 1e-9)
  # Schoenfeld residuals
  ev <- which(cxe == 1)
  sch <- X[ev, ] - mj[match(cxt[ev], tj), ]
  expect_equal(as.matrix(r$sch[, 3:4]), sch[order(cxt[ev]), ],
               ignore_attr = TRUE, tolerance = 1e-9)
  # g(t): one minus Kaplan-Meier just before t, centred over the events
  nr <- vapply(tj, function(u) sum(cxt >= u), 0)
  g <- 1 - c(1, cumprod(1 - dj / nr))[seq_along(tj)]
  g <- g - sum(g * dj) / sum(dj)
  V <- lapply(seq_along(tj), function(k) {
    i <- cxt >= tj[k]
    Xi <- X[i, , drop = FALSE]
    dj[k] * (crossprod(Xi * rr[i], Xi) / S0[k] - tcrossprod(mj[k, ]))
  })
  sg <- function(q) Reduce(`+`, Map(function(v, a) a^q * v, V, g))
  M <- rbind(cbind(sg(0), sg(1)), cbind(sg(1), sg(2)))
  u <- colSums(g[match(cxt[ev], tj)] * sch)
  one <- vapply(1:2, function(k) {
    u[k]^2 * solve(M[c(1, 2, 2 + k), c(1, 2, 2 + k)])[3, 3]
  }, 0)
  glob <- sum(u * (solve(M)[3:4, 3:4] %*% u))
  expect_equal(r$zph$chisq, c(one, glob), tolerance = 1e-8)
  expect_equal(r$zph$p, pchisq(c(one, glob), c(1, 1, 2),
                               lower.tail = FALSE), tolerance = 1e-8)
  # the concordance and its infinitesimal jackknife, pair by pair
  cc <- dd <- ee <- numeric(10)
  for (i in ev) {
    for (j in which(cxt > cxt[i] | (cxt == cxt[i] & cxe == 0))) {
      k <- sign(r$lp[i] - r$lp[j])
      cc[c(i, j)] <- cc[c(i, j)] + (k > 0)
      dd[c(i, j)] <- dd[c(i, j)] + (k < 0)
      ee[c(i, j)] <- ee[c(i, j)] + (k == 0)
    }
  }
  N <- sum(cc + dd + ee) / 2
  som <- (sum(cc) - sum(dd)) / 2 / N
  U <- ((cc - dd) - som * (cc + dd + ee)) / N
  expect_equal(r$conc[["c"]], (sum(cc) / 2 + sum(ee) / 4) / N,
      tolerance = testthat_tolerance())
  expect_equal(r$conc[["se"]], sqrt(sum(rowsum(U, cl)^2)) / 2,
               tolerance = 1e-12)
})

test_that("coxphr: absolute risk at given times and covariates", {
  r <- coxphr(cxt, cxe, cxx, at = c(5, 8), newx = data.frame(x = 1, a = 30))
  # survival's basehaz(centered = FALSE) and 1 - survfit(newdata)$surv
  expect_equal(r$base$haz[c(3, 5)], c(612.203537927987, 4122.63272456315),
               tolerance = 1e-9)
  expect_equal(r$risk$risk, c(0.1699526506, 0.7147461210),
               tolerance = 1e-8)
  expect_named(r$risk, c("strata", "row", "time", "lp", "risk"))
  lp <- sum(c(1, 30) * r$coef$est)
  expect_equal(r$risk$lp, c(lp, lp), tolerance = testthat_tolerance())
  expect_equal(r$risk$risk, 1 - exp(-r$base$haz[c(3, 5)] * exp(lp)),
      tolerance = testthat_tolerance())
  # before the first event 0, after the last the last value
  e <- coxphr(cxt, cxe, cxx, at = c(1, 100),
              newx = data.frame(a = 30, x = 1))$risk$risk
  expect_equal(e, c(0, 1 - exp(-r$base$haz[6L] * exp(lp))),
      tolerance = testthat_tolerance())
  # without newx: every row of the data
  own <- coxphr(cxt, cxe, cxx, at = 8)$risk
  expect_identical(own$row, 1:10)
  expect_equal(own$risk[1L], 1 - exp(-r$base$haz[5L] *
                                      exp(sum(cxx[1, ] * r$coef$est))),
                                          tolerance = testthat_tolerance())
  # strata and a factor: each stratum's own baseline
  set.seed(41)
  n <- 120
  g <- c("a", "b", "c")[1 + seq_len(n) %% 3]
  z <- rnorm(n)
  st <- rep(c("u", "v"), each = n / 2)
  tm <- ceiling(rexp(n, 0.1 * exp(0.5 * z + 0.4 * (g == "c"))))
  ev <- rbinom(n, 1, 0.8)
  q <- coxphr(tm, ev, data.frame(z, g), strata = st, at = 6,
              newx = data.frame(z = c(0.5, -1), g = c("c", "a")))
  expect_identical(q$risk$strata, c("u", "u", "v", "v"))
  expect_identical(q$risk$row, c(1L, 2L, 1L, 2L))
  bu <- q$base[q$base$strata == "u", ]
  hu <- max(bu$haz[bu$time <= 6])
  lp1 <- sum(c(0.5, 0, 1) * q$coef$est)
  expect_equal(q$risk$risk[1L], 1 - exp(-hu * exp(lp1)),
      tolerance = testthat_tolerance())
  # 1 - survfit() at 6 of the stratified coxph() of survival, ref/evt.txt
  sf <- refget("evt")$cox$risk
  expect_equal(c(sum(z), sum(tm), sum(ev)), sf$inp, tolerance = 1e-12,
               info = "inputs changed")
  expect_equal(q$risk$risk[1:2], sf$risk, tolerance = 1e-6)
})

test_that("coxphr: a published model applied without refitting", {
  r <- coxphr(cxt, cxe, cxx, at = 8)
  b <- stats::setNames(r$coef$est, r$coef$term)
  f <- coxphr(cxt, cxe, cxx, coef = b[2:1],
              base = r$base[c("time", "haz")], at = 8)
  expect_true(f$frozen)
  expect_identical(c(f$iter, f$conv), c(0L, NA_integer_))
  expect_null(f$test)
  expect_null(f$zph)
  expect_identical(f$coef$term, c("a", "x"))
  expect_true(all(is.na(f$coef$se)))
  expect_equal(f$loglik, r$loglik, tolerance = 1e-10)
  expect_equal(f$conc, r$conc, tolerance = 1e-10)
  expect_equal(f$risk$risk, r$risk$risk, tolerance = 1e-9)
  expect_output(print(f), "coefficients as given")
  # other coefficients: the likelihood at them, the baseline re-estimated
  h <- coxphr(cxt, cxe, cxx, coef = b / 2, ties = "breslow")
  X <- as.matrix(cxx)
  lit <- cxlit(b / 2, rep(-Inf, 10), cxt, cxe, rep(1, 10), X, FALSE)
  expect_equal(h$loglik[["fit"]], lit$ll, tolerance = 1e-12)
  expect_equal(h$base$haz, lit$H, tolerance = 1e-10)
  # a baseline with strata, levels by name, a level absent from the data
  bs <- data.frame(strata = rep(c("u", "v"), each = 2),
                   time = c(1, 5, 1, 5), haz = c(0.1, 0.3, 0.2, 0.5))
  k <- coxphr(c(2, 3, 6, 7), c(1, 0, 1, 1),
              data.frame(g = c("a", "b", "a", "b"), z = c(1, 2, 3, 4)),
              strata = c("u", "u", "v", "v"),
              coef = c(gb = 0.5, gc = 1, z = 0.1), base = bs, at = c(4, 9))
  expect_equal(k$risk$risk[1:2], 1 - exp(-c(0.1, 0.3) * exp(0.1)),
      tolerance = testthat_tolerance())
  expect_equal(k$risk$risk[7:8], 1 - exp(-c(0.2, 0.5) * exp(0.5 + 0.4)),
      tolerance = testthat_tolerance())
  errs("coxphr", list(
    list("`base` is read with `coef` only", cxt, cxe, cxx,
         base = r$base),
    list("`coef` must be finite numbers named by distinct terms", cxt,
         cxe, cxx, coef = c(1, 2)),
    list("`x` has no column for the term zz", cxt, cxe, cxx,
         coef = c(x = 1, zz = 2)),
    list("`base` must be a data frame with the columns `time` and `haz`",
         cxt, cxe, cxx, coef = b, base = data.frame(time = 1)),
    list("`base` must have distinct times and `haz` not falling", cxt,
         cxe, cxx, coef = b,
         base = data.frame(time = c(1, 2), haz = c(2, 1))),
    list("`base` has no rows for a stratum of the data", cxt, cxe, cxx,
         coef = b, strata = rep(c("u", "v"), 5),
         base = data.frame(strata = "u", time = 1, haz = 1)),
    list("`at` must be at least 0", cxt, cxe, cxx, at = -1),
    list("`newx` has no column for the term a", cxt, cxe, cxx, at = 1,
         newx = data.frame(x = 1)),
    list("column `a` of `newx` must be finite, none missing", cxt, cxe,
         cxx, at = 1, newx = data.frame(x = 1, a = NA_real_))
  ))
})
