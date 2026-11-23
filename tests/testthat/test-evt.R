# coxreg(), cmprk(), rskval() and dynprb(): hard-coded values computed
# once with survival 3.8.6 (coxph(), cox.zph(), concordance(), basehaz(),
# survfit()), cmprsk 2.2.12 (cuminc()), pROC 1.19.0.1 (roc.test()),
# stats::glm() and lme4 2.0.1 (glmer()); the same packages again where
# installed, on larger synthetic data; hand cases; and the refusals.

# ---- coxreg -------------------------------------------------------------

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

test_that("coxreg: Efron and Breslow fits are coxph's", {
  r <- coxreg(cxt, cxe, cxx)
  expect_s3_class(r, "coxreg")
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
  expect_equal(r$coef$hr, exp(r$coef$est))
  expect_equal(r$coef$lo, exp(r$coef$est - qnorm(0.975) * r$coef$se))
  expect_identical(c(r$n, r$nevent, r$ncl, r$conv), c(10L, 7L, 0L, 1L))
  expect_identical(r$var, r$nvar)
  b <- coxreg(cxt, cxe, cxx, ties = "breslow")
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
  expect_output(print(r), "coxreg: 10 rows, 7 events; efron ties")
})

test_that("coxreg: the remission data of Freireich et al.", {
  r <- coxreg(gh$t, gh$e, gh["g"])
  expect_identical(r$coef$term, "gplacebo")
  expect_equal(r$coef$est, 1.57212514882907, tolerance = 1e-10)
  expect_equal(r$coef$se, 0.412396717709455, tolerance = 1e-10)
  expect_equal(unname(r$loglik), c(-93.1842699968477, -85.0084245773717),
               tolerance = 1e-12)
  expect_equal(r$test$stat[2L], 17.2465367957166, tolerance = 1e-10)
  expect_equal(r$zph$chisq[1L], 0.022863378052822, tolerance = 1e-8)
  expect_equal(unname(r$conc[c("c", "se")]),
               c(0.690042075736325, 0.0411353889478791), tolerance = 1e-12)
  b <- coxreg(gh$t, gh$e, gh["g"], ties = "breslow")
  expect_equal(b$coef$est, 1.50919141258588, tolerance = 1e-10)
  expect_equal(b$test$stat[2L], 15.9305395640327, tolerance = 1e-10)
  # the placebo indicator given as a number, a logical or a factor
  for (v in list(as.numeric(gh$g == "placebo"), gh$g == "placebo",
                 factor(gh$g))) {
    expect_equal(coxreg(gh$t, gh$e, v)$coef$est, r$coef$est)
  }
})

test_that("coxreg: clusters, weights, truncation, baseline", {
  cl <- c(1, 1, 2, 2, 3, 3, 4, 4, 5, 5)
  r <- coxreg(cxt, cxe, cxx, clus = cl)
  expect_equal(r$coef$se, c(0.915972393128399, 0.0991789984634763),
               tolerance = 1e-10)
  expect_equal(sqrt(diag(r$nvar)), c(1.01887554594894, 0.112826322207809),
               ignore_attr = TRUE, tolerance = 1e-10)
  expect_identical(r$ncl, 5L)
  w <- coxreg(cxt, cxe, cxx, start = c(0, 1, 0, 2, 3, 0, 4, 2, 5, 6),
              w = c(1, 2, 1, 1.5, 1, 1, 2, 1, 1, 0.5))
  expect_equal(w$coef$est, c(-0.838778181307751, -0.183701116564394),
               tolerance = 1e-10)
  expect_equal(w$coef$se, c(0.979634021469637, 0.10874985599942),
               tolerance = 1e-10)
  expect_equal(unname(w$loglik), c(-13.5099659387043, -10.4113417215298),
               tolerance = 1e-12)
  # basehaz(centered = FALSE): the curve at x = 0, a = 0
  b0 <- coxreg(cxt, cxe, cxx, at = c(a = 0, x = 0))$base
  expect_identical(b0$time, c(2, 3, 5, 6, 8, 12))
  expect_identical(b0$nevent, c(1L, 1L, 1L, 1L, 2L, 1L))
  expect_equal(b0$nrisk, c(10, 9, 7, 6, 4, 1))
  expect_equal(b0$haz, c(150.425174530416, 308.065420067387,
                         612.203537927987, 1357.28051970488,
                         4122.63272456315, 25141.0694912342),
               tolerance = 1e-9)
  expect_equal(b0$surv, exp(-b0$haz))
  r0 <- coxreg(cxt, cxe, cxx)
  expect_equal(r0$at, colMeans(cxx))
  expect_equal(b0$haz / r0$base$haz,
               rep(exp(-sum(colMeans(cxx) * r0$coef$est)), 6L))
  # an integer weight is the row repeated, with Breslow's ties
  k <- c(1, 2, 1, 3, 1, 1, 2, 1, 1, 1)
  i <- rep(seq_along(cxt), k)
  a <- coxreg(cxt, cxe, cxx, w = k, ties = "breslow")
  b <- coxreg(cxt[i], cxe[i], cxx[i, ], ties = "breslow")
  expect_equal(a$coef$est, b$coef$est, tolerance = 1e-10)
  expect_equal(a$coef$se, b$coef$se, tolerance = 1e-10)
})

test_that("coxreg: agrees with survival on synthetic data", {
  skip_if_not_installed("survival")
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
  ctl <- survival::coxph.control(eps = 1e-13, toler.chol = 1e-14,
                                 iter.max = 50)
  S <- survival::Surv
  cmp <- function(r, m) {
    expect_equal(r$coef$est, unname(coef(m)), tolerance = 1e-8)
    expect_equal(r$var, m$var, ignore_attr = TRUE, tolerance = 1e-7)
    expect_equal(unname(r$loglik), m$loglik, tolerance = 1e-10)
    expect_equal(r$test$stat[2L], m$score, tolerance = 1e-8)
    z <- survival::cox.zph(m, terms = FALSE)$table
    expect_equal(r$zph$chisq, unname(z[, 1L]), tolerance = 1e-7)
    expect_equal(r$zph$p, unname(z[, 3L]), tolerance = 1e-7)
    cc <- survival::concordance(m)
    expect_equal(r$conc[["c"]], cc$concordance, tolerance = 1e-10)
    expect_equal(r$conc[["se"]], sqrt(cc$var), tolerance = 1e-8)
    s1 <- sort(as.matrix(r$sch[, -(1:2)]))
    expect_equal(s1, sort(residuals(m, "schoenfeld")), tolerance = 1e-7)
    if (!is.null(m$naive.var)) {
      expect_equal(r$nvar, m$naive.var, ignore_attr = TRUE,
                   tolerance = 1e-7)
    }
    b <- survival::basehaz(m, centered = FALSE)
    lab <- if (is.null(b$strata)) "all" else sub(".*=", "", b$strata)
    k <- match(paste(r$base$strata, r$base$time), paste(lab, b$time))
    expect_equal(r$base$haz, b$hazard[k], tolerance = 1e-7)
  }
  z0 <- rep(0, 4L)
  cmp(coxreg(tm, ev, X, at = z0),
      survival::coxph(S(tm, ev) ~ z1 + z2 + g, control = ctl))
  cmp(coxreg(tm, ev, X, ties = "breslow", at = z0),
      survival::coxph(S(tm, ev) ~ z1 + z2 + g, ties = "breslow",
                      control = ctl))
  cmp(coxreg(tm, ev, X, strata = st, w = ww, clus = cl, at = z0),
      survival::coxph(S(tm, ev) ~ z1 + z2 + g + survival::strata(st),
                      weights = ww, cluster = cl, control = ctl))
  cmp(coxreg(tm, ev, X, start = t0, at = z0),
      survival::coxph(S(t0, tm, ev) ~ z1 + z2 + g, control = ctl))
  cmp(coxreg(tm, ev, X, start = t0, strata = st, w = ww, clus = cl,
             ties = "breslow", at = z0),
      survival::coxph(S(t0, tm, ev) ~ z1 + z2 + g + survival::strata(st),
                      weights = ww, cluster = cl, ties = "breslow",
                      control = ctl))
  # a covariate that changes over time: each person split at time 6
  late <- tm > 6
  id <- c(seq_len(n), which(late))
  s2 <- c(rep(0, n), rep(6, sum(late))) - 0.5
  e2 <- c(ifelse(late, 0, ev), ev[late])
  t2 <- c(pmin(tm, 6), tm[late])
  X2 <- rbind(cbind(X[c("z1", "z2")], per = 0),
              cbind(X[late, c("z1", "z2")], per = 1))
  X2$zl <- X2$z1 * X2$per
  r <- coxreg(t2, e2, X2[c("z1", "z2", "zl")], start = s2, clus = id)
  m <- survival::coxph(S(s2, t2, e2) ~ z1 + z2 + zl, data = X2,
                       cluster = id, control = ctl)
  expect_equal(r$coef$est, unname(coef(m)), tolerance = 1e-8)
  expect_equal(r$coef$se, unname(sqrt(diag(m$var))), tolerance = 1e-7)
})

test_that("coxreg: order of rows, labels, edge cases", {
  set.seed(2)
  n <- 80
  z <- rnorm(n)
  tm <- round(rexp(n, exp(0.5 * z)), 1)
  ev <- rbinom(n, 1, 0.7)
  st <- rep(c("u", "v"), n / 2)
  cl <- rep(1:20, 4)
  r <- coxreg(tm, ev, z, strata = st, clus = cl)
  o <- sample(n)
  q <- coxreg(tm[o], ev[o], z[o], strata = st[o], clus = cl[o])
  expect_equal(q$coef, r$coef, tolerance = 1e-10)
  expect_equal(q$zph, r$zph, tolerance = 1e-9)
  expect_equal(q$conc, r$conc, tolerance = 1e-10)
  expect_equal(q$base, r$base, tolerance = 1e-10)
  expect_equal(q$lp[order(o)], r$lp, tolerance = 1e-10)
  expect_identical(r$coef$term, "x")
  expect_equal(coxreg(tm, ev == 1, z, strata = factor(st),
                      clus = as.character(cl))$coef, r$coef)
  # a matrix without names, a list
  m <- cbind(z, z^2)
  expect_identical(coxreg(tm, ev, unname(m))$coef$term, c("x1", "x2"))
  expect_identical(coxreg(tm, ev, list(a = z, b = st))$coef$term,
                   c("a", "bv"))
  # one event: its covariate against the mean of the risk set
  one <- suppressWarnings(coxreg(c(1, 2, 3, 4), c(0, 1, 0, 0),
                                 c(1, 2, 4, 3)))
  expect_identical(one$nevent, 1L)
  expect_identical(one$conv, 0L)
  # time 0 is allowed
  expect_identical(coxreg(c(0, 1, 2, 3, 4, 5), c(1, 1, 0, 1, 1, 1),
                          c(1, 0, 1, 0, 0, 1))$conv, 1L)
})

test_that("coxreg: a monotone likelihood is reported", {
  tm <- c(1, 2, 3, 4, 5, 6, 7, 8)
  z <- c(8, 7, 6, 5, 4, 3, 2, 1)
  u <- c(1, 0, 1, 1, 0, 1, 0, 0)
  expect_warning(
    r <- coxreg(tm, rep(1, 8), data.frame(z, u)),
    "coxreg: the likelihood has no maximum in z.*monotone likelihood"
  )
  expect_identical(r$conv, 0L)
  expect_equal(r$conc[["c"]], 1)
  expect_warning(coxreg(gh$t, gh$e, gh["g"], maxit = 1),
                 "coxreg: no convergence in 1 iterations")
})

test_that("coxreg: refusals", {
  x <- cxx
  errs("coxreg", list(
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
    list("`at` must be one finite number per coefficient, 2", cxt, cxe, x,
         at = 1),
    list("`at` must be named by the terms: x, a", cxt, cxe, x,
         at = c(x = 1, b = 2)),
    list("`level` must be one number strictly between 0 and 1", cxt, cxe,
         x, level = 1),
    list("`maxit` must be at least 1", cxt, cxe, x, maxit = 0),
    list("`tol` must be positive", cxt, cxe, x, tol = 0)
  ))
  # constant within strata is as bad as constant
  expect_error(coxreg(cxt, cxe, rep(0:1, each = 5),
                      strata = rep(0:1, each = 5)),
               "constant within strata")
})

# ---- cmprk --------------------------------------------------------------

crt <- c(1, 2, 2, 3, 4, 5, 5, 6, 7, 8)
crc <- c("A", "B", "cens", "A", "A", "cens", "B", "A", "cens", "B")
# two groups, two causes, ties
c2t <- c(3, 5, 5, 7, 8, 8, 9, 10, 12, 12, 13, 15, 2, 4, 4, 6, 6, 7, 9, 9,
         11, 14, 14, 16)
c2c <- c(1, 2, 0, 1, 1, 2, 0, 1, 2, 1, 0, 1, 2, 1, 1, 2, 0, 1, 2, 2, 1, 0,
         2, 1)
c2g <- rep(c("a", "b"), each = 12)

test_that("cmprk: the Aalen-Johansen estimate and its standard error", {
  r <- cmprk(crt, crc, cens = "cens")
  expect_s3_class(r, "cmprk")
  a <- r$cif[r$cif$cause == "A", ]
  b <- r$cif[r$cif$cause == "B", ]
  expect_identical(a$time, c(1, 2, 3, 4, 5, 6, 7, 8))
  expect_equal(a$nrisk, c(10, 9, 7, 6, 5, 3, 2, 1))
  expect_equal(a$nevent, c(1, 0, 1, 1, 0, 1, 0, 0))
  # by hand: 1/10, + (8/10)(1/7), + (24/35)(1/6), + (16/35)(1/3)
  expect_equal(a$cif, c(0.1, 0.1, 3 / 14, 23 / 70, 23 / 70, 101 / 210,
                        101 / 210, 101 / 210), tolerance = 1e-14)
  expect_equal(b$cif, c(0, 0.1, 0.1, 0.1, 3 / 14, 3 / 14, 3 / 14,
                        109 / 210), tolerance = 1e-14)
  # the standard errors of survival's multi-state survfit()
  expect_equal(a$se, c(0.0948683298050514, 0.0948683298050514,
                       0.135041295919058, 0.156184461473704,
                       0.156184461473704, 0.17800105431552,
                       0.17800105431552, 0.17800105431552),
               tolerance = 1e-12)
  expect_equal(b$se, c(0, 0.0948683298050514, 0.0948683298050514,
                       0.0948683298050514, 0.135041295919058,
                       0.135041295919058, 0.135041295919058,
                       0.17800105431552), tolerance = 1e-12)
  # the first step is a binomial share
  expect_equal(a$se[1L], sqrt(0.1 * 0.9 / 10))
  expect_equal(c(a$lo[1L], b$lo[8L]),
               c(0.00572345637433475, 0.160792144771621),
               tolerance = 1e-10)
  expect_equal(c(a$hi[1L], b$hi[8L]),
               c(0.35812746050807, 0.790343931642608), tolerance = 1e-10)
  expect_identical(is.na(b$lo), c(TRUE, rep(FALSE, 7L)))
  expect_null(r$test)
  expect_identical(r$tot$events, c(4, 3))
  expect_equal(r$tot$cif, c(101 / 210, 109 / 210))
  expect_output(print(r), "cmprk: 10 times, 2 causes")
})

test_that("cmprk: Gray's test is cmprsk's", {
  r <- cmprk(c2t, c2c, c2g)
  # the statistics of cuminc() in cmprsk
  expect_equal(r$test$stat, c(0.588275365262136, 0.392552840614245),
               tolerance = 1e-10)
  expect_identical(r$test$cause, c("1", "2"))
  expect_equal(r$test$df, c(1, 1))
  expect_equal(r$test$p, pchisq(r$test$stat, 1, lower.tail = FALSE))
  # survfit(Surv(c2t, factor(c2c)) ~ c2g) at time 9
  at9 <- r$cif[r$cif$time == 9, ]
  expect_equal(at9$cif, c(0.268518518518518, 0.175925925925926,
                          0.261904761904762, 0.357142857142857),
               tolerance = 1e-12)
  expect_equal(at9$se, c(0.13304760479809, 0.113328777578624,
                         0.130694448102099, 0.144056754643685),
               tolerance = 1e-12)
  # without competing endings or censoring the score is the log-rank's:
  # the statistics agree up to the variance estimate
  t1 <- c(1, 3, 4, 6, 9, 2, 5, 7, 8, 10)
  g1 <- rep(c("a", "b"), each = 5)
  lr <- kmrec(t1, grp = g1)$lr$stat
  gr <- cmprk(t1, rep(1, 10), g1)$test$stat
  expect_gt(gr, 0)
  expect_lt(abs(gr - lr), 0.2)
})

test_that("cmprk: agrees with survival and cmprsk on synthetic data", {
  set.seed(8)
  n <- 300
  tt <- ceiling(10 * rexp(n))
  cs <- c("0", "a", "b", "c")[findInterval(runif(n), c(0.3, 0.6, 0.85)) + 1]
  g <- c("x", "y", "z")[1 + seq_len(n) %% 3]
  r <- cmprk(tt, cs, g, cens = "0")
  # the incidences and the Kaplan-Meier estimate sum to 1
  for (gg in unique(g)) {
    i <- g == gg
    km <- kmrec(tt[i], as.numeric(cs[i] != "0"))$km
    s <- rowsum(r$cif$cif[r$cif$grp == gg], r$cif$time[r$cif$grp == gg])
    k <- match(km$time, as.numeric(rownames(s)))
    expect_equal(unname(s[k, 1]) + km$surv, rep(1, nrow(km)),
                 tolerance = 1e-12)
  }
  skip_if_not_installed("survival")
  sf <- survival::survfit(
    survival::Surv(tt, factor(cs, c("0", "a", "b", "c"))) ~ g
  )
  ss <- summary(sf, times = sort(unique(tt)), extend = FALSE)
  for (gg in unique(g)) {
    for (k in 1:3) {
      a <- r$cif[r$cif$grp == gg & r$cif$cause == c("a", "b", "c")[k], ]
      i <- ss$strata == paste0("g=", gg)
      j <- match(a$time, ss$time[i])
      expect_equal(a$cif, ss$pstate[i, k + 1L][j], tolerance = 1e-12)
      expect_equal(a$se, ss$std.err[i, k + 1L][j], tolerance = 1e-10)
    }
  }
  skip_if_not_installed("cmprsk")
  ci <- cmprsk::cuminc(tt, cs, g, cencode = "0")
  expect_equal(r$test$stat, unname(ci$Tests[, "stat"]), tolerance = 1e-9)
  expect_equal(r$test$p, unname(ci$Tests[, "pv"]), tolerance = 1e-9)
  a <- r$cif[r$cif$grp == "y" & r$cif$cause == "b", ]
  e <- cmprsk::timepoints(ci["y b"], a$time)$est
  expect_equal(a$cif, as.numeric(e), tolerance = 1e-12)
  # continuous times, two groups
  t2 <- rexp(n)
  r2 <- cmprk(t2, cs, g == "x", cens = "0")
  c2 <- cmprsk::cuminc(t2, cs, g == "x", cencode = "0")
  expect_equal(r2$test$stat, unname(c2$Tests[, "stat"]), tolerance = 1e-9)
})

test_that("cmprk: order, labels, one cause, edge cases", {
  r <- cmprk(c2t, c2c, c2g)
  o <- c(24:1)
  q <- cmprk(c2t[o], c2c[o], c2g[o])
  expect_equal(q$cif, r$cif)
  expect_equal(q$test, r$test)
  f <- cmprk(c2t, factor(c2c), factor(c2g), cens = "0")
  expect_equal(f$cif, r$cif)
  # one cause: one minus Kaplan-Meier, with Greenwood's standard error
  one <- cmprk(crt, as.numeric(crc != "cens"))
  km <- kmrec(crt, as.numeric(crc != "cens"))$km
  k <- match(km$time, one$cif$time)
  expect_equal(one$cif$cif[k], 1 - km$surv, tolerance = 1e-12)
  expect_equal(one$cif$se[k][-nrow(km)], km$se[-nrow(km)],
               tolerance = 1e-10)
  # a single ending; every time the same
  s <- cmprk(c(1, 2, 3), c(0, 1, 0))
  expect_equal(s$cif$cif, c(0, 0.5, 0.5))
  expect_equal(cmprk(c(2, 2, 2, 2), c(1, 1, 2, 0))$cif$cif, c(0.5, 0.25))
  # a group with no ending of a cause keeps its rows at 0
  z <- cmprk(c(1, 2, 3, 4), c(1, 0, 2, 2), c("a", "a", "b", "b"))
  expect_equal(z$tot$events, c(1, 0, 0, 2))
  expect_identical(nrow(z$test), 2L)
  pf <- tempfile(fileext = ".pdf")
  grDevices::pdf(pf)
  on.exit({
    grDevices::dev.off()
    unlink(pf)
  })
  expect_identical(nrow(plot(r)), nrow(r$cif))
  expect_identical(nrow(plot(r, stack = TRUE)), nrow(r$cif))
  errs("cmprk", list(
    list("`time` must have at least one value", numeric(), numeric()),
    list("`time` must be finite, with no missing values", c(1, NA),
         c(1, 0)),
    list("`time` must be at least 0", c(-1, 2), c(1, 0)),
    list("`cause` must be labels", c(1, 2), c(1, NA)),
    list("`cause` must have one label per value, 2", c(1, 2), c(1, 0, 1)),
    list("`cause` has no endings: every time is censored", c(1, 2),
         c(0, 0)),
    list("`cause` has no endings", c(1, 2), c("o", "o"), cens = "o"),
    list("`cens` must be one label", c(1, 2), c(1, 0), cens = c(0, 1)),
    list("`grp` must be labels", c(1, 2), c(1, 0), grp = c("a", NA)),
    list("`level` must be one number strictly between 0 and 1", c(1, 2),
         c(1, 0), level = 0)
  ))
  expect_error(plot(r, stack = NA), "cmprk: `stack` must be TRUE or FALSE")
})
