# coxphr(), cmprk(), rskval() and dynprb(): hard-coded values computed
# once with survival 3.8.6 (coxph(), cox.zph(), concordance(), basehaz(),
# survfit()), cmprsk 2.2.12 (cuminc()), pROC 1.19.0.1 (roc.test()),
# stats::glm() and lme4 2.0.1 (glmer()); the same packages again where
# installed, on larger synthetic data; hand cases; and the refusals.

# ---- coxphr -------------------------------------------------------------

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

test_that("coxphr: Efron and Breslow fits are coxph's", {
  r <- coxphr(cxt, cxe, cxx)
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
  expect_equal(r$coef$hr, exp(r$coef$est))
  expect_equal(r$coef$lo, exp(r$coef$est - qnorm(0.975) * r$coef$se))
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
    expect_equal(coxphr(gh$t, gh$e, v)$coef$est, r$coef$est)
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
  expect_equal(b0$nrisk, c(10, 9, 7, 6, 4, 1))
  expect_equal(b0$haz, c(150.425174530416, 308.065420067387,
                         612.203537927987, 1357.28051970488,
                         4122.63272456315, 25141.0694912342),
               tolerance = 1e-9)
  expect_equal(b0$surv, exp(-b0$haz))
  expect_equal(coxphr(cxt, cxe, cxx)$means, colMeans(cxx))
  # an integer weight is the row repeated, with Breslow's ties
  k <- c(1, 2, 1, 3, 1, 1, 2, 1, 1, 1)
  i <- rep(seq_along(cxt), k)
  a <- coxphr(cxt, cxe, cxx, w = k, ties = "breslow")
  b <- coxphr(cxt[i], cxe[i], cxx[i, ], ties = "breslow")
  expect_equal(a$coef$est, b$coef$est, tolerance = 1e-10)
  expect_equal(a$coef$se, b$coef$se, tolerance = 1e-10)
})

test_that("coxphr: agrees with survival on synthetic data", {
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
  cmp(coxphr(tm, ev, X),
      survival::coxph(S(tm, ev) ~ z1 + z2 + g, control = ctl))
  cmp(coxphr(tm, ev, X, ties = "breslow"),
      survival::coxph(S(tm, ev) ~ z1 + z2 + g, ties = "breslow",
                      control = ctl))
  cmp(coxphr(tm, ev, X, strata = st, w = ww, clus = cl),
      survival::coxph(S(tm, ev) ~ z1 + z2 + g + survival::strata(st),
                      weights = ww, cluster = cl, control = ctl))
  cmp(coxphr(tm, ev, X, start = t0),
      survival::coxph(S(t0, tm, ev) ~ z1 + z2 + g, control = ctl))
  cmp(coxphr(tm, ev, X, start = t0, strata = st, w = ww, clus = cl,
             ties = "breslow"),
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
  r <- coxphr(t2, e2, X2[c("z1", "z2", "zl")], start = s2, clus = id)
  m <- survival::coxph(S(s2, t2, e2) ~ z1 + z2 + zl, data = X2,
                       cluster = id, control = ctl)
  expect_equal(r$coef$est, unname(coef(m)), tolerance = 1e-8)
  expect_equal(r$coef$se, unname(sqrt(diag(m$var))), tolerance = 1e-7)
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
                      clus = as.character(cl))$coef, r$coef)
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
  expect_equal(r$conc[["c"]], 1)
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
  o <- 24:1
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

# ---- rskval -------------------------------------------------------------

rvs <- c(0.1, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.55, 0.6, 0.7, 0.8, 0.9)
rvy <- c(0, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1, 1)
rv2 <- c(0.3, 0.1, 0.2, 0.6, 0.2, 0.5, 0.4, 0.4, 0.9, 0.3, 0.6, 0.7)

test_that("rskval: area, DeLong's variance, Brier, calibration", {
  r <- rskval(rvs, rvy, bins = 3)
  expect_s3_class(r, "rskval")
  a <- r$auc
  expect_identical(a$grp, "all")
  expect_equal(c(a$n, a$n1, a$n0), c(12, 6, 6))
  # 28 of the 36 pairs are in order
  expect_equal(a$auc, 28 / 36, tolerance = 1e-14)
  expect_equal(a$se, 0.144871164560059, tolerance = 1e-12)
  # V10 and V01 by hand
  v10 <- c(2, 4, 5, 5, 6, 6) / 6
  v01 <- c(6, 6, 5, 5, 4, 2) / 6
  expect_equal(a$se^2, var(v10) / 6 + var(v01) / 6, tolerance = 1e-13)
  h <- qnorm(0.975) * a$se / (a$auc * (1 - a$auc))
  expect_equal(c(a$lo, a$hi), plogis(qlogis(a$auc) + c(-h, h)))
  b <- r$brier
  expect_equal(b$brier, mean((rvs - rvy)^2), tolerance = 1e-14)
  expect_equal(b$brier, 0.194791666666667, tolerance = 1e-12)
  expect_equal(c(b$rel, b$res, b$unc),
               c(0.00130208333333333, 0.0416666666666667, 0.25),
               tolerance = 1e-12)
  expect_equal(b$scaled, 1 - b$brier / 0.25)
  k <- r$cal
  # stats::glm(y ~ qlogis(p), binomial) and with offset(qlogis(p))
  expect_equal(c(k$int, k$slope, k$citl),
               c(0.161023132465218, 1.05416473733621, 0.15082042659128),
               tolerance = 1e-8)
  expect_equal(c(k$intlo, k$inthi, k$slopelo, k$slopehi),
               c(-1.16366988430064, 1.48571614923108, -0.328086585971324,
                 2.43641606064374), tolerance = 1e-7)
  expect_equal(k$oe, sum(rvy) / sum(rvs))
  # tertiles: O = 1, 2, 3 and E = 0.85, 1.8, 3
  expect_equal(r$tab$events, c(1, 2, 3))
  expect_equal(r$tab$n * r$tab$pred, c(0.85, 1.8, 3))
  expect_equal(k$hl, 0.0740174857821917, tolerance = 1e-12)
  expect_equal(k$hl, sum((c(1, 2, 3) - c(0.85, 1.8, 3))^2 /
                           (c(0.85, 1.8, 3) * (1 - c(0.85, 1.8, 3) / 4))))
  expect_equal(k$hldf, 1)
  expect_equal(k$hlp, 0.785574695129866, tolerance = 1e-10)
  expect_equal(k$ece, mean(abs(c(0.25, 0.5, 0.75) - c(0.2125, 0.45, 0.75))))
  expect_equal(k$mce, 0.05)
  # exact intervals of the rates
  bt <- stats::binom.test(1, 4)$conf.int
  expect_equal(c(r$tab$lo[1L], r$tab$hi[1L]), as.numeric(bt))
  expect_output(print(r), "rskval: 12 cases")
})

test_that("rskval: the paired test and the groups", {
  r <- rskval(rvs, rvy, score2 = rv2)
  # the paired DeLong test of roc.test() in pROC
  expect_equal(r$pair$z, -0.10358384880813, tolerance = 1e-10)
  expect_equal(r$pair$p, 0.917499605490513, tolerance = 1e-10)
  expect_equal(c(r$pair$auc1, r$pair$auc2),
               c(0.777777777777778, 0.791666666666667), tolerance = 1e-12)
  # a score against itself: no difference, no variance
  s <- rskval(rvs, rvy, score2 = rvs)$pair
  expect_identical(c(s$dif, s$se), c(0, 0))
  g <- rep(c("a", "b"), 6)
  q <- rskval(rvs, rvy, grp = g)
  expect_identical(q$auc$grp, c("all", "a", "b"))
  a <- rskval(rvs[g == "a"], rvy[g == "a"])
  expect_equal(q$auc[2L, -1L], a$auc[1L, -1L], ignore_attr = TRUE)
  expect_equal(q$brier[2L, -1L], a$brier[1L, -1L], ignore_attr = TRUE)
  expect_equal(q$dif$dif, q$auc$auc[2L] - q$auc$auc[3L])
  expect_equal(q$dif$se, sqrt(q$auc$se[2L]^2 + q$auc$se[3L]^2))
  expect_equal(q$dif$p, 2 * pnorm(-abs(q$dif$dif / q$dif$se)))
  expect_identical(c(q$dif$g1, q$dif$g2), c("a", "b"))
  # three groups: three pairs; factor labels as text
  q3 <- rskval(rvs, rvy, grp = factor(rep(c("u", "v", "w"), 4)))
  expect_identical(paste(q3$dif$g1, q3$dif$g2), c("u v", "u w", "v w"))
  # the order of the rows does not matter
  o <- c(7, 3, 12, 1, 9, 5, 2, 11, 4, 8, 6, 10)
  p <- rskval(rvs[o], rvy[o], grp = g[o], score2 = rv2[o])
  f <- rskval(rvs, rvy, grp = g, score2 = rv2)
  for (k in c("auc", "dif", "pair", "brier", "cal", "tab")) {
    expect_equal(p[[k]], f[[k]], tolerance = 1e-10)
  }
  # reversing the score reverses the area
  expect_equal(rskval(-rvs, rvy)$auc$auc, 1 - 28 / 36)
})

test_that("rskval: counts, levels, ties and degenerate groups", {
  set.seed(4)
  n <- 400
  lp <- rnorm(n)
  y <- rbinom(n, 1, plogis(lp - 0.3))
  p <- pmin(pmax(round(plogis(1.3 * lp + rnorm(n, 0, 0.5)), 2), 0.01),
            0.99)
  g <- c("a", "b")[1 + seq_len(n) %% 2]
  r <- rskval(p, y, g)
  tb <- aggregate(cnt ~ p + y + g, data.frame(p, y, g, cnt = 1), sum)
  w <- rskval(tb$p, tb$y, tb$g, w = tb$cnt)
  for (k in c("auc", "dif", "brier", "cal", "tab")) {
    expect_equal(w[[k]], r[[k]], tolerance = 1e-9)
  }
  expect_equal(w$n, n)
  # the bins hold equal scores together and about n / bins cases
  expect_identical(nrow(r$tab), 30L)
  expect_true(all(abs(r$tab$n[r$tab$grp == "all"] - 40) <= 12))
  expect_equal(sum(r$tab$n[r$tab$grp == "all"]), n)
  expect_equal(r$cal$ece[1L], with(r$tab[1:10, ],
                                   sum(n * abs(obs - pred)) / 400))
  # at most `bins` distinct scores: Murphy's identity is exact
  q <- c(0.1, 0.3, 0.5, 0.8)[1 + seq_len(n) %% 4]
  b <- rskval(q, y)$brier
  expect_equal(b$brier, b$rel - b$res + b$unc, tolerance = 1e-13)
  # levels of a tool: no Brier score, rates by level
  lv <- rskval(1 + seq_len(n) %% 4, y)
  expect_false(lv$prob)
  expect_null(lv$brier)
  expect_null(lv$cal)
  expect_equal(lv$tab$pred, c(1, 2, 3, 4))
  expect_equal(lv$tab$obs,
               as.numeric(tapply(y, 1 + seq_len(n) %% 4, mean)))
  expect_error(rskval(1 + seq_len(n) %% 4, y, prob = TRUE),
               "`score` must lie in 0 to 1")
  expect_null(rskval(q, y, prob = FALSE)$brier)
  # every score the same: area one half
  expect_equal(rskval(rep(0.4, 6), c(0, 1, 0, 1, 1, 0))$auc$auc, 0.5)
  # perfect separation: area 1, no interval, no finite calibration slope
  s <- rskval(c(0.1, 0.2, 0.8, 0.9), c(0, 0, 1, 1))
  expect_equal(s$auc$auc, 1)
  expect_equal(s$auc$se, 0)
  expect_true(is.na(s$auc$lo))
  expect_true(is.na(s$cal$slope))
  # a group with one outcome only: NA, not an error
  o <- rskval(c(0.2, 0.4, 0.6, 0.8, 0.3, 0.7), c(0, 1, 0, 1, 1, 1),
              grp = c("a", "a", "a", "a", "b", "b"))
  expect_true(is.na(o$auc$auc[3L]))
  expect_true(all(is.na(o$dif[c("dif", "se", "z", "p")])))
  # scores of exactly 0 or 1: no logit, the rest stays
  z <- rskval(c(0, 0.5, 1, 0.5), c(0, 1, 1, 0))
  expect_true(is.na(z$cal$int))
  expect_equal(z$brier$brier, 0.125)
  expect_equal(z$cal$hl, 0)
  pf <- tempfile(fileext = ".pdf")
  grDevices::pdf(pf)
  on.exit({
    grDevices::dev.off()
    unlink(pf)
  })
  expect_named(plot(r), names(r$tab))
  expect_identical(nrow(plot(lv)), 4L)
})

test_that("rskval: agrees with pROC and glm on synthetic data", {
  skip_if_not_installed("pROC")
  set.seed(5)
  n <- 500
  lp <- rnorm(n)
  y <- rbinom(n, 1, plogis(lp - 0.3))
  p <- round(plogis(1.3 * lp + rnorm(n, 0, 0.5)), 2) * 0.98 + 0.01
  p2 <- plogis(lp + rnorm(n))
  g <- c("a", "b", "c")[1 + seq_len(n) %% 3]
  r <- rskval(p, y, g, score2 = p2)
  ro <- pROC::roc(y, p, quiet = TRUE, direction = "<")
  r2 <- pROC::roc(y, p2, quiet = TRUE, direction = "<")
  expect_equal(r$auc$auc[1L], as.numeric(pROC::auc(ro)),
               tolerance = 1e-12)
  expect_equal(r$auc$se[1L]^2, pROC::var(ro, method = "delong"),
               tolerance = 1e-10)
  tt <- pROC::roc.test(ro, r2, method = "delong", paired = TRUE)
  expect_equal(r$pair$z[1L], unname(tt$statistic), tolerance = 1e-9)
  expect_equal(r$pair$p[1L], tt$p.value, tolerance = 1e-9)
  ra <- pROC::roc(y[g == "a"], p[g == "a"], quiet = TRUE, direction = "<")
  rb <- pROC::roc(y[g == "b"], p[g == "b"], quiet = TRUE, direction = "<")
  tu <- pROC::roc.test(ra, rb, method = "delong", paired = FALSE)
  expect_equal(r$dif$z[1L], unname(tu$statistic), tolerance = 1e-9)
  m <- stats::glm(y ~ qlogis(p), stats::binomial())
  expect_equal(c(r$cal$int[1L], r$cal$slope[1L]), unname(coef(m)),
               tolerance = 1e-6)
  se <- sqrt(diag(vcov(m)))
  expect_equal(r$cal$slopehi[1L], unname(coef(m)[2L] + qnorm(0.975) *
                                           se[2L]), tolerance = 1e-5)
  m0 <- stats::glm(y ~ offset(qlogis(p)), stats::binomial())
  expect_equal(r$cal$citl[1L], unname(coef(m0)), tolerance = 1e-6)
})

test_that("rskval: refusals", {
  errs("rskval", list(
    list("`score` must have at least one value", numeric(), numeric()),
    list("`score` must be finite, with no missing values", c(0.1, NA),
         c(0, 1)),
    list("`y` must be 0 or 1", c(0.1, 0.2), c(0, 2)),
    list("`y` must be 0 or 1", c(0.1, 0.2), c(0, NA)),
    list("`y` must have one value per row, 2", c(0.1, 0.2), c(0, 1, 1)),
    list("`y` must hold both outcomes", c(0.1, 0.2), c(1, 1)),
    list("`w` must be positive", c(0.1, 0.2), c(0, 1), w = c(1, 0)),
    list("`w` must have one value per row, 2", c(0.1, 0.2), c(0, 1),
         w = 1),
    list("`score2` must have one value per row, 2", c(0.1, 0.2), c(0, 1),
         score2 = 0.1),
    list("`grp` must be labels", c(0.1, 0.2), c(0, 1), grp = c("a", NA)),
    list("`bins` must be at least 2", c(0.1, 0.2), c(0, 1), bins = 1),
    list("`bins` must be a whole number", c(0.1, 0.2), c(0, 1),
         bins = 2.5),
    list("`prob` must be TRUE or FALSE", c(0.1, 0.2), c(0, 1), prob = 1),
    list("`level` must be one number strictly between 0 and 1",
         c(0.1, 0.2), c(0, 1), level = 95)
  ))
})

# ---- dynprb -------------------------------------------------------------

# a panel with state dependence g, a covariate related to the person's
# effect (sd sg), and the first outcome drawn with no lag
dpsim <- function(n, nt, g = 0.5, b = -0.4, sg = 0.8, seed = 1) {
  set.seed(seed)
  a <- rnorm(n, 0, sg)
  d <- data.frame(id = rep(seq_len(n), each = nt),
                  wave = rep(seq_len(nt), n))
  d$x <- rnorm(n * nt) + 0.3 * a[d$id]
  e <- rnorm(n * nt)
  d$y <- 0
  for (i in seq_len(nrow(d))) {
    lag <- if (d$wave[i] == 1) 0 else d$y[i - 1]
    d$y[i] <- as.numeric(-0.5 + g * lag + b * d$x[i] + a[d$id[i]] +
                           e[i] > 0)
  }
  d
}
dpd <- dpsim(150, 5, seed = 21)

test_that("dynprb: the fit is glmer's random-intercept probit", {
  r <- dynprb(dpd, "id", "y", "wave", "x", nq = 20)
  expect_s3_class(r, "dynprb")
  expect_identical(r$coef$term,
                   c("lag", "x", "(Intercept)", "y0", "m.x", "sigma"))
  # lme4::glmer(y ~ lag + x + y0 + mx + (1 | id), binomial("probit"),
  # nAGQ = 12), three optimisers agreeing to 2e-5
  expect_equal(r$coef$est, c(0.433307060486581, -0.498546203890615,
                             -0.824921498502049, 0.766082877860971,
                             0.40838947378551, 1.09213432928866),
               tolerance = 5e-5)
  expect_equal(r$stat[["loglik"]], -319.925815633335, tolerance = 1e-6)
  # stats::glm(binomial("probit")) on the same columns
  expect_equal(r$pool$est, c(1.15933405208937, -0.382261886303593,
                             -0.784781687492074, 0.16088821202184,
                             0.315170358040134), tolerance = 1e-6)
  expect_equal(r$stat[["loglik0"]], -333.852324252879, tolerance = 1e-10)
  # this implementation, 20 points
  expect_equal(r$coef$est, c(0.433299259322623, -0.498547578680208,
                             -0.824922275153308, 0.766089622386803,
                             0.408390256732497, 1.09214643887735),
               tolerance = 1e-7)
  expect_equal(r$coef$se, c(0.195853232404682, 0.0855843709619673,
                            0.153255802657194, 0.280658120911839,
                            0.211778978523066, 0.188965372470601),
               tolerance = 1e-6)
  expect_equal(r$coef$rse, c(0.19919822054514, 0.0848716470155194,
                             0.151616721015286, 0.289419462544439,
                             0.206104816308541, 0.176136543358036),
               tolerance = 1e-6)
  s <- r$stat
  expect_equal(s[["lr"]], 2 * (s[["loglik"]] - s[["loglik0"]]))
  expect_equal(s[["plr"]], pchisq(s[["lr"]], 1, lower.tail = FALSE) / 2)
  expect_equal(s[["rho"]], s[["sigma"]]^2 / (1 + s[["sigma"]]^2))
  expect_identical(unname(s[c("conv", "n", "nobs", "ndrop", "nq")]),
                   c(1, 150, 600, 0, 20))
  expect_lt(s[["qchk"]], 1e-5)
  expect_true(is.na(r$coef$z[6L]))
  expect_equal(r$coef$lo, r$coef$est - qnorm(0.975) * r$coef$se)
  expect_equal(unname(r$ape[c("est", "se", "pool")]),
               c(0.10657601082937, 0.0549276628152678, 0.41370227571618),
               tolerance = 1e-6)
  expect_output(print(r), "dynprb: 150 persons, 600 person-periods")
})

test_that("dynprb: likelihood, derivatives, quadrature", {
  r <- dynprb(dpd, "id", "y", "wave", "x")
  # the average partial effect from its definition
  b <- r$coef$est
  e <- dpd[dpd$wave > 1, ]
  e$y0 <- dpd$y[dpd$wave == 1][e$id]
  e$mx <- ave(e$x, e$id)
  m <- b[3L] + b[2L] * e$x + b[4L] * e$y0 + b[5L] * e$mx
  sc <- sqrt(1 + b[6L]^2)
  expect_equal(r$ape[["est"]], mean(pnorm((b[1L] + m) / sc) -
                                      pnorm(m / sc)), tolerance = 1e-12)
  # the likelihood by brute force: stats::integrate() per person
  lag <- dpd$y[dpd$wave < 5]
  eta <- b[1L] * lag + m
  q <- 2 * e$y - 1
  ll <- sum(vapply(split(seq_along(q), e$id), function(i) {
    f <- function(u) {
      vapply(u, function(v) prod(pnorm(q[i] * (eta[i] + b[6L] * v))), 0) *
        dnorm(u)
    }
    log(stats::integrate(f, -Inf, Inf, rel.tol = 1e-10)$value)
  }, 0))
  expect_equal(r$stat[["loglik"]], ll, tolerance = 1e-7)
  # doubling the points leaves the estimates where they are
  r2 <- dynprb(dpd, "id", "y", "wave", "x", nq = 24)
  expect_equal(r2$coef$est, r$coef$est, tolerance = 1e-4)
  expect_equal(r2$stat[["loglik"]], r$stat[["loglik"]], tolerance = 1e-7)
  # too few points are reported
  expect_warning(dynprb(dpd, "id", "y", "wave", "x", nq = 2),
                 "dynprb: with 4 quadrature points an estimate moves")
  # the order of the rows and the labels of the persons do not matter
  o <- order(sin(seq_len(nrow(dpd))))
  p <- dpd[o, ]
  p$id <- paste0("p", p$id)
  p$wave <- 2000 + 2 * p$wave
  rp <- dynprb(p, "id", "y", "wave", "x")
  expect_equal(rp$coef, r$coef, tolerance = 1e-8)
  expect_equal(rp$stat, r$stat, tolerance = 1e-8)
})

test_that("dynprb: recovers the parameters, and none where there is none", {
  est <- vapply(1:12, function(s) {
    r <- dynprb(dpsim(250, 6, seed = 300 + s), "id", "y", "wave", "x")
    c(r$coef$est[1:2], r$stat[["conv"]], r$pool$est[1L])
  }, numeric(4))
  expect_identical(est[3L, ], rep(1, 12L))
  # truth 0.5 and -0.4; the pooled probit takes heterogeneity for
  # state dependence
  expect_lt(abs(mean(est[1L, ]) - 0.5), 0.08)
  expect_lt(abs(mean(est[2L, ]) + 0.4), 0.04)
  expect_gt(mean(est[4L, ]), 0.7)
  # no state dependence: the lag coefficient is near 0, the pooled one not
  r0 <- dynprb(dpsim(600, 6, g = 0, seed = 9), "id", "y", "wave", "x")
  expect_lt(abs(r0$coef$est[1L]), 2.5 * r0$coef$se[1L])
  expect_gt(r0$pool$est[1L], 0.25)
  expect_lt(r0$ape[["est"]], r0$ape[["pool"]] / 2)
  # no heterogeneity: sigma near 0, the test does not reject
  r1 <- dynprb(dpsim(300, 6, sg = 0, seed = 77), "id", "y", "wave", "x")
  expect_lt(r1$stat[["sigma"]], 0.45)
  expect_gt(r1$stat[["plr"]], 0.05)
  expect_gte(r1$stat[["lr"]], 0)
})

test_that("dynprb: gaps, unbalanced panels, columns left out", {
  d <- dpd
  # person 1 misses wave 3; person 2 enters at wave 3; person 3 has an
  # unobserved outcome at wave 4; person 4 is seen once
  d <- d[!(d$id == 1 & d$wave == 3), ]
  d <- d[!(d$id == 2 & d$wave < 3), ]
  d$y[d$id == 3 & d$wave == 4] <- NA
  d <- d[!(d$id == 4 & d$wave > 1), ]
  r <- dynprb(d, "id", "y", "wave", "x")
  # rows: 146 whole persons x 4, person 1: waves 2 and 5, person 2:
  # waves 4 and 5, person 3: waves 2 and 3, person 4: none
  expect_identical(unname(r$stat[c("n", "nobs", "ndrop")]),
                   c(149, 146 * 4 + 2 + 2 + 2, 1))
  expect_identical(r$stat[["conv"]], 1)
  # a missing covariate drops its row only
  d2 <- dpd
  d2$x[d2$id == 5 & d2$wave == 2] <- NA
  expect_identical(dynprb(d2, "id", "y", "wave", "x")$stat[["nobs"]], 599)
  # no covariates
  n0 <- dynprb(dpd, "id", "y", "wave")
  expect_identical(n0$coef$term, c("lag", "(Intercept)", "y0", "sigma"))
  # a covariate that does not change over time: its mean is left out
  d3 <- dpd
  d3$male <- as.numeric(d3$id %% 2 == 0)
  r3 <- dynprb(d3, "id", "y", "wave", c("x", "male"))
  expect_identical(r3$coef$term, c("lag", "x", "male", "(Intercept)",
                                   "y0", "m.x", "sigma"))
  expect_match(r3$notes, "m.male is constant or a combination")
  expect_output(print(r3), "note: m.male")
  # a logical outcome
  d4 <- dpd
  d4$y <- d4$y == 1
  expect_equal(dynprb(d4, "id", "y", "wave", "x")$coef,
               dynprb(dpd, "id", "y", "wave", "x")$coef)
})

test_that("dynprb: refusals", {
  d <- dpd
  bad <- function(msg, ...) {
    expect_error(dynprb(...), paste0("^dynprb: .*", msg))
  }
  bad("`d` must be a data frame", list(1), "id", "y", "wave")
  bad("`d` has no rows", d[0, ], "id", "y", "wave")
  bad("`id` must be one piece of text", d, 1, "y", "wave")
  bad("no column named who", d, "who", "y", "wave")
  bad("no column named z", d, "id", "y", "wave", "z")
  bad("`x` must be distinct column names", d, "id", "y", "wave",
      c("x", "x"))
  bad("`x` must not name the `id`, `time` or `y` column", d, "id", "y",
      "wave", "y")
  bad("`time` must name a column of numbers", transform(d, wave = "a"),
      "id", "y", "wave")
  bad("`time` must hold at least two periods", d[d$wave == 1, ], "id",
      "y", "wave")
  bad("`time` must be equally spaced periods",
      transform(d, wave = ifelse(wave == 5, 5.5, wave)), "id", "y", "wave")
  bad("`y` must name a column of 0 and 1", transform(d, y = y + 1), "id",
      "y", "wave")
  bad("column `x` of `x` must be finite numbers",
      transform(d, x = as.character(x)), "id", "y", "wave", "x")
  bad("`id` must have no missing values",
      transform(d, id = replace(id, 1, NA)), "id", "y", "wave")
  bad("a person has two rows for one period", rbind(d, d[1, ]), "id", "y",
      "wave")
  bad("no row has its outcome",
      d[(d$id + d$wave) %% 2 == 0 & d$id < 9 & d$wave < 5, ], "id", "y",
      "wave")
  bad("the lagged outcome is the same in every row",
      transform(d, y = as.numeric(wave == 5 & id > 75)), "id", "y", "wave")
  bad("column `k` of `x` is constant", transform(d, k = 2), "id", "y",
      "wave", "k")
  bad("the pooled probit has no finite maximum",
      transform(d, s = as.numeric(y == 1)), "id", "y", "wave", "s")
  bad("`nq` must be between 2 and 200", d, "id", "y", "wave", nq = 1)
  bad("`level` must be one number strictly between 0 and 1", d, "id", "y",
      "wave", level = 0)
  bad("`maxit` must be at least 1", d, "id", "y", "wave", maxit = 0)
  bad("`tol` must be positive", d, "id", "y", "wave", tol = -1)
})

# ---- coxphr: heavy ties, frequency and sampling weights -----------------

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
  expect_equal(unname(r$conc[c("con", "dis", "tie")]), c(con, dis, tie))
  expect_equal(r$conc[["c"]], (con + tie / 2) / (con + dis + tie))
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
               b$conc[c("c", "con", "dis", "tie")])
  # the sandwich of the weighted rows is that of the copies clustered
  # on their row
  s <- coxphr(tm, ev, X, w = k, ties = "breslow", clus = seq_len(n))
  e <- coxphr(tm[i], ev[i], X[i, ], ties = "breslow", clus = i)
  expect_equal(s$var, e$var, tolerance = 1e-9)
  expect_false(isTRUE(all.equal(s$var, s$nvar)))
  skip_if_not_installed("survival")
  m <- survival::coxph(survival::Surv(tm, ev) ~ z + u, weights = k,
                       robust = TRUE,
                       control = survival::coxph.control(
                         eps = 1e-13, toler.chol = 1e-14, iter.max = 50
                       ))
  s2 <- coxphr(tm, ev, X, w = k, clus = seq_len(n))
  expect_equal(s2$var, m$var, ignore_attr = TRUE, tolerance = 1e-8)
  expect_equal(s2$nvar, m$naive.var, ignore_attr = TRUE, tolerance = 1e-8)
})

# ---- cmprk: counts and a named censoring level --------------------------

test_that("cmprk: rows with counts are the rows repeated", {
  st <- c("Dismissed", "Convicted", "Pending", "Consolidated")
  set.seed(33)
  n <- 200
  tm <- ceiling(rexp(n, 0.05))
  how <- st[1 + seq_len(n) %% 4]
  g <- c("a", "b", "c")[1 + (seq_len(n) %/% 4) %% 3]
  k <- 1 + seq_len(n) %% 3
  i <- rep(seq_len(n), k)
  a <- cmprk(tm, factor(how), g, cens = "Pending", w = k)
  b <- cmprk(tm[i], how[i], g[i], cens = "Pending")
  expect_identical(unique(a$cif$cause),
                   c("Consolidated", "Convicted", "Dismissed"))
  expect_equal(a$cif, b$cif, tolerance = 1e-10)
  expect_equal(a$tot, b$tot, tolerance = 1e-10)
  expect_equal(a$test, b$test, tolerance = 1e-9)
  expect_equal(a$n, sum(k))
  errs("cmprk", list(
    list("`w` must be positive", c(1, 2), c(1, 0), w = c(1, 0)),
    list("`w` must have one value per row, 2", c(1, 2), c(1, 0), w = 1)
  ))
})

# ---- rskval: a published table of level by outcome, cuts ----------------

test_that("rskval: a table of counts gives what its cases give", {
  # risk level by reconvicted, as a report prints it
  tb <- data.frame(
    level = rep(1:5, 2), recon = rep(0:1, each = 5),
    n = c(4210, 3105, 1840, 905, 310, 390, 720, 980, 890, 520),
    sex = "all"
  )
  a <- rskval(tb$level, tb$recon, w = tb$n, cut = c(2, 3), cost = 4)
  i <- rep(seq_len(nrow(tb)), tb$n)
  b <- rskval(tb$level[i], tb$recon[i], cut = c(2, 3), cost = 4)
  for (k in c("auc", "tab", "thr")) {
    expect_equal(a[[k]], b[[k]], tolerance = 1e-10)
  }
  expect_equal(a$n, sum(tb$n))
  # the area by hand from the table: pairs in order plus half the ties
  n0 <- tb$n[1:5]
  n1 <- tb$n[6:10]
  auc <- sum(n1 * (cumsum(n0) - n0 / 2)) / (sum(n1) * sum(n0))
  expect_equal(a$auc$auc, auc, tolerance = 1e-13)
  # the cuts: positive above the cut
  t2 <- a$thr[1L, ]
  expect_equal(c(t2$tp, t2$fp, t2$tn, t2$fn),
               c(sum(n1[3:5]), sum(n0[3:5]), sum(n0[1:2]), sum(n1[1:2])))
  expect_equal(t2$sens, sum(n1[3:5]) / sum(n1))
  expect_equal(t2$spec, sum(n0[1:2]) / sum(n0))
  expect_equal(t2$ppv, sum(n1[3:5]) / sum(n1[3:5] + n0[3:5]))
  expect_equal(t2$npv, sum(n0[1:2]) / sum(n0[1:2] + n1[1:2]))
  expect_equal(t2$cerr, (4 * t2$fn + t2$fp) / (4 * sum(n1) + sum(n0)))
  # cost 1: the error rate
  e <- rskval(tb$level, tb$recon, w = tb$n, cut = 2)$thr
  expect_equal(e$cerr, (e$fn + e$fp) / sum(tb$n))
  expect_null(rskval(tb$level, tb$recon, w = tb$n)$thr)
  expect_output(print(a), "at the cuts \\(cost of a missed outcome 4\\)")
  # by group, with a cut no score passes
  g <- rskval(rvs, rvy, grp = rep(c("a", "b"), 6), cut = c(0.5, 2))
  expect_identical(g$thr$grp, rep(c("all", "a", "b"), each = 2))
  expect_equal(g$thr$tp[1:2], c(4, 0))
  expect_true(is.nan(g$thr$ppv[2L]))
  expect_equal(g$thr$npv[2L], 0.5)
  errs("rskval", list(
    list("`cut` must be finite, with no missing values", c(0.1, 0.2),
         c(0, 1), cut = NA_real_),
    list("`cost` must be positive", c(0.1, 0.2), c(0, 1), cost = 0),
    list("`cost` must be a single number", c(0.1, 0.2), c(0, 1),
         cost = c(1, 2))
  ))
  skip_if_not_installed("pROC")
  ro <- pROC::roc(tb$recon[i], tb$level[i], quiet = TRUE, direction = "<")
  expect_equal(a$auc$se^2, pROC::var(ro, method = "delong"),
               tolerance = 1e-9)
})

# ---- coxphr: absolute risk, a model applied as given, the formulas ------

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
    expect_equal(r$test$p, pchisq(r$test$stat, 2, lower.tail = FALSE))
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
  expect_equal(r$conc[["c"]], (sum(cc) / 2 + sum(ee) / 4) / N)
  expect_equal(r$conc[["se"]], sqrt(sum(rowsum(U, cl)^2)) / 2,
               tolerance = 1e-12)
})

test_that("coxphr: absolute risk at given times and covariates", {
  r <- coxphr(cxt, cxe, cxx, at = c(5, 8), newx = data.frame(x = 1, a = 30))
  # survival::basehaz(centered = FALSE) and 1 - survfit(newdata)$surv
  expect_equal(r$base$haz[c(3, 5)], c(612.203537927987, 4122.63272456315),
               tolerance = 1e-9)
  expect_equal(r$risk$risk, c(0.1699526506, 0.7147461210),
               tolerance = 1e-8)
  expect_named(r$risk, c("strata", "row", "time", "lp", "risk"))
  lp <- sum(c(1, 30) * r$coef$est)
  expect_equal(r$risk$lp, c(lp, lp))
  expect_equal(r$risk$risk, 1 - exp(-r$base$haz[c(3, 5)] * exp(lp)))
  # before the first event 0, after the last the last value
  e <- coxphr(cxt, cxe, cxx, at = c(1, 100),
              newx = data.frame(a = 30, x = 1))$risk$risk
  expect_equal(e, c(0, 1 - exp(-r$base$haz[6L] * exp(lp))))
  # without newx: every row of the data
  own <- coxphr(cxt, cxe, cxx, at = 8)$risk
  expect_identical(own$row, 1:10)
  expect_equal(own$risk[1L], 1 - exp(-r$base$haz[5L] *
                                      exp(sum(cxx[1, ] * r$coef$est))))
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
  expect_equal(q$risk$risk[1L], 1 - exp(-hu * exp(lp1)))
  skip_if_not_installed("survival")
  d <- data.frame(tm, ev, z, g, st)
  m <- survival::coxph(survival::Surv(tm, ev) ~ z + g +
                         survival::strata(st), d)
  sf <- summary(survival::survfit(
    m, newdata = data.frame(z = c(0.5, -1), g = c("c", "a"), st = "u")
  ), times = 6)
  expect_equal(q$risk$risk[1:2], as.numeric(1 - sf$surv), tolerance = 1e-6)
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
  expect_equal(k$risk$risk[1:2], 1 - exp(-c(0.1, 0.3) * exp(0.1)))
  expect_equal(k$risk$risk[7:8], 1 - exp(-c(0.2, 0.5) * exp(0.5 + 0.4)))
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

# ---- rskval: bands, intervals at cuts, a time horizon, the formulas -----

test_that("rskval: the documented formulas with counts, from their text", {
  s <- c(0.2, 0.2, 0.5, 0.5, 0.5, 0.7, 0.9, 0.3, 0.6, 0.6)
  y <- c(0, 1, 0, 1, 1, 0, 1, 0, 0, 1)
  w <- c(3, 1, 2, 4, 1, 2, 5, 6, 1, 2)
  r <- rskval(s, y, w = w, bins = 3, cut = 0.5, cuts = c(0.3, 0.6),
              cost = 3, level = 0.9)
  i1 <- which(y == 1)
  i0 <- which(y == 0)
  m <- sum(w[i1])
  n <- sum(w[i0])
  psi <- outer(s[i1], s[i0], function(a, b) (a > b) + 0.5 * (a == b))
  A <- sum(outer(w[i1], w[i0]) * psi) / (m * n)
  v10 <- drop(psi %*% w[i0]) / n
  v01 <- drop(w[i1] %*% psi) / m
  va <- sum(w[i1] * (v10 - A)^2) / (m - 1) / m +
    sum(w[i0] * (v01 - A)^2) / (n - 1) / n
  expect_equal(c(r$auc$n1, r$auc$n0, r$auc$auc, r$auc$se),
               c(m, n, A, sqrt(va)), tolerance = 1e-13)
  h <- qnorm(0.95) * sqrt(va) / (A * (1 - A))
  expect_equal(c(r$auc$lo, r$auc$hi), plogis(qlogis(A) + c(-h, h)))
  # the bins: ceiling(bins c / N - 1e-9), c the cases at or below
  N <- sum(w)
  cnt <- vapply(s, function(v) sum(w[s <= v]), 0)
  b <- ceiling(3 * cnt / N - 1e-9)
  b <- match(b, sort(unique(b)))
  nb <- tapply(w, b, sum)
  pb <- tapply(w * s, b, sum) / nb
  ob <- tapply(w * y, b, sum) / nb
  expect_equal(r$tab$n, as.numeric(nb))
  expect_equal(r$tab$pred, as.numeric(pb))
  expect_equal(r$tab$obs, as.numeric(ob))
  x <- as.numeric(nb * ob)
  expect_equal(r$tab$lo, qbeta(0.05, x, nb - x + 1), ignore_attr = TRUE)
  expect_equal(r$tab$hi, qbeta(0.95, x + 1, nb - x), ignore_attr = TRUE)
  o <- m / N
  bs <- sum(w * (s - y)^2) / N
  expect_equal(unlist(r$brier[-1], use.names = FALSE),
               c(bs, sum(nb * (pb - ob)^2) / N, sum(nb * (ob - o)^2) / N,
                 o * (1 - o), o, 1 - bs / (o * (1 - o))))
  E <- as.numeric(nb * pb)
  expect_equal(c(r$cal$ece, r$cal$mce, r$cal$hl, r$cal$oe),
               c(sum(nb * abs(ob - pb)) / N, max(abs(ob - pb)),
                 sum((x - E)^2 / (E * (1 - E / nb))), m / sum(w * s)))
  expect_equal(r$cal$hlp, pchisq(r$cal$hl, 1, lower.tail = FALSE))
  # the calibration regressions: the likelihood equations hold
  lp <- qlogis(s)
  ph <- plogis(r$cal$int + r$cal$slope * lp)
  expect_lt(max(abs(c(sum(w * (y - ph)), sum(w * (y - ph) * lp)))), 1e-8)
  X <- cbind(1, lp)
  se <- sqrt(diag(solve(crossprod(X * (w * ph * (1 - ph)), X))))
  expect_equal(c(r$cal$intlo, r$cal$slopehi),
               c(r$cal$int - qnorm(0.95) * se[[1]],
                 r$cal$slope + qnorm(0.95) * se[[2]]), tolerance = 1e-8)
  expect_lt(abs(sum(w * (y - plogis(r$cal$citl + lp)))), 1e-8)
  # the cut: positive above it
  tp <- sum(w[s > 0.5 & y == 1])
  fp <- sum(w[s > 0.5 & y == 0])
  tn <- sum(w[s <= 0.5 & y == 0])
  fn <- sum(w[s <= 0.5 & y == 1])
  t1 <- r$thr
  expect_equal(c(t1$tp, t1$fp, t1$tn, t1$fn), c(tp, fp, tn, fn))
  expect_equal(c(t1$sens, t1$spec, t1$ppv, t1$npv),
               c(tp / (tp + fn), tn / (tn + fp), tp / (tp + fp),
                 tn / (tn + fn)))
  expect_equal(c(t1$senslo, t1$senshi),
               c(qbeta(0.05, tp, fn + 1), qbeta(0.95, tp + 1, fn)))
  expect_equal(c(t1$npvlo, t1$npvhi),
               c(qbeta(0.05, tn, fn + 1), qbeta(0.95, tn + 1, fn)))
  expect_equal(t1$cerr, (3 * fn + fp) / (3 * (tp + fn) + fp + tn))
  # the bands
  bd <- r$band
  expect_identical(bd$band, c("<= 0.3", "(0.3, 0.6]", "> 0.6"))
  k <- findInterval(s, c(0.3, 0.6), left.open = TRUE) + 1
  expect_equal(bd$n, as.numeric(tapply(w, k, sum)))
  expect_equal(bd$obs, as.numeric(tapply(w * y, k, sum) / tapply(w, k, sum)))
  expect_equal(bd$hi[1L], qbeta(0.95, 1 + 1, 10 - 1))
  # the paired variance is DeLong's L S L' for L = (1, -1)
  s2 <- c(0.4, 0.1, 0.6, 0.3, 0.8, 0.2, 0.7, 0.5, 0.9, 0.35)
  q <- rskval(s, y, w = w, score2 = s2)$pair
  p2 <- outer(s2[i1], s2[i0], function(a, b) (a > b) + 0.5 * (a == b))
  A2 <- sum(outer(w[i1], w[i0]) * p2) / (m * n)
  d10 <- v10 - drop(p2 %*% w[i0]) / n
  d01 <- v01 - drop(w[i1] %*% p2) / m
  vd <- sum(w[i1] * (d10 - (A - A2))^2) / (m - 1) / m +
    sum(w[i0] * (d01 - (A - A2))^2) / (n - 1) / n
  expect_equal(c(q$dif, q$se), c(A - A2, sqrt(vd)), tolerance = 1e-13)
})

test_that("rskval: values of the mapping of the risk-tool papers", {
  s <- c(0, 0, 0, 1, 1, 2, 2, 2, 3, 3)
  y <- c(0, 0, 1, 0, 1, 1, 0, 1, 1, 1)
  r <- rskval(plogis(-2 + s), y)
  expect_equal(r$cal$ece, 0.2142391, tolerance = 1e-6)
  expect_equal(r$auc$auc, 0.7708333, tolerance = 1e-6)
  # the mean over cases of |p - rate of the cases with that score|
  expect_equal(r$cal$ece, mean(abs(plogis(-2 + s) - ave(y, s))))
  b <- rskval(c(0.1, 0.2, 0.7, 0.3, 0.6), c(0, 0, 1, 0, 1))$brier
  expect_equal(c(b$brier, b$zero, b$unc, b$scaled),
               c(0.078, 0.4, 0.24, 0.675))
})

test_that("rskval: the outcome by a horizon, dropped or weighted", {
  tm <- c(1, 2, 2, 3, 4, 4, 5, 6, 6, 7, 8, 9)
  ev <- c(1, 0, 1, 1, 0, 1, 0, 1, 0, 1, 0, 1)
  p <- c(0.8, 0.3, 0.6, 0.7, 0.2, 0.5, 0.4, 0.6, 0.1, 0.3, 0.2, 0.4)
  # by time 5: events at 1, 2, 3, 4; followed past 5, or to 5 exactly
  # without an event: rows 7 to 12; censored before: rows 2 and 5
  y <- c(1, NA, 1, 1, NA, 1, 0, 0, 0, 0, 0, 0)
  k <- !is.na(y)
  d <- rskval(p, time = tm, event = ev, at = 5, cens = "drop")
  expect_equal(d[c("auc", "brier", "cal", "tab")],
               rskval(p[k], y[k])[c("auc", "brier", "cal", "tab")])
  expect_identical(c(d$at, d$cens), c("5", "drop"))
  expect_output(print(d), "outcome by time 5 \\(drop\\)")
  # G just before u. Censoring at 2: the event at 2 goes first, so 9
  # later rows and the censored one are at risk; at 4: 6 later rows
  # and the censored one
  g2 <- 1 - 1 / 10
  g4 <- g2 * (1 - 1 / 7)
  w <- c(1, 0, 1, 1 / g2, 0, 1 / g2, rep(1 / g4, 6))
  r <- rskval(p, time = tm, event = ev, at = 5)
  i1 <- which(k & y == 1)
  i0 <- which(k & y == 0)
  psi <- outer(p[i1], p[i0], function(a, b) (a > b) + 0.5 * (a == b))
  A <- sum(outer(w[i1], w[i0]) * psi) / (sum(w[i1]) * sum(w[i0]))
  expect_equal(r$auc$auc, A, tolerance = 1e-13)
  expect_equal(r$auc$n1, sum(w[i1]))
  expect_equal(r$brier$brier, sum(w[k] * (p[k] - y[k])^2) / sum(w[k]))
  expect_equal(r$cal$oe, sum(w[i1]) / sum(w[k] * p[k]))
  # the weights sum to the cases: nobody is lost
  expect_equal(r$n, 12)
  # estimated weights: no standard errors, intervals or tests
  expect_true(all(is.na(r$auc[c("se", "lo", "hi")])))
  expect_true(all(is.na(r$cal[c("intlo", "slopehi", "hl", "hlp")])))
  expect_true(all(is.na(r$tab[c("lo", "hi")])))
  expect_false(is.na(r$cal$slope))
  t1 <- rskval(p, time = tm, event = ev, at = 5, cut = 0.45, cuts = 0.45,
               grp = rep(c("a", "b"), 6))
  expect_true(all(is.na(t1$thr[c("senslo", "npvhi")])))
  expect_true(all(is.na(t1$band[c("lo", "hi")])))
  expect_true(all(is.na(t1$dif[c("se", "z", "p")])))
  expect_equal(t1$thr$sens[1L], sum(w[i1][p[i1] > 0.45]) / sum(w[i1]))
  # nobody censored before the horizon: both methods are the plain one
  a <- rskval(p, time = tm, event = ev, at = 1.5)
  b <- rskval(p, as.numeric(tm <= 1.5 & ev == 1))
  expect_equal(a$auc, b$auc)
  expect_false(is.na(a$auc$se) && !is.na(b$auc$se))
  # counts enter the censoring estimate as repeated rows
  cnt <- c(2, 1, 1, 3, 2, 1, 1, 2, 1, 1, 2, 1)
  i <- rep(seq_along(tm), cnt)
  x1 <- rskval(p, time = tm, event = ev, at = 5, w = cnt)
  x2 <- rskval(p[i], time = tm[i], event = ev[i], at = 5)
  expect_equal(x1$auc, x2$auc, tolerance = 1e-12)
  expect_equal(x1$brier, x2$brier, tolerance = 1e-12)
  errs("rskval", list(
    list("give `y`, or `time`, `event` and `at` without `y`", p,
         time = tm, event = ev),
    list("give `y`, or `time`, `event` and `at` without `y`", p,
         y = ev, time = tm, event = ev, at = 5),
    list("`at` must be a single number", p, time = tm, event = ev,
         at = c(1, 2)),
    list("`at` must be positive", p, time = tm, event = ev, at = 0),
    list("`time` must be at least 0", p, time = -tm, event = ev, at = 5),
    list("`event` must be 0 or 1", p, time = tm, event = ev + 1, at = 5),
    list("`time` must have one value per row, 12", p, time = tm[-1],
         event = ev[-1], at = 5),
    list("`y` must hold both outcomes", p, time = tm, event = ev,
         at = 0.5),
    list("`cens` must be one of", p, time = tm, event = ev, at = 5,
         cens = "km"),
    list("`cuts` must be increasing", p, ev, cuts = c(0.5, 0.2))
  ))
})

test_that("rskval: weighting recovers what dropping loses", {
  set.seed(3)
  n <- 4000
  lp <- rnorm(n)
  tt <- rexp(n, 0.3 * exp(lp))
  cc <- pmin(rexp(n, 0.25), 4)
  p <- 1 - exp(-0.6 * exp(lp))
  full <- rskval(p, as.numeric(tt <= 2))
  ip <- rskval(p, time = pmin(tt, cc), event = tt <= cc, at = 2)
  dr <- rskval(p, time = pmin(tt, cc), event = tt <= cc, at = 2,
               cens = "drop")
  expect_lt(abs(ip$cal$oe - full$cal$oe), 0.03)
  expect_gt(dr$cal$oe - full$cal$oe, 0.06)
  expect_lt(abs(ip$auc$auc - full$auc$auc), 0.01)
  expect_lt(abs(ip$brier$brier - full$brier$brier), 0.005)
  skip_if_not_installed("prodlim")
  tm <- pmin(tt, cc)[1:300]
  ev <- as.numeric(tt <= cc)[1:300]
  G <- prodlim::prodlim(prodlim::Hist(tm, ev) ~ 1, reverse = TRUE)
  gm <- function(u) stats::predict(G, times = u - 1e-9)
  y1 <- ev == 1 & tm <= 2
  w <- ifelse(tm > 2, 1 / gm(2), 0)
  w <- ifelse(y1, 1 / vapply(tm, gm, 0), w)
  r <- rskval(p[1:300], time = tm, event = ev, at = 2)
  expect_equal(r$brier$brier, sum(w * (p[1:300] - y1)^2) / sum(w),
               tolerance = 1e-10)
  expect_equal(r$auc$n1, sum(w[y1]), tolerance = 1e-10)
})

# ---- cmprk: the documented formulas, computed from their text -----------

test_that("cmprk: the variance of the incidence, term by term", {
  r <- cmprk(c2t, c2c, c2g, w = rep(c(1, 2), 12), level = 0.9)
  for (g in c("a", "b")) {
    i <- c2g == g
    w <- rep(c(1, 2), 12)[i]
    tm <- sort(unique(c2t[i]))
    n <- vapply(tm, function(u) sum(w[c2t[i] >= u]), 0)
    d <- vapply(tm, function(u) sum(w[c2t[i] == u & c2c[i] != 0]), 0)
    dk <- vapply(tm, function(u) sum(w[c2t[i] == u & c2c[i] == 1]), 0)
    S <- cumprod(1 - d / n)
    Sm <- c(1, S[-length(S)])
    f <- cumsum(Sm * dk / n)
    v <- vapply(seq_along(tm), function(J) {
      j <- seq_len(J)
      sum((f[J] - f[j])^2 * ifelse(n[j] > d[j],
                                    d[j] / (n[j] * (n[j] - d[j])), 0) +
            Sm[j]^2 * dk[j] * (n[j] - dk[j]) / n[j]^3 -
            2 * (f[J] - f[j]) * Sm[j] * dk[j] / n[j]^2)
    }, 0)
    a <- r$cif[r$cif$grp == g & r$cif$cause == "1", ]
    expect_equal(a$nrisk, n)
    expect_equal(a$cif, f, tolerance = 1e-13)
    expect_equal(a$se, sqrt(v), tolerance = 1e-10)
    ok <- f > 0 & f < 1
    e <- qnorm(0.95) * sqrt(v[ok]) / (f[ok] * log(f[ok]))
    expect_equal(a$lo[ok], f[ok]^exp(-e), tolerance = 1e-10)
    expect_equal(a$hi[ok], f[ok]^exp(e), tolerance = 1e-10)
  }
})

test_that("cmprk: Gray's score and covariance, term by term", {
  # three groups, ties of every kind
  tm <- c(1, 2, 2, 3, 3, 3, 4, 5, 5, 6, 6, 7, 2, 2, 3, 4, 4, 5, 6, 6, 7, 8,
          1, 3, 3, 4, 5, 5, 6, 7, 7, 8, 9, 9)
  cs <- c(1, 1, 2, 1, 1, 0, 2, 1, 2, 1, 0, 1, 2, 1, 1, 1, 2, 0, 1, 1, 2, 1,
          1, 2, 1, 0, 1, 1, 2, 2, 1, 1, 0, 1)
  gp <- rep(c("a", "b", "c"), c(12, 10, 12))
  r <- cmprk(tm, cs, gp)
  ut <- sort(unique(tm))
  G <- 3
  M <- length(ut)
  lev <- c("a", "b", "c")
  nn <- dk <- oo <- Sm <- Sp <- Fm <- matrix(0, M, G)
  for (g in 1:G) {
    i <- gp == lev[g]
    S <- 1
    f <- 0
    for (j in 1:M) {
      nn[j, g] <- sum(tm[i] >= ut[j])
      dk[j, g] <- sum(tm[i] == ut[j] & cs[i] == 1)
      oo[j, g] <- sum(tm[i] == ut[j] & cs[i] == 2)
      Sm[j, g] <- S
      Fm[j, g] <- f
      if (nn[j, g] > 0) {
        f <- f + S * dk[j, g] / nn[j, g]
        S <- S * (1 - (dk[j, g] + oo[j, g]) / nn[j, g])
      }
      Sp[j, g] <- S
    }
  }
  h <- ifelse(nn > 0 & Sm > 0, nn / Sm, 0)
  R <- h * (1 - Fm)
  D <- rowSums(dk)
  dF <- D / rowSums(h)
  F0 <- cumsum(dF)
  dG <- dF / (1 - c(0, F0[-M]))
  z <- colSums(dk - R * D / rowSums(R))
  V <- matrix(0, G, G)
  for (l in 1:G) {
    e <- vapply(1:G, function(g) h[, g] * ((g == l) - h[, l] / rowSums(h)),
                numeric(M))
    cc <- apply(e * dG, 2, function(v) {
      vapply(seq_len(M), function(j) sum(v[seq_len(M) > j]), 0)
    })
    b <- ifelse(Sp[, l] > 0, 1 - (1 - F0) / Sp[, l], 0)
    ml <- Sm[, l] * rowSums(h)
    tau <- ifelse(ml > 1, pmax(ml - D, 0) / (ml - 1), 0)
    tau <- ifelse(D <= 1, 1, tau)
    v1 <- ifelse(h[, l] > 0, dF / h[, l], 0) * tau
    dl <- dk[, l] + oo[, l]
    v2 <- ifelse(nn[, l] > dl,
                 (1 - F0)^2 * oo[, l] / (nn[, l] - dl)^2 *
                   (nn[, l] - oo[, l]) / pmax(nn[, l] - 1, 1), 0)
    for (g in 1:G) {
      for (k in 1:G) {
        V[g, k] <- V[g, k] +
          sum((e[, g] + cc[, g] * b) * (e[, k] + cc[, k] * b) * v1 +
                cc[, g] * cc[, k] * v2)
      }
    }
  }
  st <- sum(z[1:2] * solve(V[1:2, 1:2], z[1:2]))
  expect_equal(r$test$stat[1L], st, tolerance = 1e-10)
  expect_equal(r$test$p[1L], pchisq(st, 2, lower.tail = FALSE))
  # the scores sum to 0 and the statistic does not depend on the group
  # left out
  expect_lt(abs(sum(z)), 1e-12)
  expect_equal(sum(z[2:3] * solve(V[2:3, 2:3], z[2:3])), st)
  re <- cmprk(tm, cs, c(a = "z", b = "y", c = "x")[gp])
  expect_equal(re$test$stat, r$test$stat, tolerance = 1e-10)
  skip_if_not_installed("cmprsk")
  expect_equal(r$test$stat,
               unname(cmprsk::cuminc(tm, cs, gp)$Tests[, "stat"]),
               tolerance = 1e-10)
})

# ---- dynprb: the documented formulas, computed from their text ----------

test_that("dynprb: information, sandwich and delta method by differences", {
  d <- dpsim(60, 5, seed = 4)
  r <- dynprb(d, "id", "y", "wave", "x", nq = 30)
  e <- d[d$wave > 1, ]
  e$lag <- d$y[d$wave < 5]
  e$y0 <- d$y[d$wave == 1][e$id]
  e$mx <- ave(e$x, e$id)
  Z <- cbind(e$lag, e$x, 1, e$y0, e$mx)
  q <- 2 * e$y - 1
  rows <- split(seq_len(nrow(e)), e$id)
  # log L_i by stats::integrate(), the integral of the help page
  lli <- function(par) {
    eta <- drop(Z %*% par[1:5])
    vapply(rows, function(i) {
      f <- function(u) {
        vapply(u, function(v) prod(pnorm(q[i] * (eta[i] + par[6] * v))),
               0) * dnorm(u)
      }
      log(stats::integrate(f, -Inf, Inf, rel.tol = 1e-11,
                           abs.tol = 0)$value)
    }, 0)
  }
  b <- r$coef$est
  expect_equal(r$stat[["loglik"]], sum(lli(b)), tolerance = 1e-8)
  h <- 1e-3
  g <- vapply(1:6, function(k) {
    u <- replace(numeric(6), k, h)
    (lli(b + u) - lli(b - u)) / (2 * h)
  }, numeric(60))
  # the scores sum to 0 at the maximum
  expect_lt(max(abs(colSums(g))), 1e-3)
  H <- matrix(0, 6, 6)
  l0 <- sum(lli(b))
  for (j in 1:6) {
    for (k in j:6) {
      uj <- replace(numeric(6), j, h)
      uk <- replace(numeric(6), k, h)
      H[j, k] <- H[k, j] <- if (j == k) {
        (sum(lli(b + uj)) - 2 * l0 + sum(lli(b - uj))) / h^2
      } else {
        (sum(lli(b + uj + uk)) - sum(lli(b + uj - uk)) -
           sum(lli(b - uj + uk)) + sum(lli(b - uj - uk))) / (4 * h^2)
      }
    }
  }
  V <- solve(-H)
  expect_equal(r$var, V, ignore_attr = TRUE, tolerance = 2e-3)
  expect_equal(r$coef$se, sqrt(diag(V)), tolerance = 1e-3)
  expect_equal(r$rvar, V %*% crossprod(g) %*% V, ignore_attr = TRUE,
               tolerance = 5e-3)
  # the average partial effect and its delta-method standard errors
  ape <- function(par) {
    m <- drop(Z %*% par[1:5]) - par[1] * Z[, 1]
    s <- sqrt(1 + par[6]^2)
    mean(pnorm((par[1] + m) / s) - pnorm(m / s))
  }
  gr <- vapply(1:6, function(k) {
    u <- replace(numeric(6), k, 1e-6)
    (ape(b + u) - ape(b - u)) / 2e-6
  }, 0)
  expect_equal(r$ape[["est"]], ape(b), tolerance = 1e-12)
  expect_equal(r$ape[["se"]], sqrt(sum(gr * (r$var %*% gr))),
               tolerance = 1e-6)
  expect_equal(r$ape[["rse"]], sqrt(sum(gr * (r$rvar %*% gr))),
               tolerance = 1e-6)
  expect_equal(unname(r$ape[c("lo", "hi")]),
               r$ape[["est"]] + c(-1, 1) * qnorm(0.975) * r$ape[["se"]])
  expect_equal(r$ape[["pool"]], ape(c(r$pool$est, 0)), tolerance = 1e-12)
  expect_equal(r$coef$rse, sqrt(diag(r$rvar)), ignore_attr = TRUE)
  expect_equal(r$coef$p[1:5], 2 * pnorm(-abs(b[1:5] / r$coef$se[1:5])))
  # the pooled probit: the likelihood equations of the probit hold
  bp <- r$pool$est
  lam <- q * dnorm(drop(Z %*% bp)) / pnorm(q * drop(Z %*% bp))
  expect_lt(max(abs(colSums(lam * Z))), 1e-8)
  expect_equal(r$stat[["loglik0"]],
               sum(pnorm(q * drop(Z %*% bp), log.p = TRUE)))
})

test_that("dynprb: the quadrature rule of the help page", {
  # one person, by hand: mode, scale, nodes and weights
  y <- c(1, 0, 1, 1)
  eta <- c(0.3, -0.2, 0.5, 0.1)
  sg <- 0.9
  q <- 2 * y - 1
  lf <- function(u) {
    vapply(u, function(v) sum(pnorm(q * (eta + sg * v), log.p = TRUE)), 0) +
      dnorm(u, log = TRUE)
  }
  o <- stats::optimize(lf, c(-5, 5), maximum = TRUE, tol = 1e-12)
  uh <- o$maximum
  d2 <- (lf(uh + 1e-4) - 2 * lf(uh) + lf(uh - 1e-4)) / 1e-8
  sh <- 1 / sqrt(-d2)
  ev <- environment(dynprb)
  gh <- ev$.dpgh(15)
  # the rule integrates polynomials against exp(-a^2)
  expect_equal(sum(gh$w), sqrt(pi), tolerance = 1e-12)
  expect_equal(sum(gh$w * gh$x^2), sqrt(pi) / 2, tolerance = 1e-12)
  expect_equal(sum(gh$w * gh$x^4), 3 * sqrt(pi) / 4, tolerance = 1e-12)
  L <- sqrt(2) * sh * sum(gh$w * exp(gh$x^2) *
                            exp(lf(uh + sqrt(2) * sh * gh$x)))
  ex <- stats::integrate(function(u) exp(lf(u)), -Inf, Inf,
                         rel.tol = 1e-12)$value
  expect_equal(L, ex, tolerance = 1e-9)
  a <- list(y = y, Z = cbind(eta), p = rep(1L, 4), n = 1L)
  expect_equal(ev$.dpll(a, c(1, sg), gh)$ll, log(ex), tolerance = 1e-9)
})

test_that("rskval: separation leaves the calibration line NA", {
  p <- c(0.1, 0.2, 0.7, 0.3, 0.6)
  y <- c(0, 0, 1, 0, 1)
  r <- rskval(p, y)$cal
  # the scores order the outcomes perfectly: no finite maximum
  expect_true(is.na(r$int))
  expect_true(is.na(r$slope))
  expect_true(is.na(r$intlo))
  # calibration in the large still has one: an intercept with an offset
  f <- suppressWarnings(glm(y ~ 1, binomial, offset = qlogis(p)))
  expect_equal(r$citl, unname(coef(f)), tolerance = 1e-8)
  expect_equal(r$citl, 0.109144464957391, tolerance = 1e-9)
})

test_that("rskval: alt, the other measure by bin and group, by hand", {
  s <- c(0.1, 0.2, 0.2, 0.4, 0.5, 0.5, 0.7, 0.8, 0.9, 0.9)
  y <- c(0, 0, 1, 0, 1, 0, 1, 1, 0, 1)
  g <- c("a", "b", "a", "b", "a", "b", "a", "b", "a", "b")
  a <- c(2, 5, 1, 4, 3, 7, 2, 6, 4, 8)
  w <- c(1, 2, 1, 1, 3, 1, 1, 2, 1, 1)
  r <- rskval(s, y, grp = g, bins = 3, alt = a, w = w)
  # the bins are those of tab for all cases: 4, 5 and 5 cases
  b <- c(1, 1, 1, 2, 2, 2, 3, 3, 3, 3)
  expect_equal(r$tab$n[r$tab$grp == "all"], c(4, 5, 5))
  for (k in c("all", "a", "b")) {
    for (j in 1:3) {
      i <- b == j & (k == "all" | g == k)
      n <- sum(w[i])
      m <- sum(w[i] * a[i]) / n
      se <- sqrt(sum(w[i] * (a[i] - m)^2) / ((n - 1) * n))
      o <- r$alt[r$alt$grp == k & r$alt$bin == j, ]
      expect_equal(c(o$n, o$mean, o$se, o$lo, o$hi),
                   c(n, m, se, m - qnorm(0.975) * se, m + qnorm(0.975) * se))
    }
  }
  # bin 1: a holds 0.1 (2) and 0.2 (1); b holds 0.2 twice (5)
  expect_equal(r$alt$mean[r$alt$grp == "a"][1], 1.5)
  expect_equal(r$alt$mean[r$alt$grp == "b"][1], 5)
  d <- r$altdif
  ma <- r$alt[r$alt$grp == "a", ]
  mb <- r$alt[r$alt$grp == "b", ]
  expect_equal(d$dif, ma$mean - mb$mean)
  expect_equal(d$se, sqrt(ma$se^2 + mb$se^2))
  expect_equal(d$p, 2 * pnorm(-abs(d$dif / d$se)))
  expect_equal(c(d$g1[1], d$g2[1]), c("a", "b"))
  # rows with counts are the rows repeated
  i <- rep(seq_along(s), w)
  e <- rskval(s[i], y[i], grp = g[i], bins = 3, alt = a[i])
  expect_equal(e$alt, r$alt)
  # without groups no altdif; a horizon with weights blanks the errors
  expect_null(rskval(s, y, alt = a)$altdif)
  h <- rskval(s, time = c(1, 9, 2, 3, 8, 9, 1, 2, 7, 9),
              event = c(1, 0, 1, 0, 1, 0, 1, 1, 0, 1), at = 5, alt = a)
  expect_true(all(is.na(h$alt$se)))
  expect_false(anyNA(h$alt$mean))
  expect_error(rskval(s, y, alt = a[-1]), "`alt` must have one value per row")
  expect_error(rskval(s, y, alt = c(NA, a[-1])), "`alt` must be finite")
})
