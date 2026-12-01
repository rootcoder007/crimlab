# Print methods and argument refusals of ptstaf(), runtst(), cnftab(),
# rsfor(), qsamp(), ppssmp(), ptintv(), ncntst(), mipmm(), mgwreg(),
# pmeta() and sndcmp().

test_that("ptstaf prints its periods and refuses a zero period length", {
  r <- ptstaf(c(one = 3673, two = 5280, three = 2124), tpc = 1, days = 365,
              share = 0.25, srf = 1.8)
  out <- capture.output(v <- withVisible(print(r)))
  expect_false(v$visible)
  expect_match(out[1], " to assign over 3 periods$")
  r1 <- ptstaf(7.52, 1, plen = 1, days = 1, share = 0.6, srf = 1 / 0.75)
  expect_match(capture.output(print(r1))[1], " over 1 period$")
  expect_error(ptstaf(7.52, 1, plen = 0), "`plen` must be positive")
})

test_that("runtst prints both kinds and refuses infinite values", {
  ab <- runtst(c(3, 9, 1, 8, 2, 7, 4, 6))
  out <- capture.output(v <- withVisible(print(ab)))
  expect_false(v$visible)
  expect_true(any(grepl("split at", out, fixed = TRUE)))
  ud <- runtst(c(1, 3, 2, 5, 4, 6, 8, 7, 9), type = "ud")
  expect_true(any(grepl("values with non-zero differences",
                        capture.output(print(ud)), fixed = TRUE)))
  expect_error(runtst(c(1, Inf, 2, 3), type = "ud"), "`x` must be finite")
  expect_error(runtst(c(1, Inf, 2, 3)), "`x` must be finite")
  f <- factor(c("a", "b", "a", "a", "b", "b"), levels = c("a", "b", "z"))
  # unused levels are dropped: two kinds of value
  expect_identical(runtst(f)$n1 + runtst(f)$n2, 6L)
})

test_that("cnftab takes factors and refuses a bad base or loss", {
  y <- factor(c(0, 1, 1, 0, 1, 0, 0, 1), levels = c(0, 1))
  p <- factor(c(0, 1, 0, 0, 1, 1, 0, 1), levels = c(0, 1))
  r <- cnftab(y, p)
  r2 <- cnftab(as.integer(as.character(y)), as.integer(as.character(p)))
  expect_equal(r$tab, r2$tab, ignore_attr = TRUE)
  g <- rep(c("a", "b"), 4)
  expect_error(cnftab(y, p, g, base = c(1, 2)),
               "`base` must be one group's label or position")
  expect_error(cnftab(y, p, loss = matrix(0, 2, 2)),
               "`loss` must have a positive entry")
})

test_that("rsfor takes logical events and mtry, plots new rows", {
  set.seed(1)
  x <- cbind(age = runif(60, 18, 60), prior = rpois(60, 2))
  t0 <- rexp(60, exp(-3 + 0.4 * x[, 2]))
  ev <- t0 <= 40
  tm <- pmin(t0, 40)
  a <- rsfor(tm, ev, x, ntree = 5, mtry = 1)
  b <- rsfor(tm, as.numeric(ev), x, ntree = 5, mtry = 1)
  expect_identical(a$surv, b$surv)
  expect_error(rsfor(tm, ev + 1, x, ntree = 5),
               "`time` and `event` \\(0 or 1\\) must have one value per row")
  n <- rsfor(tm, ev, x, ntree = 5, newx = x[1:3, ])
  expect_false(is.null(n$psurv))
  expect_identical(drw(plot(n)), n)
})

test_that("qsamp: a zero horizon, several servers", {
  z <- qsamp(at = 0, st = 0)
  expect_identical(z$lq, 0)
  expect_identical(z$util, 0)
  q <- qsamp(at = c(0, 1, 2, 3), st = c(2, 2, 2, 2), c = 2)
  expect_match(capture.output(print(q))[1], "4 customers, 2 servers")
})

test_that("ppssmp prints its balance and takes a data frame", {
  set.seed(1)
  fr <- data.frame(e = runif(60), n = runif(60), calls = rpois(60, 20) + 1)
  s <- ppssmp(fr$calls, 10, "lpm", x = fr[, c("e", "n")], seed = 3)
  out <- capture.output(v <- withVisible(print(s)))
  expect_false(v$visible)
  expect_false(is.null(s$bal))
  expect_identical(nrow(s$draw), 10L)
  # the weights are the inverse inclusion probabilities
  expect_identical(s$draw$w, 1 / s$draw$pik)
  c1 <- ppssmp(fr$calls, 10, "cube", x = fr[, "calls", drop = FALSE],
               seed = 3)
  expect_identical(nrow(c1$draw), 10L)
})

test_that("ptintv refuses zero shares, hours and lengths", {
  expect_error(ptintv(120, units = 3, speed = 20, fu = 0),
               "`fu` must be positive")
  expect_error(ptintv(120, units = 3, speed = 20, wc = 0),
               "`wc` must be positive")
  expect_error(ptintv(120, units = 3, speed = 20, slen = 0),
               "`slen` must be positive")
  expect_error(ptintv(c(100, 120), units = 3, speed = c(20, 25, 30)),
               "recycle to a common length \\(2, 3")
})

test_that("ncntst refuses a level of 0 or 1", {
  mix <- data.frame(locus = "L", allele = c("a", "b", "c", "d"))
  freq <- data.frame(locus = "L", allele = c("a", "b", "c", "d"),
                     freq = c(0.1, 0.2, 0.05, 0.15))
  ref <- data.frame(id = c("V", "S"), locus = "L", a1 = c("a", "c"),
                    a2 = c("b", "d"))
  expect_error(ncntst(mix, freq, ref, poi = "S", known = "V", level = 1),
               "`level` must be in \\(0, 1\\)")
})

test_that("mipmm checks the columns it imputes", {
  d <- data.frame(a = c(1, NA, 3, 4), b = c(2, 3, NA, 5),
                  t = c("x", "y", "x", "y"))
  expect_error(mipmm(d, NULL), "`y` must name columns of `data`, got NULL")
  expect_error(mipmm(d, 1), "`y` must name columns of `data`")
  expect_error(mipmm(d, "zz"), "`y` names columns not in `data`: zz")
  expect_error(mipmm(d, c("a", "a")), "`y` names a column twice")
  expect_error(mipmm(d, "t"), "column `t` must be numeric, got character")
})

test_that("mgwreg warns without convergence; plot by name, flat surface", {
  set.seed(1)
  u <- runif(40)
  v <- runif(40)
  x1 <- rnorm(40)
  y <- 1 + 2 * u * x1 + rnorm(40, sd = 0.3)
  expect_warning(m <- mgwreg(y, cbind(x1 = x1), u, v, maxit = 1),
                 "did not converge in 1 rounds")
  d <- drw(plot(m, which = "x1"))
  expect_false(is.null(d))
  m$coef[, "x1"] <- 2
  expect_false(is.null(drw(plot(m, which = "x1"))))
})

test_that("pmeta: labels, equal studies and a plot without se", {
  expect_error(pmeta(c(1, 2, 3), w = c(1, 1, 1), lab = "a"),
               "`lab` must have one label per study")
  r <- pmeta(c(0.3, 0.3, 0.3), se = c(0.1, 0.2, 0.1), method = "dl")
  # identical estimates: no heterogeneity
  expect_identical(r$het$i2, 0)
  expect_identical(r$het$tau2, 0)
  f <- pmeta(c(1, 2, 4), w = c(1, 2, 1), lab = c("x", "y", "z"))
  expect_false(is.null(drw(plot(f))))
})

test_that("sndcmp prints and plots both methods and types", {
  x <- c(10, 14, 8, 12, 11, 15, 9, 13, 13, 17, 10, 15, 14, 19, 12, 16)
  d <- sndcmp(x, per = 4, type = "mult")
  out <- capture.output(v <- withVisible(print(d)))
  expect_false(v$visible)
  expect_match(out[1], "classical, multiplicative")
  k <- keeps(plot(d))
  expect_false(k$visible)
  expect_true(k$par)
  s <- sndcmp(c(x, x), per = 4, mthd = "stl", ns = 7)
  expect_match(capture.output(print(s))[1], "STL, additive")
  expect_false(is.null(drw(plot(s))))
  expect_error(sndcmp(c(x[1:3], NA, Inf, x[6:16]), per = 4),
               "`y` must be finite or missing")
})
