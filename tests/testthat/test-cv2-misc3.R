# Single branches of small functions: print methods (mgq, poltr, rdloc,
# grprr), argument refusals (plntfx, rcours, rcttml, roemer), a given
# prior (nbfit), unnamed columns (qrfor) and one-sided power plots.

test_that("mgq prints the Allen-Cunneen approximation", {
  q <- mgq(lam = 0.5, mu = 0.2, cs2 = 0.6, c = 3, ca2 = 0.8)
  out <- capture.output(v <- withVisible(print(q)))
  expect_false(v$visible)
  expect_match(out[1], "^mgq: G/G/c, Allen-Cunneen \\(approximate\\); c = 3")
})

test_that("nbfit takes a prior", {
  set.seed(1)
  x <- data.frame(age = rnorm(60, 30, 8))
  y <- factor(ifelse(x$age < 28, "fail", "none"))
  a <- nbfit(x, y, prior = c(fail = 0.5, none = 0.5))
  b <- nbfit(x, y)
  expect_equal(unname(a$prior), c(0.5, 0.5))
  expect_false(isTRUE(all.equal(a$prior, b$prior)))
})

test_that("plntfx needs more rows than covariates plus two", {
  d <- data.frame(y = c(1, 2, 3), t = c(0, 1, 0), a = c(1, 5, 2))
  expect_error(plntfx(d, "y", "t", x = "a", eff = 0.1),
               "`data` needs more rows than covariates plus two")
})

test_that("poltr prints a tree whose cuts are at quantiles", {
  set.seed(6)
  n <- 120
  x <- matrix(runif(n * 2), n, dimnames = list(NULL, c("a", "b")))
  d <- rbinom(n, 1, 0.5)
  y <- (x[, 2] - 0.5) * d + rnorm(n, sd = 0.1)
  f <- poltr(x, y, d, m1 = 0, m0 = 0, ps = 0.5, depth = 1, bins = 4)
  expect_false(f$exact)
  expect_match(capture.output(print(f))[1], " \\(cuts at quantiles\\)$")
})

test_that("qrfor names unnamed columns V1, V2", {
  set.seed(1)
  x <- matrix(runif(100), 50)
  y <- rpois(50, exp(1 + 2 * x[, 1]))
  f <- qrfor(x, y, newx = x[1:2, ], ntree = 10)
  g <- qrfor(cbind(V1 = x[, 1], V2 = x[, 2]), y,
             newx = cbind(V1 = x[1:2, 1], V2 = x[1:2, 2]), ntree = 10)
  expect_identical(f$q, g$q)
})

test_that("grprr prints the rate base", {
  r <- grprr(c(10, 20), n = c(1000, 1000), grp = c("a", "b"), per = 1000)
  expect_match(capture.output(print(r))[1], "^grprr: rates per 1000")
})

test_that("rcours checks its weights, bounds, actions and groups", {
  x <- rbind(c(prior = 4, prog = 0), c(prior = 1, prog = 0))
  w <- c(prior = 0.3, prog = -0.8)
  expect_error(rcours(x, NULL), "`w` must be given")
  expect_error(rcours(x, w, hi = c("a", "b")), "`hi` must be numbers")
  expect_error(rcours(x, w, grp = c("a", NA)),
               "`grp` must have no missing labels")
  a <- rcours(x, w, b = -1, act = c(FALSE, TRUE), hi = c(Inf, 2))
  b <- rcours(x, w, b = -1, act = "prog", hi = c(Inf, 2))
  expect_identical(a$sum, b$sum)
})

test_that("rcttml refuses bounds of 0.5 and repeated columns", {
  set.seed(10)
  d <- data.frame(prior = rpois(40, 2), t = rbinom(40, 1, 0.5))
  d$days <- 30 - 6 * d$t + rnorm(40)
  expect_error(rcttml(d, "days", "t", "prior", gbound = 0.5),
               "`gbound` must be below 0.5")
  expect_error(rcttml(d, "days", "t", "prior", qbound = 0.5),
               "`qbound` must be below 0.5")
  expect_error(rcttml(d, "days", "t", "t"),
               "`y`, `d` and `x` must name different columns")
})

test_that("rdloc prints a fuzzy design", {
  set.seed(5)
  d <- data.frame(r = runif(400, -1, 1))
  d$w <- rbinom(400, 1, ifelse(d$r >= 0, 0.8, 0.2))
  d$y <- 1 + 0.8 * d$r + 0.5 * d$w + rnorm(400, 0, 0.3)
  f <- rdloc(d, "y", "r", trt = "w")
  expect_match(capture.output(print(f))[1], "^rdloc: fuzzy")
})

test_that("roemer refuses an empty y; pwr2s plots one-sided tests", {
  expect_error(roemer(numeric(0), character(0)),
               "`y` must have at least one value")
  s <- 4e-5
  sdd <- s * sqrt(1 / 10 + 1 / 5)
  for (a in c("greater", "less")) {
    p <- pwr2s(sdd, s, 10, 5, alt = a)
    k <- keeps(plot(p))
    expect_false(k$visible)
    expect_true(k$par)
  }
})
