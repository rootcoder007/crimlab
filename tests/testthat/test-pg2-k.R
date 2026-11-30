# The formulas of the help pages of R/kdsurf.R, R/kmr.R and R/knxnr.R,
# computed from their definitions in plain R and compared with the
# functions.

test_that("kdsurf() at points is the kernel sum without the point", {
  set.seed(1)
  x <- runif(30)
  y <- runif(30)
  k <- kdsurf(x, y, h = c(0.1, 0.2), at = "points")
  lam <- vapply(1:30, function(i) {
    j <- -i
    sum(stats::dnorm(x[i] - x[j], 0, 0.1) * stats::dnorm(y[i] - y[j], 0, 0.2))
  }, 0)
  expect_equal(k$z, lam, tolerance = 1e-12)
})

test_that("kmrec() Kaplan-Meier, Greenwood and Nelson-Aalen", {
  tt <- c(2, 3, 3, 5, 7, 8, 8, 10)
  ev <- c(1, 1, 0, 1, 0, 1, 1, 0)
  k <- kmrec(tt, ev)$km
  ut <- sort(unique(tt))
  n <- vapply(ut, function(s) sum(tt >= s), 0)
  d <- vapply(ut, function(s) sum(tt == s & ev == 1), 0)
  s <- cumprod(1 - d / n)
  se <- s * sqrt(cumsum(d / (n * (n - d))))
  expect_equal(k$surv, s, tolerance = 1e-14)
  expect_equal(k$se, se, tolerance = 1e-12)
  expect_equal(k$cumhaz, cumsum(d / n), tolerance = 1e-14)
})

test_that("knxnr() counts and expectations of the Knox table", {
  set.seed(2)
  x <- runif(25)
  y <- runif(25)
  t <- runif(25, 0, 30)
  r <- knxnr(x, y, t, ds = c(0.2, 0.5), dt = c(5, 15), nsim = 9, seed = 1)
  dd <- as.matrix(stats::dist(cbind(x, y)))
  tg <- abs(outer(t, t, "-"))
  up <- upper.tri(dd)
  db <- cut(dd[up], c(0, 0.2, 0.5), include.lowest = TRUE)
  tb <- cut(tg[up], c(0, 5, 15), include.lowest = TRUE)
  o <- table(db, tb)
  p <- 25 * 24 / 2
  sk <- table(cut(dd[up], c(0, 0.2, 0.5), include.lowest = TRUE))
  tl <- table(cut(tg[up], c(0, 5, 15), include.lowest = TRUE))
  e <- outer(as.vector(sk), as.vector(tl)) / p
  expect_equal(r$tab$obs, as.vector(o), tolerance = testthat_tolerance())
  expect_equal(r$tab$exp, as.vector(e), tolerance = 1e-12)
})
