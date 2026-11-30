# The formulas of the help pages of R/krg.R, computed from their
# definitions in plain R and compared with the functions.

test_that("vgemp() is half the mean squared difference per bin", {
  set.seed(1)
  p <- cbind(runif(40), runif(40))
  v <- rnorm(40)
  e <- vgemp(p, v = v, nbins = 5, cutoff = 0.5)
  d <- as.matrix(stats::dist(p))
  up <- upper.tri(d)
  b <- cut(d[up], seq(0, 0.5, length.out = 6), include.lowest = TRUE)
  sq <- outer(v, v, "-")[up]^2
  g <- tapply(sq, b, function(z) mean(z) / 2)
  expect_equal(e$gamma, as.vector(g[!is.na(g)]), tolerance = 1e-12)
})

test_that("okrge() solves the ordinary kriging system", {
  set.seed(2)
  p <- cbind(runif(12), runif(12))
  v <- rnorm(12)
  at <- rbind(c(0.5, 0.5))
  vg <- list(model = "exponential", nugget = 0.1, psill = 1, range = 0.3)
  k <- okrge(p, v = v, at = at, vgm = vg)
  gam <- function(h) ifelse(h > 0, 0.1 + 1 * (1 - exp(-h / 0.3)), 0)
  d <- as.matrix(stats::dist(p))
  a <- rbind(cbind(gam(d), 1), c(rep(1, 12), 0))
  d0 <- sqrt((p[, 1] - 0.5)^2 + (p[, 2] - 0.5)^2)
  s <- solve(a, c(gam(d0), 1))
  expect_equal(k$pred, sum(s[1:12] * v), tolerance = 1e-10)
  expect_equal(k$var, unname(sum(s[1:12] * gam(d0)) + s[13]),
               tolerance = 1e-10)
})

test_that("trsurf() is lm on the monomials", {
  set.seed(3)
  x <- runif(30)
  y <- runif(30)
  v <- 1 + x - y + x * y + rnorm(30, 0, 0.1)
  t <- trsurf(cbind(x, y), v = v, order = 2)
  f <- stats::lm(v ~ x + y + I(x^2) + I(y^2) + I(x * y))
  expect_equal(unname(t$coef), unname(stats::coef(f)), tolerance = 1e-10)
  expect_equal(unname(t$se), unname(sqrt(diag(stats::vcov(f)))),
               tolerance = 1e-10)
})

test_that("lfspec() inverse Web Mercator", {
  r <- 6378137
  pt <- data.frame(x = c(0, 1e6), y = c(0, 2e6))
  o <- spobj(pt, coords = c("x", "y"), crs = 3857)
  l <- lfspec(o)
  lat <- 180 / pi * (2 * atan(exp(pt$y / r)) - pi / 2)
  expect_equal(unname(l$points[, "lat"]), lat, tolerance = 1e-12)
  expect_equal(unname(l$points[, "lon"]), 180 / pi * pt$x / r,
               tolerance = 1e-12)
})
