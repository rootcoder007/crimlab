# grvty(): closed forms of the single constraints, the double constraint
# against stats::loglin() (iterative proportional fitting) and a Furness
# loop in plain R, refusals.

gv_dat <- function() {
  xy <- cbind(c(0, 1, 2, 0, 3), c(0, 0, 1, 2, 2))
  list(o = c(40, 10, 25, 5, 20), d = c(20, 30, 20, 10, 40),
       cst = unname(as.matrix(dist(xy))) + 0.5)
}

test_that("grvty: origin and destination constraints in closed form", {
  g <- gv_dat()
  f <- exp(-0.7 * g$cst)
  r <- grvty(g$o, g$d, g$cst, par = 0.7, cons = "origin", tau = 0.8)
  ex <- g$o * t(t(f) * g$d^0.8) / rowSums(t(t(f) * g$d^0.8))
  expect_equal(r$trips, ex, tolerance = 1e-12)
  expect_equal(r$orig, g$o, tolerance = 1e-12)
  r2 <- grvty(g$o, g$d, g$cst, par = 1.5, fun = "power", cons = "dest",
              lam = 1.2)
  f2 <- g$cst^-1.5
  e2 <- t(g$d * t(f2 * g$o^1.2) / colSums(f2 * g$o^1.2))
  expect_equal(r2$trips, e2, tolerance = 1e-12)
  expect_equal(r2$dest, g$d, tolerance = 1e-12)
  expect_equal(r2$mcost, sum(e2 * g$cst) / sum(e2), tolerance = 1e-12)
})

test_that("grvty: doubly constrained equals IPF and a Furness loop", {
  g <- gv_dat()
  f <- exp(-0.5 * g$cst)
  r <- grvty(g$o, g$d, g$cst, par = 0.5, tol = 1e-13)
  expect_true(r$conv)
  ds <- g$d * sum(g$o) / sum(g$d)
  expect_equal(r$scale, sum(g$o) / sum(g$d), tolerance = testthat_tolerance())
  expect_equal(r$orig, g$o, tolerance = 1e-10)
  expect_equal(r$dest, ds, tolerance = 1e-10)
  ip <- loglin(outer(g$o, ds) / sum(g$o), list(1, 2), start = f,
               fit = TRUE, eps = 1e-14, iter = 5000, print = FALSE)$fit
  expect_equal(r$trips, ip, tolerance = 1e-8, ignore_attr = TRUE)
  b <- rep(1, 5)
  for (k in 1:2000) {
    a <- 1 / colSums(t(f) * b * ds)
    b <- 1 / colSums(f * a * g$o)
  }
  tt <- outer(a * g$o, b * ds) * f
  expect_equal(r$trips, tt, tolerance = 1e-9)
  ri <- grvty(g$o, g$d, imp = f, tol = 1e-13)
  expect_equal(ri$trips, r$trips, tolerance = 1e-12)
  expect_true(is.na(ri$mcost))
})

test_that("grvty: exponents have no effect when doubly constrained", {
  g <- gv_dat()
  a <- grvty(g$o, g$d, g$cst, par = 0.5)
  b <- grvty(g$o, g$d, g$cst, par = 0.5, lam = 2, tau = 0.3)
  expect_equal(a$trips, b$trips, tolerance = 1e-12)
})

test_that("grvty: zero rows, no convergence, refusals", {
  g <- gv_dat()
  o <- g$o
  o[2] <- 0
  r <- grvty(o, g$d, g$cst, par = 0.5)
  expect_equal(sum(r$trips[2, ]), 0, tolerance = testthat_tolerance())
  expect_warning(w <- grvty(g$o, g$d, g$cst, par = 0.5, maxit = 1,
                            tol = 1e-15), "did not converge")
  expect_false(w$conv)
  expect_equal(w$iter, 1, tolerance = testthat_tolerance())
  f <- diag(5)
  expect_error(grvty(g$o, c(0, 30, 20, 10, 40), imp = f), "origin 1")
  expect_error(grvty(-g$o, g$d, g$cst, par = 1), "from 0")
  expect_error(grvty(g$o, g$d, g$cst[, -1], par = 1), "5 by 5")
  expect_error(grvty(g$o, g$d), "give `cost` or `imp`")
  expect_error(grvty(g$o, g$d, g$cst), "decay parameter")
  expect_error(grvty(g$o, g$d, g$cst - 0.5, par = 1, fun = "power"),
               "positive")
  expect_error(grvty(g$o, g$d, g$cst, par = 1, cons = "row"), "one of")
  expect_error(grvty(rep(0, 5), g$d, g$cst, par = 1), "positive total")
})

test_that("grvty: plot draws the matrix", {
  g <- gv_dat()
  r <- grvty(g$o, g$d, g$cst, par = 0.5)
  pdf(NULL)
  on.exit(dev.off())
  expect_no_error(plot(r))
})
