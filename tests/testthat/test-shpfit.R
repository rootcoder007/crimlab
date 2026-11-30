# shpfit(): Van Deun and Groenen (2005), Operations Research 53(6).

zdr <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
             c(2, -1, 10, -10, 9, -5, 7, -7, 1))

.lv <- function(z, x, p, w = c(1, 1), rt = diag(2)) {
  V <- sweep(z %*% rt, 2, w, "*")
  U <- abs(sweep(-V, 2, x, "+"))
  d <- if (is.infinite(p)) apply(U, 1, max) else rowSums(U^p)^(1 / p)
  sum(d^2) - sum(d)^2 / nrow(z)
}

test_that("shpfit reproduces Table 2 of Van Deun and Groenen (2005)", {
  f <- shpfit(zdr)
  expect_equal(f$var, 0.19883320109211, tolerance = 1e-12)
  # independent: BFGS on eq. 4 in plain R
  o <- stats::optim(c(0, 0), function(x) .lv(zdr, x, 2), method = "BFGS",
                    control = list(reltol = 1e-16))
  expect_equal(f$center, o$par, tolerance = 1e-5)
  # the gradient of eq. 4 vanishes at the centre found (central differences)
  gr <- vapply(1:2, function(s) {
    h <- replace(c(0, 0), s, 1e-6)
    (.lv(zdr, f$center + h, 2) - .lv(zdr, f$center - h, 2)) / 2e-6
  }, FUN.VALUE = 0)
  expect_lt(max(abs(gr)), 1e-6)
  expect_equal(f$loss, .lv(zdr, f$center, 2), tolerance = 1e-10)
  expect_equal(f$radius, mean(sqrt(colSums((t(zdr) - f$center)^2))),
               tolerance = 1e-10)
  expect_true(f$conv)
})

test_that("shpfit recovers exact circles, diamonds and squares", {
  a <- seq(0, 2 * pi, length.out = 13)[-13]
  for (p in c(1, 1.5, 2, 3, Inf)) {
    u <- cbind(cos(a), sin(a))
    nr <- if (is.infinite(p)) apply(abs(u), 1, max) else
      rowSums(abs(u)^p)^(1 / p)
    z <- sweep(2 * u / nr, 2, c(3, -1), "+")
    # p = 1: points on the diamond's corners have |u_is| = 0 on one axis,
    # the repair makes a_is large and the steps short (about 40000 here)
    f <- shpfit(z, p = p, init = c(2.5, -0.5), maxit = 1e5)
    expect_true(f$conv)
    expect_equal(f$center, c(3, -1), tolerance = 1e-5)
    expect_equal(f$radius, 2, tolerance = 1e-5)
    expect_lt(f$loss, 1e-8)
  }
})

test_that("shpfit with weights recovers an ellipse and a rotated rectangle", {
  a <- seq(0, 2 * pi, length.out = 13)[-13]
  # an ellipse with weights 1.35 and 0.41 (their Figure 8 shape)
  w <- c(1.35, 0.41)
  z <- sweep(cbind(cos(a), sin(a)), 2, w, "/")
  f <- shpfit(z, weight = TRUE, init = c(0.1, 0.1), maxit = 20000)
  expect_lt(f$svar, 1e-8)
  expect_equal(f$w / sqrt(sum(f$w^2) / 2), w / sqrt(sum(w^2) / 2),
               tolerance = 1e-4)
  expect_equal(sum(f$w^2), 2, tolerance = 1e-12)
  # T orthonormal
  g <- shpfit(zdr, p = Inf, rotate = TRUE)
  expect_equal(crossprod(g$T), diag(2), tolerance = 1e-10)
  expect_equal(g$loss, .lv(zdr, g$x, Inf, g$w, g$T), tolerance = 1e-8)
})

test_that("shpfit does not increase the criterion from its start", {
  for (p in c(1, 2, 4, Inf)) {
    f <- shpfit(zdr, p = p, init = c(5, 5))
    expect_lte(f$loss, .lv(zdr, c(5, 5), p) + 1e-12)
  }
})

test_that("shpfit refuses bad input", {
  expect_error(shpfit(zdr[1:2, ]), "three")
  expect_error(shpfit(zdr, p = 0.5), "p")
  expect_error(shpfit(cbind(zdr, 1), weight = TRUE), "two columns")
  expect_error(shpfit(zdr, init = 1), "init")
})
