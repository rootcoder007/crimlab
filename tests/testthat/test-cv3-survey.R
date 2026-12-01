s <- data.frame(
  st = rep(1:2, each = 6), psu = rep(1:6, each = 2),
  w = c(2, 3, 2, 4, 3, 3, 5, 4, 6, 5, 4, 6), x = rep(1:6, 2),
  y = c(0, 0, 1, 0, 1, 1, 0, 1, 0, 1, 1, 0),
  z = c(2.1, 2.9, 4.2, 4.8, 6.1, 7.2, 1.8, 3.5, 3.9, 5.5, 6.0, 6.6)
)
y8 <- c(1, 0, 1, 1, 0, 1, 0, 0)
w8 <- c(10, 12, 8, 15, 11, 9, 14, 13)
R8 <- cbind(c(12, 0, 9, 20, 13, 0, 15, 14), c(0, 14, 10, 16, 0, 11, 17, 15),
            c(11, 13, 0, 0, 12, 10, 16, 0), c(13, 12, 9, 17, 12, 10, 0, 16))

test_that("svyglr checks `w`, `expo` and `fpc` lengths", {
  expect_error(svyglr(s$z, s["x"], w = 1:3),
               "`w` must have one weight per value of `y`")
  expect_error(svyglr(s$y, s["x"], fam = "poisson", expo = 1:3),
               "`expo` must be numeric, one value per value of `y`")
  expect_error(svyglr(s$z, s["x"], s$w, s$st, s$psu, fpc = 1:3),
               "`fpc` must have one value per value of `y`")
})

test_that("svyglr prints a fit that did not converge", {
  expect_warning(r <- svyglr(s$y, s["x"], s$w, s$st, s$psu,
                             fam = "binomial", maxit = 1),
                 "did not converge in 1 iterations")
  expect_false(r$conv)
  expect_output(v <- print(r), "; not converged")
  expect_identical(v, r)
})

test_that("svyglr halves a Newton step that overshoots", {
  # the fit is exact: log(1e6) at x = 0, log(1) at x = 1
  r <- svyglr(c(1e6, 1, 1, 1, 1), data.frame(x = c(0, 1, 1, 1, 1)),
              fam = "poisson")
  expect_true(r$conv)
  expect_equal(r$coef$est, c(log(1e6), -log(1e6)), tolerance = 1e-8)
})

test_that("svyglr has no degrees of freedom with one unit per stratum", {
  r <- svyglr(s$z, s["x"], s$w, s$st, rep(1:2, each = 6),
              lonely = "certainty")
  expect_true(is.na(r$df))
})

test_that("svyrat refuses bad levels, data and two-phase sizes", {
  expect_error(svyrat(1:3, 1:3, 6, level = 0),
               "`level` must be between 0 and 1")
  expect_error(svyrat("a", 1:3, 6), "`y` must be numbers")
  expect_error(svyrat(1:3, 1:3, 6, strata = 1:2),
               "`strata` must have one value per `y`, 3")
  expect_error(svyrat(1, 1, 6), "`y` must have at least two values")
  expect_error(svyrat(c(1, Inf), 1:2, 6), "`y` and `x` must be finite")
  expect_error(svyrat(1:3, 1:3, 6, fpc = c(9, 9, Inf)),
               "`fpc` must be finite")
  expect_error(svyrat(1:3, 1:3, x1 = 1:5, N = 4),
               "`N` must be at least 5, the first phase")
  expect_error(svyrat(1:3, c(-1, 0, 1), x1 = 1:5, N = 9),
               "`x` sums to 0: no ratio")
})

test_that("svyrat drops missing rows of the design with narm", {
  y <- c(1, 2, NA, 4, 5, 6)
  x <- c(1, 2, 3, 4, 5, 7)
  r <- svyrat(y, x, 30, strata = rep(1:2, each = 3), psu = 1:6,
              fpc = rep(10, 6), narm = TRUE)
  k <- !is.na(y)
  b <- sum(y[k]) / sum(x[k])
  expect_identical(r$est$est[1L], b)
  expect_identical(r$n, 5L)
})

test_that("svyrat adjusts a lonely unit and prints both phases", {
  r <- svyrat(c(2, 4, 5), c(1, 2, 3), 12, strata = c(1, 1, 2),
              lonely = "adjust")
  c0 <- svyrat(c(2, 4, 5), c(1, 2, 3), 12, strata = c(1, 1, 2),
               lonely = "certainty")
  expect_gt(r$est$se[2L], c0$est$se[2L])
  expect_output(v <- print(r), "ratio estimator, 3 respondents")
  expect_identical(v, r)
  t2 <- svyrat(c(2, 4, 5), c(1, 2, 3), x1 = 1:6, N = 20)
  expect_output(print(t2), "two-phase")
  g <- svyrat(c(2, 4, 5), c(1, 2, 3), 12, type = "reg")
  expect_output(print(g), "regression estimator")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_s3_class(plot(r), "data.frame")
})

test_that("format of a scaling result describes scalars and long vectors", {
  x <- structure(list(a = 1.234567, b = "txt", c = 1:10, d = letters),
                 class = "svfit")
  f <- format(x)
  expect_identical(f[1L], "svfit:")
  expect_match(f[2L], "1.2346$")
  expect_match(f[3L], "txt$")
  expect_match(f[4L], "10 values$")
  expect_match(f[5L], "26 strings$")
})

test_that("wrdfsh takes a data frame as its matrix", {
  m <- cbind(a = c(3, 0, 1, 2), b = c(0, 2, 2, 1), c = c(1, 1, 0, 4))
  expect_identical(unclass(wrdfsh(as.data.frame(m))), unclass(wrdfsh(m)))
})

test_that("svyrep checks labels and `den`, prints drops and contrasts", {
  expect_error(svyglr(s$z, s["x"], s$w, c(NA, s$st[-1L]), s$psu),
               "`strata` must be labels, one per value of `y`, with no")
  expect_error(svyrep(y8, w8, R8, stat = "ratio", den = 1:3),
               "`den` must be numeric, one value per value of `y`")
  yy <- c(NA, y8[-1L])
  r <- svyrep(yy, w8, R8, by = rep(c("a", "b"), each = 4), ref = "a",
              narm = TRUE)
  expect_output(v <- print(r), "1 rows dropped as missing")
  expect_identical(v, r)
  expect_false(is.null(r$cmp))
})

test_that("svyrep takes integer and data-frame replicate weights", {
  a <- svyrep(y8, w8, R8)
  R8i <- R8
  storage.mode(R8i) <- "integer"
  expect_identical(svyrep(y8, w8, R8i)$est, a$est)
  expect_identical(svyrep(y8, w8, as.data.frame(R8))$est, a$est)
})

test_that("svyrep quantiles and variances without enough replicates", {
  # replicate 1 gives rows 2 and 6, all of group b, no weight
  b <- c("a", "b", "a", "a", "a", "b", "a", "a")
  r <- svyrep(1:8, w8, R8[, 1:2], stat = "quantile", by = b)
  expect_false(is.na(r$est$est[2L]))
  expect_true(is.na(r$est$se[2L]))
})

test_that("svystd checks `w`, groups and prints rescaled shares", {
  a <- rep(c("y", "o"), 4)
  expect_error(svystd(1:8, 1:3, a),
               "`w` must have one weight per value of `y`")
  expect_error(svystd(1:8, rep(0, 8), a), "`w` must have a positive total")
  g <- rep(c("m", "f"), each = 4)
  a2 <- c("y", "o", "y", "o", "y", "y", "y", "y")
  r <- svystd(1:8, rep(1, 8), a2, g, empty = "renorm", df = 3)
  expect_identical(r$renorm, "f")
  expect_output(v <- print(r), "shares rescaled over the cells present: f")
  expect_identical(v, r)
  expect_error(svystd(1:8, rep(1, 8), a, g, den = c(rep(0, 4), 1:4),
                      empty = "renorm"),
               "group m has no cell with a denominator")
})
