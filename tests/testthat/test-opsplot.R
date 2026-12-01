# Tests of R/opsplot.R: the plot methods of the operations results.

drawn <- function(expr) {
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  on.exit({
    grDevices::dev.off()
    unlink(f)
  })
  force(expr)
}

test_that("every plot method draws from its result", {
  q <- erlq(c(20, 40, 80), mu = 15, c = c(3, 5, 8))
  expect_output(print(q))
  d <- drawn(plot(q))
  expect_identical(unique(d$series), c("load 1.33", "load 2.67", "load 5.33"))
  s <- erlstf(c(10, 30, 20, 5), mu = 2, tgt = 0.3, by = "pw", tv = TRUE,
              nstep = 8)
  d <- drawn(plot(s))
  expect_equal(nrow(d$delay), 32L, tolerance = testthat_tolerance())
  r <- erlcmp(c(10, 30, 20, 5), mu = 2, tgt = 0.3, rules = c("none", "mean"),
              nstep = 8)
  d <- drawn(plot(r))
  expect_equal(d$max$value, r$tab$pdmax, tolerance = testthat_tolerance())
  d <- drawn(plot(rotcov(runs = c(5, 2), len = 8, start = 8)))
  expect_equal(nrow(d), 168L, tolerance = testthat_tolerance())
  d <- drawn(plot(shmin(c(3, 2, 2, 4, 6, 8, 8, 7), len = 4)))
  expect_equal(nrow(d), 16L, tolerance = testthat_tolerance())
  t0 <- as.numeric(as.POSIXct("2026-01-05", tz = "UTC"))
  d <- drawn(plot(howprf(t0 + c(60, 3600, 90000))))
  expect_equal(nrow(d), 168L, tolerance = testthat_tolerance())
  set.seed(3)
  y <- 30 + 5 * sin(2 * pi * (1:40) / 4) + rnorm(40)
  h <- hwfc(y, 4, h = 4, alpha = 0.3, beta = 0.1, gamma = 0.2)
  d <- drawn(plot(h))
  expect_equal(d$lo[d$series == "forecast"], h$fc$lo,
      tolerance = testthat_tolerance())
  d <- drawn(plot(fcroll(y, 4, h = 2, mthd = c("naive", "snaive"))))
  expect_equal(nrow(d), 4L, tolerance = testthat_tolerance())
  g <- trfgr(c(100, 110, 121, 50, 55), c(1, 2, 3, 1, 2), grp = c(1, 1, 1, 2, 2))
  expect_output(print(g))
  d <- drawn(plot(g))
  expect_equal(d$y[d$series == "1 trend"], c(100, 110, 121), tolerance = 1e-12)
  k <- crtrt(c(34, 12, 5, 20), c(24.1, 10.9, 8.5, 21.3))
  d <- drawn(plot(k))
  expect_identical(d$sites$flag, k$flag)
  e <- ebsafe(c(9, 11, 4, 3), c(5, 5, 5.5, 5.5), 0.3, site = c(1, 1, 1, 1),
              year = 1:4, after = c(FALSE, FALSE, TRUE, TRUE))
  expect_output(print(e))
  d <- drawn(plot(e))
  expect_equal(d$y, c(e$tab$lam, e$tab$xa), tolerance = testthat_tolerance())
  expect_error(plot(structure(list(), class = "hwfc")), "complete hwfc")
})

test_that("cell numbers are left out when they do not fit their cells", {
  grDevices::pdf(NULL, width = 6.5, height = 4)
  on.exit(grDevices::dev.off(), add = TRUE)
  # a week by hour: 168 cells about 0.2 inches wide, too narrow for "1.50"
  m <- matrix(seq(0.5, 2.5, length.out = 168), 7, 24)
  .pmat(m, "week")
  lb <- format(t(m), digits = 2)
  expect_identical(.pmcex(lb, NA), 0)
  expect_gt(.pmcex(lb, TRUE), 0)
  # a 2 by 2 table keeps its numbers, at most at the former size
  s <- matrix(c(1.5, 2.25, 3, 4), 2)
  .pmat(s, "small")
  ls <- format(t(s), digits = 2)
  expect_equal(.pmcex(ls, NA), 0.8, tolerance = testthat_tolerance())
  expect_identical(.pmcex(ls, FALSE), 0)
  # the plot method draws either way and returns the data drawn
  t0 <- as.numeric(as.POSIXct("2026-01-05", tz = "UTC"))
  expect_identical(nrow(plot(howprf(t0 + c(60, 3600, 90000)), cells = TRUE)),
                   168L)
  expect_identical(nrow(plot(howprf(t0 + c(60, 3600, 90000)))), 168L)
})
