# The rules stated on the plot pages of plotx.R.

test_that("plotfnl() flags areas by the Poisson limits of its help", {
  pdf(NULL)
  on.exit(dev.off())
  o <- c(4, 20, 50, 2)
  e <- c(5, 22, 40, 20)
  r <- plotfnl(o, e)
  lo <- qpois(0.001, e) / e
  hi <- qpois(0.999, e) / e
  expect_equal(r$outside, o / e < lo | o / e > hi,
      tolerance = testthat_tolerance())
  l <- plotlrnz(c(3, 1, 2, 0))
  expect_equal(l$share, c(0, cumsum(sort(c(3, 1, 2, 0)))) / 6,
      tolerance = testthat_tolerance())
  expect_equal(l$pop, (0:4) / 4, tolerance = testthat_tolerance())
})

test_that("plotcal() weeks, shades and plotbump() ranks follow the help", {
  pdf(NULL)
  on.exit(dev.off())
  dt <- as.Date("2025-01-01") + 0:13
  r <- plotcal(dt, seq_along(dt))
  u1 <- as.integer(format(as.Date("2025-01-01"), "%u"))
  expect_equal(r$week, (0:13 + u1 - 1) %/% 7, tolerance = testthat_tolerance())
  b <- plotbump(c(3, 3, 1, 2, 5, 4), c(1, 1, 1, 2, 2, 2),
                c("a", "b", "c", "a", "b", "c"))
  ex <- c(a1 = 1, b1 = 1, c1 = 3, a2 = 3, b2 = 1, c2 = 2)
  expect_equal(b$rank, unname(ex[paste0(b$grp, b$prd)]),
      tolerance = testthat_tolerance())
  h <- plothrz(c(1, 2, 9, 4, 4, 4), c(1, 2, 3, 1, 2, 3),
               rep(c("a", "b"), each = 3), bands = 3)
  dv <- c(1, 2, 9) - 2
  expect_equal(h$band, c(ceiling(abs(dv) / (7 / 3)), 0, 0, 0),
      tolerance = testthat_tolerance())
})
