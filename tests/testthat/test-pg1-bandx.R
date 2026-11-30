# The formulas of the bandx, pbbnd and yoypx pages, from their
# definitions.

test_that("bandx: the ends, the values by rule, the expansion", {
  b <- c("1-5", "6-15", "16-30", "Over 60")
  r <- bandx(b, cnts = c(2, 3, 1, 2), fac = 2)
  lo <- c(1, 6, 16, 61)
  hi <- c(5, 15, 30, 122)
  expect_equal(r$bands$lo, lo, tolerance = testthat_tolerance())
  expect_equal(r$bands$hi, hi, tolerance = testthat_tolerance())
  expect_equal(r$bands$value, (lo + hi) / 2, tolerance = testthat_tolerance())
  expect_equal(r$vals, rep((lo + hi) / 2, c(2, 3, 1, 2)),
      tolerance = testthat_tolerance())
  g <- bandx(b, rule = "geometric", cap = 100)
  expect_equal(g$bands$value, sqrt(c(1, 6, 16, 61) * c(5, 15, 30, 100)),
      tolerance = testthat_tolerance())
  s <- bandx(b, cnts = c(2, 3, 1, 2), caps = c(80, 120), stat = mean)
  tc <- vapply(c(80, 120), function(c) {
    mean(rep((lo + c(5, 15, 30, c)) / 2, c(2, 3, 1, 2)))
  }, 0)
  expect_equal(s$sens$value, tc, tolerance = testthat_tolerance())
  expect_equal(s$span, diff(range(tc)), tolerance = testthat_tolerance())
  expect_equal(s$relspan, diff(range(tc)) / median(abs(tc)),
      tolerance = testthat_tolerance())
})

test_that("pbbnd: rounding, suppression and the change's bounds", {
  r <- pbbnd(c(120, 15), rnd = 5, prev = c(100, 20), pop = 5e4)
  expect_equal(r$bnd$lower, c(117.5, 12.5))
  expect_equal(r$bnd$upper, c(122.5, 17.5))
  expect_equal(r$chg$chglo, c(117.5 - 102.5, 12.5 - 22.5),
      tolerance = testthat_tolerance())
  expect_equal(r$chg$chgup, c(122.5 - 97.5, 17.5 - 17.5),
      tolerance = testthat_tolerance())
  expect_equal(r$chg$pctlo, 100 * (c(117.5, 12.5) / c(102.5, 22.5) - 1),
      tolerance = testthat_tolerance())
  expect_equal(r$chg$ratelo, 1000 * c(117.5, 12.5) / 5e4,
      tolerance = testthat_tolerance())
  q <- pbbnd(c(12, 3), rnd = 5, kind = "random")
  expect_equal(q$bnd$lower, c(8, 0), tolerance = testthat_tolerance())
  expect_equal(q$bnd$upper, c(16, 7), tolerance = testthat_tolerance())
  s <- pbbnd("<5")
  expect_equal(c(s$bnd$lower, s$bnd$upper), c(0, 4),
      tolerance = testthat_tolerance())
})

test_that("yoypx: change, Clopper-Pearson limits and the binomial p", {
  r <- yoypx(c(40, 60), prd = c(2023, 2024))
  x1 <- 60
  x0 <- 40
  a <- 0.05
  pl <- qbeta(a / 2, x1, x0 + 1)
  pu <- qbeta(1 - a / 2, x1 + 1, x0)
  z <- r[r$prd == 2024, ]
  expect_equal(z$change, 20, tolerance = testthat_tolerance())
  expect_equal(z$pctchg, 50, tolerance = testthat_tolerance())
  expect_equal(z$pctlo, 100 * (pl / (1 - pl) - 1), tolerance = 1e-10)
  expect_equal(z$pctup, 100 * (pu / (1 - pu) - 1), tolerance = 1e-10)
  expect_equal(z$p, binom.test(x1, x1 + x0)$p.value, tolerance = 1e-12)
})
