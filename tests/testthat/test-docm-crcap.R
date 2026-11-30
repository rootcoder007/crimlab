# dkfig() bounds computed from the formulas of its help.

test_that("dkfig() bounds are those of its help", {
  v <- c(0.12, 0.08, 0.02)
  r <- c(0.03, 0.03, 0.05)
  expect_warning(dkfig(v = v, r = r, amax = 0.01, bmax = 0.2, thr = 0.15),
                 "the set is empty")
  d <- suppressWarnings(dkfig(v = v, r = r, amax = 0.01, bmax = 0.2,
                              thr = 0.15))
  lo <- pmax(r, (v - 0.01) / 0.99)
  hi <- pmin(1, v / 0.8)
  e <- lo > hi
  lo[e] <- NaN
  hi[e] <- NaN
  expect_equal(d$bnd$lo, lo, tolerance = 1e-12)
  expect_equal(d$bnd$hi, hi, tolerance = 1e-12)
  expect_equal(d$bnd$dlo, lo - r, tolerance = 1e-12)
  expect_equal(d$bnd$ratio, hi / r, tolerance = 1e-12)
  expect_equal(d$bnd$brk, 1 - v / 0.15, tolerance = 1e-12)
  # the third case contradicts the assumptions: no bounds
  expect_true(is.nan(d$bnd$lo[3]))
  expect_true(is.nan(d$bnd$hi[3]))
  expect_true(is.nan(d$bnd$ratio[3]))
  k <- 0.5 * 300 / 900
  m <- dkfig(va = 900, ra = 300, rb = 450, lam = 0.5)$cmp
  expect_equal(unname(unlist(m[c("totlo", "tothi", "dklo", "dkhi",
                                 "width")])),
               c(1350, 900 + 450 / k, 600, 600 + 450 * (1 / k - 1),
                 450 * (1 - k) / k), tolerance = 1e-12)
  h <- dkfig(k = c(1, 1, 2, 1, 3))$hier
  expect_equal(unname(unlist(h[c("offen", "ratio", "lower", "upper")])),
               c(8, 1.6, 5, 15))
})
