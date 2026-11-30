# The formulas of the pkconc() and psydose() help pages.

test_that("pkconc() is the superposed Bateman function of its help", {
  p <- pkconc(c(0, 0.5, 1, 3, 6), c(10, 5), weight = 70, f = 0.8,
              vd = 2, tabs = 0.4, thalf = 3, tdose = c(0, 2), thr = 0.01)
  ka <- log(2) / 0.4
  ke <- log(2) / 3
  V <- 140
  c1 <- function(s, D) {
    ifelse(s >= 0, 0.8 * D * ka / (V * (ka - ke)) *
             (exp(-ke * s) - exp(-ka * s)), 0)
  }
  cc <- function(t) c1(t, 10) + c1(t - 2, 5)
  expect_equal(p$conc$conc, cc(c(0, 0.5, 1, 3, 6)), tolerance = 1e-12)
  expect_equal(p$auc, 0.8 * 15 / (V * ke), tolerance = 1e-12)
  ts <- log(ka / ke) / (ka - ke)
  o <- optimize(cc, c(0, 2), maximum = TRUE, tol = 1e-12)
  o2 <- optimize(cc, c(2, 2 + ts), maximum = TRUE, tol = 1e-12)
  best <- if (o$objective > o2$objective) o else o2
  expect_equal(p$cmax, best$objective, tolerance = 1e-9)
  tb <- uniroot(function(t) cc(t) - 0.01, c(2 + ts, 200),
                tol = 1e-12)$root
  expect_equal(p$tbelow, tb, tolerance = 1e-8)
})

test_that("psydose() conversions are those of its help", {
  r <- psydose(weight = 150, dose = 25, mush = 2, unit = "lb")
  w <- 150 * 0.45359237
  expect_equal(r$conv$perkg, 25 / w, tolerance = testthat_tolerance())
  b <- r$tab$basis
  f <- c(fixed = 1, "per kg" = w, "per 70 kg" = w / 70)[b]
  expect_equal(r$tab$atwt, r$tab$dose * unname(f),
      tolerance = testthat_tolerance())
  expect_equal(c(r$mush$lo, r$mush$hi), c(2, 40),
      tolerance = testthat_tolerance())
})
