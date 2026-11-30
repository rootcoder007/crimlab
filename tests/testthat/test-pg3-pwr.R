# The formulas of the pwranv() and pwrsim() help pages.

test_that("pwranv() power and the smallest n follow the noncentral F", {
  r <- pwranv(3, n = c(20, 41), f = 0.25)
  d2 <- 3 * (c(20, 41) - 1)
  fc <- qf(0.95, 2, d2)
  expect_equal(r$fcrit, fc, tolerance = 1e-10)
  expect_equal(r$power, pf(fc, 2, d2, 3 * c(20, 41) * 0.0625,
                           lower.tail = FALSE), tolerance = 1e-9)
  s <- pwranv(4, f = 0.25, power = 0.8)
  pw <- function(n) {
    pf(qf(0.95, 3, 4 * (n - 1)), 3, 4 * (n - 1), 4 * n * 0.0625,
       lower.tail = FALSE)
  }
  expect_true(pw(s$n) >= 0.8)
  expect_true(pw(s$n - 1) < 0.8)
  expect_true(is.na(pwranv(4, f = 0, power = 0.8)$n))
})

test_that("pwrsim() se and Wilson interval are those of its help", {
  r <- pwrsim(n = 20, eff = 0.5, nsim = 200, seed = 4)$tab
  pi <- r$rej / 200
  z <- qnorm(0.975)
  expect_equal(r$power, pi, tolerance = testthat_tolerance())
  expect_equal(r$se, sqrt(pi * (1 - pi) / 200),
      tolerance = testthat_tolerance())
  mid <- (pi + z^2 / 400) / (1 + z^2 / 200)
  hw <- z * sqrt(pi * (1 - pi) / 200 + z^2 / (4 * 200^2)) / (1 + z^2 / 200)
  expect_equal(c(r$lo, r$hi), c(mid - hw, mid + hw), tolerance = 1e-12)
  # a design's power does not depend on the other designs asked for
  r2 <- pwrsim(n = c(20, 30), eff = 0.5, nsim = 200, seed = 4)$tab
  expect_equal(r2$rej[1], r$rej, tolerance = testthat_tolerance())
})
