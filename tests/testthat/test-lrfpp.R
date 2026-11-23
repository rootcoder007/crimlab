# lrfpp(): the ratio from its definition, P(R | Hp) / P(R | Hd), by hand.

test_that("lrfpp is (1 - fn) / (m (1 - fn) + f (1 - m))", {
  r <- lrfpp(m = 1e-9, f = 1e-3)
  # Thompson, Taroni and Aitken (2003): 1 / (m + f (1 - m))
  expect_equal(r[["lr"]], 1 / (1e-9 + 1e-3 * (1 - 1e-9)), tolerance = 1e-14)
  r <- lrfpp(m = 0.01, f = 0.02, fn = 0.1)
  pr <- 0.9 # the chance of the report under Hp
  pd <- 0.01 * 0.9 + 0.99 * 0.02 # and under Hd
  expect_equal(r[["lr"]], pr / pd, tolerance = 1e-14)
  expect_equal(r[["log10lr"]], log10(pr / pd), tolerance = 1e-14)
})

test_that("lrfpp is 1 / m without error and capped by 1 / f", {
  expect_equal(lrfpp(1e-6, 0)[["lr"]], 1e6, tolerance = 1e-12)
  r <- lrfpp(m = 10^-(3:12), f = 1e-4)
  expect_true(all(r[["lr"]] < 1 / (1e-4 * (1 - r[["m"]]))))
  expect_true(all(diff(r[["lr"]]) > 0))
  expect_equal(r[["lr"]][10], 1e4, tolerance = 1e-6)
})

test_that("lrfpp recycles and decreases in f", {
  r <- lrfpp(1e-9, c(0, 1e-4, 1e-3), fn = 0.05)
  expect_identical(nrow(r), 3L)
  expect_true(all(diff(r[["lr"]]) < 0))
  expect_identical(r[["fn"]], rep(0.05, 3))
})

test_that("lrfpp refuses bad input", {
  e <- function(expr, m) expect_error(expr, m, fixed = TRUE)
  e(lrfpp(0, 0.1), "lrfpp: `m` must be above 0.")
  e(lrfpp(1.5, 0.1), "lrfpp: `m` must be between 0 and 1.")
  e(lrfpp(0.1, 1), "lrfpp: `f` must be below 1.")
  e(lrfpp(0.1, 0.1, 1), "lrfpp: `fn` must be below 1.")
  e(lrfpp(c(0.1, 0.2), c(0.1, 0.2, 0.3)), "must have one length")
  e(lrfpp(NA, 0.1), "lrfpp: `m` must be finite")
})
