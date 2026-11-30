# lrdec(): the expected utilities of section 5.3.2.1 and the minimum ratios
# of Table 5.4 of the handbook.

test_that("lrdec reproduces the expected utilities 0.9989, 0.999, 0.990011", {
  # P(theta1 | E) = 0.9989 from prior 0.5 and LR 0.9989 / 0.0011
  r <- lrdec(0.9989 / 0.0011, 0.5)
  t <- r[["tab"]]
  expect_equal(t[["post"]], 0.9989, tolerance = 1e-12)
  expect_equal(c(t[["eu1"]], t[["eu2"]], t[["eu3"]]),
               c(0.9989, 0.999, 0.990011), tolerance = 1e-12)
  expect_identical(t[["dec"]], "inc")
  expect_equal(r[["cut"]][["lo"]], 0.1)
  expect_equal(r[["cut"]][["hi"]], 0.999)
})

test_that("lrdec moves through the three decisions at 0.25 and 0.95", {
  # alpha 0.05, alpha* 0.2: exclusion below 0.25, identification above 0.95
  p <- c(0.2, 0.25, 0.5, 0.95, 0.96)
  r <- lrdec(p / (1 - p), 0.5, alpha = 0.05, astar = 0.2)
  expect_identical(r[["tab"]][["dec"]], c("excl", "inc", "inc", "inc", "id"))
  expect_equal(unname(r[["cut"]][1:2]), c(0.25, 0.95))
})

test_that("lrdec gives the minimum ratios of Table 5.4", {
  po <- c(0.1, 0.1, 0.001, 0.001)
  rl <- c(10, 100, 100, 1000)
  want <- c(100, 1000, 1e5, 1e6)
  for (i in 1:4) {
    t <- lrdec(c(want[i] * 0.999, want[i] * 1.001), po[i] / (1 + po[i]),
               rl = rl[i])[["tab"]]
    expect_equal(t[["lrmin"]][1], want[i], tolerance = 1e-12)
    expect_identical(t[["act"]], c(FALSE, TRUE))
  }
})

test_that("lrdec skips the inconclusive when it is never best", {
  r <- lrdec(c(0.5, 2), 0.5, alpha = 0.3, astar = 0.35)
  expect_true(is.na(r[["cut"]][["lo"]]))
  expect_equal(r[["cut"]][["mid"]], 1 / 1.35, tolerance = testthat_tolerance())
  expect_identical(r[["tab"]][["dec"]], c("excl", "excl"))
  expect_identical(lrdec(Inf, 0.1)[["tab"]][["post"]], 1)
})

test_that("lrdec refuses bad input", {
  e <- function(expr, m) expect_error(expr, m, fixed = TRUE)
  e(lrdec(10, 0), "lrdec: `prior` must be strictly between 0 and 1.")
  e(lrdec(10, c(0.1, 0.2)), "lrdec: `prior` must have length 1")
  e(lrdec(-1, 0.5), "lrdec: `lr` must be non-negative numbers")
  e(lrdec(10, 0.5, alpha = 0.1, astar = 0.05), "0 < alpha < astar < 1")
  e(lrdec(10, 0.5, rl = 0), "lrdec: `rl` must be positive.")
})
