# Review timeliness, missed entitlements and screening scores from the
# formulas of their help.

cpi <- function(k, n, a = 0.05) {
  c(if (k > 0) qbeta(a / 2, k, n - k + 1) else 0,
    if (k < n) qbeta(1 - a / 2, k + 1, n - k) else 1)
}

test_that("rvwtim() and entcmp() shares and intervals", {
  days <- c(3, 10, 20, 40, 7, 60, 2)
  first <- c(NA, 4, NA, 8, 5, NA, 1)
  r <- rvwtim(days, first, due = 5)
  past <- days > 5
  k <- sum(past & is.na(first))
  expect_equal(r$sum$share, k / sum(past), tolerance = testthat_tolerance())
  expect_equal(c(r$sum$lo, r$sum$hi), cpi(k, sum(past)), tolerance = 1e-12)
  expect_equal(r$sum$late, sum(first > 5, na.rm = TRUE),
      tolerance = testthat_tolerance())
  expect_equal(r$sum$med, median(first, na.rm = TRUE),
      tolerance = testthat_tolerance())
  miss <- c(0, 10, 100, 60, 100, 30)
  dd <- c(5, 10, 3, 20, 8, 4)
  e <- entcmp(miss, days = dd)
  s <- e$sum[e$sum$group == "all", ]
  expect_equal(s$share, 2 / 6, tolerance = testthat_tolerance())
  expect_equal(c(s$lo, s$hi), cpi(2, 6), tolerance = 1e-12)
  expect_equal(s$dayshr, sum(miss * dd) / (100 * sum(dd)), tolerance = 1e-12)
  expect_equal(s$half, 3, tolerance = testthat_tolerance())
})

test_that("canast() and hvydrk() follow their help", {
  w <- list(c(0, 2, 3, 4, 6), c(0, 3, 4, 5, 6), c(0, 4, 5, 6, 7),
            c(0, 5, 6, 7, 8), c(0, 3, 6), c(0, 3, 6))
  x <- rbind(c(4, 2, 1, 0, 2, 1), c(0, 0, 0, 0, 0, 0))
  tot <- apply(x, 1, function(r) sum(mapply(function(v, wt) wt[v + 1], r, w)))
  expect_equal(canast(x)$total, tot, tolerance = testthat_tolerance())
  expect_identical(hvydrk(c(3, 4, 4, 5), c("female", "female", "male",
                                           "male")),
                   c(FALSE, TRUE, FALSE, TRUE))
})
