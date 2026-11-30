test_that("slwin forms the windows of HSM Table 4-18 and section 4.2.2", {
  r <- slwin(numeric(), 1.2, 2, win = 0.3, step = 0.1)
  expect_output(print(r))
  expect_no_error(drw(plot(r)))
  expect_equal(r$tab$lo, c(1.2, 1.3, 1.4, 1.5, 1.6, 1.7), tolerance = 1e-12)
  expect_equal(r$tab$hi, c(1.5, 1.6, 1.7, 1.8, 1.9, 2.0), tolerance = 1e-12)
  # peak searching on 0.47 miles: 0.1-mile windows, last 0.37-0.47; then
  # 0.2-mile windows stepping 0.1, last 0.27-0.47
  x <- c(0.05, 0.43)
  p <- slwin(x, 0, 0.47, win = 0.1, meth = "peak", spf = 1, k = 0.1,
             cv = 1e-9)
  t1 <- p$tab[abs(p$tab$len - 0.1) < 1e-12, ]
  t2 <- p$tab[abs(p$tab$len - 0.2) < 1e-12, ]
  expect_equal(t1$lo, c(0, 0.1, 0.2, 0.3, 0.37), tolerance = 1e-12)
  expect_equal(t2$lo, c(0, 0.1, 0.2, 0.27), tolerance = 1e-12)
  expect_equal(max(p$tab$len), 0.47, tolerance = 1e-12)
  expect_true(is.na(p$best))
})

test_that("slwin computes the RSI mean of window 1d of HSM 4.4.2", {
  # window 1d (1.5 to 1.8): 1 head-on, 2 sideswipe, 5 fixed object,
  # 3 rollover, placed strictly inside it
  cost <- c(375100, 34000, 34000, rep(94700, 5), rep(239700, 3))
  pos <- seq(1.55, 1.75, length.out = 11)
  r <- slwin(pos, 1.2, 2, win = 0.3, step = 0.1, w = cost)
  d <- r$tab[abs(r$tab$lo - 1.5) < 1e-12, ]
  expect_equal(d$sum, 1635700, tolerance = testthat_tolerance())
  expect_equal(round(d$mean, -2), 148700, tolerance = testthat_tolerance())
  expect_identical(r$stat, "mean")
})

test_that("slwin EB measures follow their formulas", {
  x <- c(0.02, 0.05, 0.06, 0.08, 0.31, 0.33, 0.9)
  r <- slwin(x, 0, 1, win = 0.2, step = 0.1, spf = 5, k = 0.4)
  t <- r$tab
  p <- 5 * (t$hi - t$lo)
  n <- vapply(seq_len(nrow(t)), function(i) {
    sum(x >= t$lo[i] & x <= t$hi[i])
  }, 1)
  v <- 1 / (1 + 0.4 * p)
  e <- v * p + (1 - v) * n
  expect_equal(t$eb, e, tolerance = 1e-12)
  ex <- e - p
  expect_equal(t$cv, ifelse(ex > 0, sqrt((1 - v) * e) / ex, NA),
               tolerance = 1e-12)
  expect_equal(r$best, which.max(ex), tolerance = testthat_tolerance())
  rk <- slwin(x, 0, 1, win = 0.2, step = 0.1, spf = 5, k = 0.08,
              kper = TRUE)
  expect_equal(rk$tab$eb, t$eb, tolerance = 1e-12)
  # peak searching picks the largest excess among precise windows
  pk <- slwin(x, 0, 1, win = 0.1, meth = "peak", spf = 5, k = 0.4, cv = 0.9)
  ok <- pk$tab[pk$tab$ok, ]
  expect_equal(pk$value, max(ok$excess), tolerance = testthat_tolerance())
})

test_that("slwin edge cases and refusals", {
  r <- slwin(c(0.01, 0.02), 0, 0.05, win = 0.1)
  expect_equal(nrow(r$tab), 1L, tolerance = testthat_tolerance())
  expect_equal(r$tab$n, 2, tolerance = testthat_tolerance())
  expect_error(slwin(3, 0, 1), "between")
  expect_error(slwin(0.5, 1, 0), "after")
  expect_error(slwin(0.5, 0, 1, meth = "peak"), "needs `spf`")
  expect_error(slwin(0.5, 0, 1, stat = "mean"), "needs `w`")
  expect_error(slwin(0.5, 0, 1, spf = 2), "`k` is needed")
  expect_error(slwin(c(0.5, 0.6), 0, 1, w = 1), "one value per collision")
})
