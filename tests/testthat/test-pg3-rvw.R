# The definitions of rvwtim(), entcmp() and dmvar().

test_that("rvwtim(), entcmp() and dmvar() follow their help pages", {
  days <- c(12, 40, 75, 90, 130, 150, 64, 20)
  first <- c(NA, 31, 48, NA, 61, NA, 33, NA)
  r <- rvwtim(days, first, due = 60, cuts = c(60, 120))
  s <- r$sum[r$sum$group == "all", ]
  past <- days > 60
  expect_equal(s$past, sum(past), tolerance = testthat_tolerance())
  expect_equal(s$pastnever, sum(past & is.na(first)),
      tolerance = testthat_tolerance())
  expect_equal(s$late, sum(first > 60, na.rm = TRUE),
      tolerance = testthat_tolerance())
  expect_equal(s$med, median(first, na.rm = TRUE),
      tolerance = testthat_tolerance())
  k <- s$pastnever
  n <- s$past
  expect_equal(c(s$lo, s$hi), c(qbeta(0.025, k, n - k + 1),
                                qbeta(0.975, k + 1, n - k)),
                                    tolerance = testthat_tolerance())
  miss <- c(100, 100, 80, 45, 10, 0, 100, 60)
  d <- c(20, 35, 16, 40, 18, 5, 62, 30)
  e <- entcmp(miss, days = d)
  es <- e$sum[e$sum$group == "all", ]
  expect_equal(es$dayshr, sum(miss * d) / (100 * sum(d)),
      tolerance = testthat_tolerance())
  expect_equal(es$half, sum(miss >= 50), tolerance = testthat_tolerance())
  dm <- rep(c("a", "b", "c", "d"), c(30, 28, 25, 4))
  dec <- rep(c("remain", "remove", "remain", "remove", "remain", "remove",
               "remain"), c(24, 6, 10, 18, 15, 10, 4))
  v <- dmvar(dec, dm, out = "remain")
  tb <- table(dm, dec)
  ct <- suppressWarnings(chisq.test(tb, correct = FALSE))
  expect_equal(v$test$stat[1], unname(ct$statistic), tolerance = 1e-12)
  expect_equal(v$test$df[1], 3, tolerance = testthat_tolerance())
})
