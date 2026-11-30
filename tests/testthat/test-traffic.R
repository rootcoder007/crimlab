# Traffic functions against hand computations and their sources' cases.

test_that("ebsafe: weights, estimates and the HSM yearly form", {
  # HSM intersection 7: predicted 2.5, 2.5, 2.7; 34 crashes; w = 0.2
  k <- (1 / 0.2 - 1) / 7.7
  r <- ebsafe(c(12, 11, 11), c(2.5, 2.5, 2.7), k = k, site = rep("7", 3))
  t <- r$tab
  expect_equal(t$w, 0.2)
  expect_equal(t$eb, 0.2 * 7.7 + 0.8 * 34, tolerance = testthat_tolerance())
  expect_equal(t$var, 0.8 * t$eb, tolerance = testthat_tolerance())
  cc <- c(1, 1, 2.7 / 2.5)
  n1 <- 0.2 * 2.5 + 0.8 * 34 / sum(cc)
  expect_equal(round(n1, 1), 9.3)
  expect_equal(t$last, n1 * 2.7 / 2.5, tolerance = testthat_tolerance())
  expect_equal(t$vlast, t$last * 0.8 * (2.7 / 2.5) / sum(cc),
      tolerance = testthat_tolerance())
  expect_equal(n1 * sum(cc), t$eb, tolerance = testthat_tolerance())
  expect_equal(t$excess, t$eb - 7.7, tolerance = testthat_tolerance())
})

test_that("ebsafe: the HSM sample problem of section 9.10", {
  # 13 passing-lane sites: observed before (5 years) and after (2 years),
  # predicted before and after (columns 19 and 25), k (column 20)
  xb <- c(16, 6, 4, 16, 1, 5, 17, 12, 8, 3, 9, 9, 16)
  xa <- c(2, 2, 2, 1, 1, 1, 9, 0, 0, 0, 5, 6, 1)
  pb <- c(13.18, 13.15, 7.16, 8.56, 3.93, 4.19, 8.26, 5.22, 6.49, 5.31,
          5.75, 8.19, 6.79)
  pa <- c(5.26, 5.25, 2.86, 3.41, 1.57, 1.67, 3.30, 1.92, 2.36, 1.93, 2.09,
          2.98, 2.47)
  k <- c(0.212, 0.268, 0.493, 0.236, 0.514, 0.472, 0.239, 0.332, 0.268,
         0.328, 0.303, 0.213, 0.257)
  r <- ebsafe(c(xb, xa), c(pb, pa), k = rep(k, 2), site = rep(1:13, 2),
              after = rep(c(FALSE, TRUE), each = 13))
  t <- r$tab[order(as.numeric(r$tab$site)), ]
  # the manual's column 21 (w) and 22 (expected before), rounded
  expect_equal(round(t$w[1], 3), 0.264)
  expect_equal(round(t$eb[1], 2), 15.26)
  # the manual rounds r to 0.399 before multiplying: 6.08 there
  expect_lt(abs(t$lam[1] - 6.08), 0.02)
  expect_equal(round(r$lam, 1), 42.9)
  expect_equal(round(r$theta, 3), 0.695)
  expect_equal(round(r$sd, 3), 0.138)
  expect_equal(round(r$chg, 1), 30.5)
})

test_that("ebsafe: before-after index by its formulas", {
  d <- data.frame(site = rep(c("a", "b"), each = 4), yr = rep(1:4, 2),
                  obs = c(9, 11, 4, 3, 2, 3, 1, 2),
                  pred = c(5, 5, 5.5, 5.5, 2, 2, 2.2, 2.2))
  r <- ebsafe(d$obs, d$pred, 0.3, site = d$site, year = d$yr,
              after = d$yr >= 3)
  wa <- 1 / (1 + 0.3 * 10)
  wb <- 1 / (1 + 0.3 * 4)
  na <- wa * 10 + (1 - wa) * 20
  nb <- wb * 4 + (1 - wb) * 5
  lam <- na * 1.1 + nb * 1.1
  v <- na * 1.1^2 * (1 - wa) + nb * 1.1^2 * (1 - wb)
  p <- 7 + 3
  th <- (p / lam) / (1 + v / lam^2)
  expect_equal(r$theta, th, tolerance = testthat_tolerance())
  expect_equal(r$sd, sqrt((p / lam)^2 * (1 / p + v / lam^2)) /
                 (1 + v / lam^2), tolerance = testthat_tolerance())
  expect_equal(r$chg, 100 * (1 - th), tolerance = testthat_tolerance())
  expect_error(ebsafe(c(1, 0), c(1, 1), 0.2, after = c(FALSE, TRUE)),
               "needs rows after")
  expect_error(ebsafe(1, 1, c(0.1, 0.2), site = "a"), "one number or one")
})

