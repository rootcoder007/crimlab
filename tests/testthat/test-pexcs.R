# HSM (2010) Table 4-5: angle and total crashes of 20 intersections, and
# their control (Table 4-4).
hsm45 <- data.frame(
  site = 1:20,
  ctl = c("sig", "twsc", "twsc", "sig", "sig", "sig", "twsc", "sig", "sig",
          "twsc", "sig", "sig", "sig", "sig", "twsc", "sig", "twsc", "sig",
          "twsc", "sig"),
  ang = c(4, 21, 2, 3, 2, 3, 5, 1, 17, 2, 23, 14, 2, 1, 1, 7, 2, 3, 0, 2),
  tot = c(22, 35, 23, 13, 15, 9, 34, 9, 37, 17, 38, 32, 6, 10, 17, 21, 13,
          19, 11, 8)
)

test_that("pexcs reproduces the HSM 4.4.2.9-10 sample problem", {
  r <- pexcs(hsm45$ang, hsm45$tot, grp = hsm45$ctl, site = hsm45$site,
             lim = 0.6)
  pp <- r$pop
  expect_equal(round(pp$pstar, 2), c(0.34, 0.22))
  expect_equal(round(pp$s2[pp$grp == "twsc"], 3), 0.037)
  t <- r$tab
  expect_equal(round(t$prob[t$site == "7"], 2), 0.13)
  # the HSM ranking table (two decimals)
  hs <- c(`2` = 1.00, `11` = 0.99, `9` = 0.81, `12` = 0.71, `16` = 0.36,
          `6` = 0.35, `13` = 0.35, `20` = 0.26, `17` = 0.25, `4` = 0.20,
          `7` = 0.13, `10` = 0.13, `5` = 0.08, `1` = 0.08, `18` = 0.07,
          `3` = 0.04)
  got <- t$prob[match(names(hs), t$site)]
  expect_equal(got, unname(hs), tolerance = 0.0051, scale = 1)
  expect_true(all(is.na(t$prob[t$site %in% c("8", "14", "15", "19")])))
  ex <- t[!is.na(t$excess), ]
  ex <- ex[order(-ex$excess), ]
  expect_equal(ex$site, c("2", "11", "9", "12"))
  expect_equal(round(ex$excess, 2), c(0.38, 0.27, 0.12, 0.10))
})

test_that("pexcs follows its formulas literally", {
  x <- c(21, 5, 2, 2, 2, 1, 0)
  n <- c(35, 34, 23, 17, 13, 17, 11)
  r <- pexcs(x, n)
  k <- x >= 2
  p <- x[k] / n[k]
  m <- sum(k)
  s2 <- (sum((x[k]^2 - x[k]) / (n[k]^2 - n[k])) - sum(p)^2 / m) / (m - 1)
  pb <- mean(p)
  a <- (pb^2 - pb^3 - s2 * pb) / s2
  b <- a / pb - a
  ps <- sum(x) / sum(n)
  expect_equal(r$pop$s2, s2, tolerance = 1e-12)
  expect_equal(r$pop$alpha, a, tolerance = 1e-12)
  pr <- 1 - pbeta(ps, a + x[k], b + n[k] - x[k])
  expect_equal(r$tab$prob[k], pr, tolerance = 1e-10)
  # the HSM worked line for intersection 7 with its rounded alpha, beta
  expect_equal(round(1 - pbeta(0.22, 0.80 + 5, 2.84 + 34 - 5), 2), 0.13)
})

test_that("pexcs edge cases and refusals", {
  r <- pexcs(c(21, 5, 2, 2, 2), c(35, 34, 23, 17, 13), pstar = 0.3)
  expect_equal(unique(r$tab$pstar), 0.3)
  rr <- pexcs(rev(c(21, 5, 2, 2, 2)), rev(c(35, 34, 23, 17, 13)),
              pstar = 0.3)
  expect_equal(sort(rr$tab$prob), sort(r$tab$prob))
  expect_error(pexcs(c(2, 3), c(1, 5)), "at least `x`")
  expect_error(pexcs(c(2, 1), c(5, 5)), "two sites")
  expect_error(pexcs(c(2, 2, 2), c(4, 4, 4)), "no beta prior")
  expect_error(pexcs(1.5, 3), "whole")
  expect_error(pexcs(c(2, 3), c(5, 6), pstar = 1), "\\(0, 1\\)")
  expect_error(pexcs(c(2, 3), c(5, 6), grp = "a"), "one label per value")
})
