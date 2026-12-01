# HSM (2010) section 9.11: 13 treated and 15 comparison rural two-lane
# sites; predictions from the SPF of eq. 10-6 with CMFs and C equal to 1.
spf106 <- function(aadt, len, yr) aadt * len * 365 * 1e-6 * exp(-0.312) * yr
hsmt <- data.frame(
  len = c(1.114, 0.880, 0.479, 1.000, 0.459, 0.500, 0.987, 0.710, 0.880,
          0.720, 0.780, 1.110, 0.920),
  ab = c(8858, 11190, 11190, 6408, 6402, 6268, 6268, 5503, 5523, 5523, 5523,
         5523, 5523),
  aa = c(8832, 11156, 11156, 6388, 6382, 6250, 6250, 5061, 5024, 5024, 5024,
         5024, 5024),
  xb = c(16, 6, 4, 16, 1, 5, 17, 12, 8, 3, 9, 9, 16),
  xa = c(2, 2, 2, 1, 1, 1, 9, 0, 0, 0, 5, 6, 1))
hsmc <- data.frame(
  len = c(1.146, 1.014, 0.502, 1.193, 0.525, 0.623, 1.135, 0.859, 1.155,
          0.908, 1.080, 0.808, 0.858, 1.161, 1.038),
  ab = c(8927, 11288, 11253, 6504, 6481, 6300, 6341, 5468, 5375, 5582, 5597,
         5602, 5590, 5530, 5620),
  aa = c(8868, 11201, 11163, 6415, 6455, 6273, 6334, 5385, 5324, 5149, 5096,
         5054, 5033, 5043, 5078),
  xb = c(27, 5, 7, 21, 3, 6, 26, 12, 20, 33, 5, 3, 4, 12, 21),
  xa = c(4, 5, 3, 2, 0, 1, 11, 4, 12, 5, 0, 0, 10, 2, 2))
hsmt$pb <- spf106(hsmt$ab, hsmt$len, 5)
hsmt$pa <- spf106(hsmt$aa, hsmt$len, 2)
hsmc$pb <- spf106(hsmc$ab, hsmc$len, 7)
hsmc$pa <- spf106(hsmc$aa, hsmc$len, 3)

test_that("cgba reproduces the HSM 9.11 sample problem", {
  expect_equal(round(sum(hsmt$pb), 2), 96.19)
  expect_warning(cgba(hsmt, hsmc, yrs = c(5, 2, 7, 3)), "3 treated")
  r <- suppressWarnings(cgba(hsmt, hsmc, yrs = c(5, 2, 7, 3)))
  t <- r$tab
  expect_equal(round(t$cb[1], 2), 166.77)
  expect_equal(round(t$ca[1], 2), 45.21)
  expect_equal(round(t$exa[1], 2), 4.34)
  expect_equal(round(t$s2[c(1, 7, 13)], 3), c(0.591, 0.215, 1.121))
  expect_equal(round(r$sw, 2), 17.78)
  expect_equal(round(r$or, 3), 1.391)
  expect_equal(round(r$eff, 1), -39.1)
  expect_lt(abs(r$z), 1.7)
  expect_equal(r$used, 10L, tolerance = testthat_tolerance())
  expect_true(all(is.na(t$or[8:10])))
})

test_that("cgba follows its formulas literally", {
  tr <- data.frame(xb = c(10, 4), xa = c(3, 5), pb = c(6, 3), pa = c(2, 1.5))
  cm <- data.frame(xb = c(20, 8, 5), xa = c(9, 2, 3), pb = c(10, 4, 3),
                   pa = c(4, 2, 1))
  r <- cgba(tr, cm, yrs = c(3, 1, 4, 2))
  expect_output(print(r))
  expect_no_error(drw(plot(r)))
  cb <- ca <- numeric(2)
  for (i in 1:2) {
    cb[i] <- sum(cm$xb * tr$pb[i] / cm$pb * 3 / 4)
    ca[i] <- sum(cm$xa * tr$pa[i] / cm$pa * 1 / 2)
  }
  or <- tr$xa / (tr$xb * ca / cb)
  w <- 1 / (1 / tr$xb + 1 / tr$xa + 1 / cb + 1 / ca)
  o <- exp(sum(w * log(or)) / sum(w))
  expect_equal(r$or, o, tolerance = 1e-12)
  expect_equal(r$se, 100 * o / sqrt(sum(w)), tolerance = 1e-12)
  expect_equal(r$lo, exp(log(o) - qnorm(0.975) / sqrt(sum(w))),
               tolerance = 1e-12)
  r2 <- cgba(tr[2:1, ], cm[3:1, ], yrs = c(3, 1, 4, 2))
  expect_equal(r2$or, r$or, tolerance = 1e-12)
  # each site's interval is drawn at the fit's level
  for (lv in c(0.90, 0.99)) {
    p <- drw(plot(cgba(tr, cm, yrs = c(3, 1, 4, 2), level = lv)))
    h <- qnorm(1 - (1 - lv) / 2) * sqrt(1 / w)
    expect_equal(p$lo, log(or) - h, tolerance = 1e-12)
    expect_equal(p$hi, log(or) + h, tolerance = 1e-12)
  }
})

test_that("cgba refusals", {
  tr <- data.frame(xb = 1, xa = 1, pb = 1, pa = 1)
  expect_error(cgba(list(xb = 1), tr, 1:4), "data frame")
  expect_error(cgba(tr, tr, 1:3), "four numbers")
  expect_error(cgba(tr, data.frame(xb = 0, xa = 1, pb = 1, pa = 1), 1:4),
               "no collisions in a period")
  expect_error(suppressWarnings(cgba(data.frame(xb = 0, xa = 1, pb = 1,
                                                pa = 1), tr, 1:4)),
               "both periods")
  expect_error(cgba(transform(tr, pb = 0), tr, 1:4), "positive")
})
