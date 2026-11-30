# The formulas of the adx pages (ebac, stddrk, auditc, hvydrk), computed
# from their definitions.

test_that("ebac: max(0, g d / (10 r W) - beta t) with each factor", {
  d <- c(4, 2, 6)
  w <- c(80, 60, 95)
  t <- c(1, 3, 0.5)
  r0 <- c(0.73, 0.66, 0.73)
  sx <- c("male", "female", "male")
  e <- pmax(0, 14 * d / (10 * r0 * w) - 0.015 * t)
  expect_equal(ebac(d, w, t, sex = sx), e, tolerance = 1e-15)
  h <- c(180, 165, 190)
  rs <- ifelse(sx == "male", 0.31608 - 0.004821 * w + 0.004632 * h,
               0.31223 - 0.006446 * w + 0.004466 * h)
  e2 <- pmax(0, 13.6 * d / (10 * rs * w) - 0.017 * t)
  expect_equal(ebac(d, w, t, sex = sx, height = h, beta = 0.017,
                    grams = 13.6), e2, tolerance = 1e-15)
  # pounds: W = lb 0.45359237; a value below 0 is 0
  expect_equal(ebac(4, 180, 2, unit = "lb"),
               14 * 4 / (10 * 0.73 * 180 * 0.45359237) - 0.03,
               tolerance = 1e-15)
  expect_identical(ebac(1, 100, 10), 0)
})

test_that("stddrk: v a 0.789 / (100 g)", {
  expect_equal(stddrk(c(341, 750), c(5, 13)),
               c(341, 750) * c(5, 13) * 0.789 / (100 * 13.45),
               tolerance = 1e-15)
  expect_equal(stddrk(500, 40, "uk"), 500 * 40 * 0.789 / 800,
               tolerance = 1e-15)
})

test_that("auditc, dast10, cudit, canast: T_i = sum_j s_j(x_ij)", {
  a <- rbind(c(1, 0, 0, 0, 0, 0, 0, 0, 0, 0),
             c(3, 2, 2, 1, 1, 0, 1, 1, 0, 2),
             c(2, 1, 1, 1, 1, 1, 0, 1, 0, 0))
  r <- auditc(a, sex = c("female", "male", "female"))
  expect_equal(r$total, c(1, 13, 8), tolerance = testthat_tolerance())
  expect_equal(r$auditc, c(1, 7, 4), tolerance = testthat_tolerance())
  expect_identical(r$zone, c("low", "hazardous", "hazardous"))
  expect_equal(r$cpos, c(FALSE, TRUE, TRUE), tolerance = testthat_tolerance())
  # a total at a lower end belongs to that band
  b <- rbind(c(4, 4, 4, 4, 4, 0, 0, 0, 0, 0), c(4, 4, 4, 4, 0, 0, 0, 0, 0, 0))
  expect_identical(auditc(b)$zone, c("dependence", "harmful"))
  dx <- rbind(c(0, 0, 1, 0, 0, 0, 0, 0, 0, 0), c(1, 1, 0, 1, 1, 0, 0, 0, 0, 0))
  # s_3 of x is 1 - x
  expect_equal(dast10(dx)$total, c(0, 5), tolerance = testthat_tolerance())
  expect_identical(dast10(dx)$level, c("none", "moderate"))
  cu <- rbind(c(4, 3, 1, 0, 0, 0, 0, 0), c(4, 3, 2, 1, 2, 1, 2, 4))
  expect_equal(cudit(cu)$total, c(8, 19), tolerance = testthat_tolerance())
  expect_identical(cudit(cu)$level, c("hazardous", "disorder"))
  w <- list(c(0, 2, 3, 4, 6), c(0, 3, 4, 5, 6), c(0, 4, 5, 6, 7),
            c(0, 5, 6, 7, 8), c(0, 3, 6), c(0, 3, 6))
  ca <- rbind(c(3, 2, 0, 0, 0, 0), c(4, 4, 3, 3, 2, 2))
  tot <- apply(ca, 1, function(v) {
    sum(mapply(function(x, j) w[[j]][x + 1], v, 1:6))
  })
  expect_equal(canast(ca)$total, tot, tolerance = testthat_tolerance())
  expect_identical(canast(ca)$level, c("moderate", "high"))
  a[2, 4] <- NA
  expect_true(is.na(auditc(a)$total[2]))
})

test_that("hvydrk and lrdg: 1{d >= t_s} and 1{d > t_s}", {
  d <- c(2, 3, 4, 5, NA)
  s <- c("female", "male", "female", "male", "male")
  ts <- ifelse(s == "male", 5, 4)
  expect_identical(hvydrk(d, s), d >= ts)
  tl <- ifelse(s == "male", 3, 2)
  expect_identical(lrdg(d, s), d > tl)
})
