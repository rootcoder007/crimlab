# Tests of R/trfgr.R (moved here from test-traffic.R).

test_that("trfgr: log-linear growth as lm() fits it", {
  a <- c(19800, 20200, 22100, NA, 23900, 24500)
  y <- 1988:1993
  r <- trfgr(a, y, h = 1996)
  m <- lm(log(a) ~ y)
  expect_equal(r$tab$b, unname(coef(m)[2]), tolerance = testthat_tolerance())
  expect_equal(r$tab$se, summary(m)$coefficients[2, 2],
      tolerance = testthat_tolerance())
  ci <- confint(m)[2, ]
  expect_equal(c(r$tab$lo, r$tab$hi), unname(exp(ci) - 1),
      tolerance = testthat_tolerance())
  p <- predict(m, data.frame(y = 1996), interval = "prediction")
  expect_equal(c(r$fc$fit, r$fc$lo, r$fc$hi), unname(exp(p[1, ])),
      tolerance = testthat_tolerance())
  expect_equal(r$tab$cagr, (24500 / 19800)^(1 / 5) - 1,
      tolerance = testthat_tolerance())
  expect_identical(r$tab$miss, 1L)
  g <- trfgr(c(1, 2, 4, 8), c(1, 2, 1, 2), grp = c("a", "a", "b", "b"))
  expect_equal(g$tab$gr, c(1, 1), tolerance = testthat_tolerance())
  expect_true(all(is.na(g$tab$se)))
  expect_error(trfgr(1:3, c(1, 1, 2)), "a year twice")
})
