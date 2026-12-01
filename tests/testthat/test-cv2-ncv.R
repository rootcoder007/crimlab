# Branches of the NCVS estimators (ncv.R): an empty pool, jackknife
# differences and subgroup tests, a type of crime with no incident, the
# checks of the GVF arguments and a 2-year correlation not bundled.

test_that("ncvrt refuses an empty pool; a type with no incident is 0", {
  s <- survey()
  expect_error(ncvrt(s$inc, s$pop, pool = list()), "`pool` must hold years")
  r <- ncvrt(s$inc, s$pop, type = 99)
  expect_identical(r$rate, c(0, 0))
  expect_identical(r$se, c(0, 0))
  expect_identical(r$nvic, c(0, 0))
})

test_that("ncvdf by the jackknife: rates, prevalence and percentages", {
  s <- survey()
  for (e in c("rate", "prev")) {
    j <- ncvdf(s$inc, s$pop, 2021, 2022, est = e, var = "jkn")
    t <- ncvdf(s$inc, s$pop, 2021, 2022, est = e)
    expect_equal(j$diff, j$ea - j$eb, tolerance = testthat_tolerance())
    # the point estimates do not depend on the variance method
    expect_identical(j$ea, t$ea)
    expect_true(is.finite(j$se))
    expect_gt(j$se, 0)
  }
  p <- ncvdf(s$inc, s$pop, 2021, 2022, est = "pc", chr = "V4022", val = 3,
             var = "jkn")
  expect_identical(c(p$ea, p$eb, p$diff), c(100, 100, 0))
  expect_error(ncvdf(s$inc, s$pop, 2019, 2022),
               "no interview of positive weight in 2019")
})

test_that("ncvst by the jackknife and for percentages", {
  s <- survey()
  for (e in c("rate", "total")) {
    j <- ncvst(s$inc, s$pop, by = "V3018", est = e, var = "jkn")
    t <- ncvst(s$inc, s$pop, by = "V3018", est = e)
    expect_identical(nrow(j$est), 2L)
    expect_named(j$est, names(t$est))
  }
  for (v in c("tsl", "jkn")) {
    p <- ncvst(s$inc, s$pop, by = "V3018", est = "pc", chr = "V4022",
               val = 3, var = v)
    expect_identical(nrow(p$est), 2L)
  }
})

test_that("ncvgvf checks the lengths of its year lists", {
  expect_error(ncvgvf(c(100, 200), a = list(0, 0, 0), b = 1e-4, c = 1),
               "`a` must have one vector of years per estimate, or one")
  expect_error(ncvgvf(c(100, 200), b = 1e-4, c = 1,
                      year = list(2020, 2021, 2022)),
               "`year` must have one year \\(or vector of years\\) per")
  # years two apart without a bundled correlation: 0
  g <- ncvgvf(c(100, 200), year = c(1993, 1995), set = "person",
              crime = "violent", test = TRUE, rho = NULL)
  g0 <- ncvgvf(c(100, 200), year = c(1993, 1995), set = "person",
               crime = "violent", test = TRUE, rho = 0)
  expect_equal(g, g0, ignore_attr = TRUE)
})
