# Branches of the NCVS estimators (ncv.R): an empty pool, jackknife
# differences and subgroup tests, a type of crime with no incident, the
# checks of the GVF arguments and a 2-year correlation not bundled.

# A survey of 2 years, 4 strata of 2 first-stage units, 6 people each (as
# in test-ncv.R).
survey <- function() {
  n <- 96
  i <- seq_len(n)
  pop <- data.frame(
    IDPER = sprintf("p%02d", (i - 1) %% 48 + 1), IDHH = sprintf("h%02d", i),
    YEARQ = rep(c(2021.1, 2022.2), each = 48),
    WGTPERCY = 1000 + 10 * ((i * 7) %% 13), WGTHHCY = 2000 + i,
    V2117 = rep(rep(1:4, each = 12), 2), V2118 = rep(rep(1:2, each = 6), 8),
    V3018 = rep(c("(1) Male", "(2) Female"), 48)
  )
  pop$WGTPERCY[[3L]] <- 0
  v <- c(1, 5, 9, 14, 20, 27, 33, 40, 49, 50, 58, 66, 77, 90, 3)
  inc <- data.frame(
    IDPER = pop$IDPER[v], IDHH = pop$IDHH[v], YEARQ = pop$YEARQ[v],
    WGTVICCY = 2 * pop$WGTPERCY[v] + 1, V4016 = c(rep(1, 14), 1),
    V4017 = 1, V4018 = NA, V4019 = NA,
    V4529 = c(17, 11, 5, 20, 1, 56, 31, 17, 17, 14, 40, 20, 13, 12, 17),
    V4022 = c(3, 3, 3, 1, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3)
  )
  inc$V4016[[2L]] <- 12
  inc$V4017[[2L]] <- 2
  inc$V4019[[2L]] <- 2
  list(pop = pop, inc = inc)
}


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
    expect_equal(j$diff, j$ea - j$eb)
    # the point estimates do not depend on the variance method
    expect_equal(j$ea, t$ea)
    expect_true(is.finite(j$se) && j$se > 0)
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
    expect_identical(names(j$est), names(t$est))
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
