# Percentile intervals against their binomial definition.

test_that("order-statistic interval and its exact coverage", {
  set.seed(5)
  x <- round(rgamma(60, 4, 0.6), 2)
  r <- rtpct(x, p = c(0.5, 0.9))$tab
  v <- sort(x)
  for (i in 1:2) {
    p <- c(0.5, 0.9)[i]
    # the ranks from the binomial law, by direct sums of the density
    cdf <- cumsum(dbinom(0:60, 60, p))
    l <- min(which(cdf >= 0.025)) - 1
    u <- min(which(cdf >= 0.975))
    expect_equal(r$l[i], l, tolerance = testthat_tolerance())
    expect_equal(r$u[i], u, tolerance = testthat_tolerance())
    expect_equal(r$cover[i], sum(dbinom(l:(u - 1), 60, p)), tolerance = 1e-12)
    expect_gte(r$cover[i], 0.95)
    expect_identical(r$lo[i], v[l])
    expect_identical(r$hi[i], v[u])
  }
  # type 7 by its definition: 1 + (n - 1) p = 54.1 for p = 0.9
  expect_equal(r$q[2], 0.9 * v[54] + 0.1 * v[55], tolerance = 1e-14)
  # nearest rank, type 1: ceiling(60 x 0.9) = 54
  expect_identical(rtpct(x, 0.9, type = 1)$tab$q, v[54])
})

test_that("coverage by simulation of a continuous law", {
  set.seed(11)
  hit <- replicate(2000, {
    r <- rtpct(rexp(40), 0.9)$tab
    r$lo <= qexp(0.9) && qexp(0.9) <= r$hi
  })
  # exact coverage at n = 40, p = 0.9 is above 0.95
  expect_gt(mean(hit), 0.94)
})

test_that("share within target is Clopper-Pearson", {
  x <- c(3, 5, 6, 7, 7.5, 8, 9, 12, 4, 6.5)
  r <- rtpct(x, tgt = 7)$tgt
  b <- binom.test(6, 10)$conf.int
  expect_identical(r$k, 6L)
  expect_equal(c(r$lo, r$hi), as.vector(b), tolerance = 1e-12)
  expect_identical(rtpct(x, tgt = 20)$tgt$hi, 1)
})

test_that("groups, small samples and missing values", {
  r <- rtpct(c(1, 2, 3, NA, 5), p = 0.5, grp = c("b", "a", "b", "a", "b"),
             narm = TRUE)
  expect_output(print(r))
  expect_identical(r$tab$grp, c("a", "b"))
  expect_identical(r$miss, 1L)
  # one time: no two-sided interval
  expect_true(is.na(r$tab$lo[1]))
  expect_true(is.na(r$tab$hi[1]))
  expect_error(rtpct(c(1, NA)), "1 times or groups are missing")
  expect_error(rtpct(-1), "finite numbers from 0")
  expect_error(rtpct(1:3, p = 1), "`p` must lie in")
  expect_error(rtpct(1:3, type = 2), "`type` must be 1 or 7")
  expect_error(rtpct(1:3, grp = 1:2), "one label per time, 3")
})
