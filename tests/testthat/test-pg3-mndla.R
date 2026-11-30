# The formulas of the mndla() help page, computed from their definitions.

test_that("mndla() classes, shares and intervals are those of its help", {
  d <- c(3, 16, 15, 20, 2, 30, 7, 1)
  id <- c(1, 1, 2, 3, 3, 4, 5, 5)
  g <- c("a", "a", "a", "b", "b", "b", "b", "a")
  al <- cbind(c(1, 0, 0, 0, 1, 0, 1, 1), c(1, 0, 0, 0, 1, 0, 0, 1))
  r <- mndla(d, id, g, alert = al, amin = 2)
  a <- rowSums(al)
  cl <- as.integer(d > 15 | a >= 2)
  expect_identical(r$cls, cl)
  tb <- r$tab
  # people: any qualifying row; cumul: days of the person in the group
  for (gg in c("a", "b", "all")) {
    s <- if (gg == "all") rep(TRUE, 8) else g == gg
    k1 <- sum(cl[s])
    n1 <- sum(s)
    row <- tb[tb$group == gg & tb$den == "stays", ]
    expect_equal(c(row$n, row$k), c(n1, k1), tolerance = testthat_tolerance())
    lo <- if (k1 > 0) qbeta(0.025, k1, n1 - k1 + 1) else 0
    hi <- if (k1 < n1) qbeta(0.975, k1 + 1, n1 - k1) else 1
    expect_equal(c(row$lo, row$hi), c(lo, hi), tolerance = 1e-12)
    pp <- tapply(cl[s], id[s], max)
    row <- tb[tb$group == gg & tb$den == "people", ]
    expect_equal(c(row$n, row$k), c(length(pp), sum(pp)),
        tolerance = testthat_tolerance())
    dp <- tapply(d[s], id[s], sum)
    row <- tb[tb$group == gg & tb$den == "cumul", ]
    expect_equal(row$k, sum(dp > 15), tolerance = testthat_tolerance())
  }
})

test_that("mndla() Rule 44 classes and the cumulative days with w", {
  r <- mndla(c(5, 20, 30, 16), hours = c(1, 2, 3, 0), miss = c(100, 100,
             40, 99))
  expect_identical(r$cls, c(1L, 2L, 0L, 0L))
  expect_equal(r$tab$sol, 1, tolerance = testthat_tolerance())
  expect_equal(r$tab$tor, 1, tolerance = testthat_tolerance())
  # D_p = sum of w_i d_i over rows with w_i > 0, elig and not excl
  d <- c(6, 4, 10, 30)
  id <- c(1, 2, 2, 3)
  w <- c(3, 1, 1, 0)
  ex <- c(FALSE, FALSE, TRUE, FALSE)
  r <- mndla(d, id, w = w, excl = ex)
  ok <- w > 0 & !ex
  dp <- tapply((w * d)[ok], id[ok], sum)
  cu <- r$tab[r$tab$den == "cumul", ]
  # person 3 has only a w = 0 row: no stay, outside the people counts
  expect_equal(cu$n, 2, tolerance = testthat_tolerance())
  expect_equal(cu$k, sum(dp > 15), tolerance = testthat_tolerance())
  expect_equal(cu$k, 1, tolerance = testthat_tolerance())
})
