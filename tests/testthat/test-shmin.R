# The fewest shifts against a search over every start pattern.

brute <- function(d, len, ok, top) {
  tt <- length(d)
  g <- as.matrix(expand.grid(rep(list(0:top), tt)))
  g <- g[, , drop = FALSE]
  g[, !ok] <- 0
  g <- unique(g)
  cov <- vapply(0:(tt - 1L), function(h) {
    rowSums(g[, (h - 0:(len - 1L)) %% tt + 1L, drop = FALSE])
  }, numeric(nrow(g)))
  feas <- apply(sweep(cov, 2, d, ">="), 1, all)
  min(rowSums(g)[feas])
}

test_that("the optimum of small cycles, by enumeration", {
  set.seed(3)
  for (k in 1:12) {
    tt <- 6
    len <- sample(2:4, 1)
    d <- sample(0:3, tt, replace = TRUE)
    s <- shmin(d, len)
    expect_true(all(s$cov >= d))
    expect_identical(s$tot, brute(d, len, rep(TRUE, tt), 3))
    ok <- c(TRUE, FALSE, TRUE, TRUE, FALSE, TRUE)
    cv <- vapply(0:5, function(h) {
      any(ok[(h - 0:(len - 1)) %% 6 + 1]) || d[h + 1] == 0
    }, NA)
    if (all(cv)) {
      r <- shmin(d, len, start = which(ok) - 1)
      expect_true(all(r$x[!ok] == 0))
      expect_true(all(r$cov >= d))
      expect_identical(r$tot, brute(d, len, ok, 3))
    }
  }
})

test_that("a day of hourly demand: cover, bounds and wrap-around", {
  d <- c(6, 5, 5, 4, 4, 4, 5, 7, 9, 10, 10, 10,
         11, 11, 10, 10, 11, 12, 12, 12, 11, 10, 9, 7)
  s <- shmin(d, 8)
  expect_output(print(s))
  expect_true(all(s$cov >= d))
  expect_gte(s$tot, s$lb)
  expect_identical(s$lb, max(12, ceiling(sum(d) / 8)))
  # cover recomputed from x by its definition
  x <- s$x
  cv <- vapply(0:23, function(h) sum(x[((h - 7):h) %% 24 + 1]), 0)
  expect_identical(s$cov, cv)
  # three fixed shifts: each must reach the peak of its eight hours
  f <- shmin(d, 8, start = c(6, 14, 22))
  expect_identical(unname(f$x[c("6", "14", "22")]),
                   c(max(d[7:14]), max(d[15:22]), max(d[c(23, 24, 1:6)])))
  expect_identical(f$tot, sum(f$x))
})

test_that("against an integer program", {
  # the optima of lp(all.int = TRUE) of lpSolve for shifts of 4, 8, 10
  # and 12 hours, stored in ref/shmin.txt by dev/ref/shmin.R
  d <- c(3, 2, 2, 2, 3, 5, 7, 8, 8, 7, 6, 6, 6, 7, 8, 9, 9, 8, 7, 6, 5, 4,
         4, 3)
  tot <- refget("shmin")$tot
  for (k in 1:4) {
    expect_identical(shmin(d, c(4, 8, 10, 12)[k])$tot, tot[k])
  }
})

test_that("zero demand, whole-cycle shifts and the relief factor", {
  expect_identical(shmin(rep(0, 24))$tot, 0)
  expect_identical(shmin(c(2, 5, 3), len = 3)$tot, 5)
  expect_equal(shmin(c(2, 5, 3), len = 3, srf = 1.7)$ros, 8.5)
  # fractional demand is rounded up
  expect_identical(shmin(c(1.2, 0, 0), len = 1)$x, c(`0` = 2, `1` = 0, `2` = 0))
})

test_that("refusals in words", {
  expect_error(shmin(c(1, -1)), "`dem` must be at least 0")
  expect_error(shmin(1:6, len = 7), "`len` must be between 1 and 6")
  # the default len, 8, is longer than the two hours given
  expect_error(shmin(c(1, -0)), "`len` must be between 1 and 2")
  expect_error(shmin(c(0, 1, 0, 0), len = 1, start = 0),
               "hour 1 has demand but no allowed start covers it")
  expect_error(shmin(1:4, 2, start = c(TRUE, FALSE)), "one value per hour, 4")
  expect_error(shmin(1:4, 2, start = 4), "`start` must be between 0 and 3")
})
