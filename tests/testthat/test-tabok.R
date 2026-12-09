# Every expected count of a two-way table, a row total times a column
# total over n, is a finite number above 0, or the table is refused, in
# R, in cramerv()'s name and on the command line (src/tabok.h). The
# statistics are computed on the table scaled by a power of two (exact), so
# only a result itself out of range is refused, never a product on the way.

test_that("expected counts that overflow or underflow are refused", {
  m <- "the counts are too large or too small"
  # n itself past the largest double; counts below the least normal one
  expect_error(ctabx(matrix(c(1e308, 1e308, 5, 5), 2)), m)
  expect_error(ctabx(matrix(c(1e-310, 1e-310, 1e-310, 2e-310), 2)), m)
  expect_error(cramerv(matrix(c(1e308, 1e308, 5, 5), 2)),
               paste0("^cramerv: ", m))
  # products of totals that over- or underflow, expected counts that do
  # not: the statistics, as of the table in units
  r0 <- ctabx(matrix(c(10, 1, 1, 10), 2))$stat
  for (k in c(2^900, 1e300, 1e154, 1e78, 1e-150, 1e-200)) {
    r <- ctabx(matrix(c(10, 1, 1, 10) * k, 2))$stat
    for (s in c("v", "phi", "cc")) {
      expect_equal(r[[s]], r0[[s]], tolerance = 1e-14, info = paste(s, k))
    }
    expect_equal(r$chisq / k, r0$chisq, tolerance = 1e-14, info = k)
    expect_equal(r$g2 / k, r0$g2, tolerance = 1e-14, info = k)
  }
  # a power of two is exact: the same bits
  r <- ctabx(matrix(c(10, 1, 1, 10) * 2^900, 2))$stat
  expect_identical(r$phi, r0$phi)
  expect_identical(r$chisq, r0$chisq * 2^900)
})

test_that("Cramer's V's interval holds V, or is NA", {
  # counts far below one: the noncentral quantiles are 0
  v <- cramerv(matrix(c(10, 1, 1, 10) * 1e-10, 2), biascor = FALSE)
  expect_true(is.na(v[["lo"]]))
  expect_true(is.na(v[["hi"]]))
  v <- cramerv(matrix(c(10, 1, 1, 10), 2), biascor = FALSE)
  expect_lte(v[["lo"]], v[["v"]])
  expect_gte(v[["hi"]], v[["v"]])
  expect_equal(unname(v[["v"]]), 0.818181818181818, tolerance = 1e-14)
})
