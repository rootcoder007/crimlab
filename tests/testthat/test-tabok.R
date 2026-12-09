# Every expected count of a two-way table, a row total times a column
# total over n, is a finite number above 0, or the table is refused, in
# R, in cramerv()'s name and on the command line (src/tabok.h).

test_that("expected counts that overflow or underflow are refused", {
  m <- "the counts are too large or too small"
  expect_error(ctabx(matrix(c(1e300, 1e300, 5, 5), 2)), m)
  expect_error(ctabx(matrix(c(1e-200, 1e-200, 1e-200, 2e-200), 2)), m)
  expect_error(cramerv(matrix(c(1e300, 1e300, 5, 5), 2)),
               paste0("^cramerv: ", m))
  expect_error(cramerv(matrix(c(1e-200, 1e-200, 1e-200, 2e-200), 2)), m)
  # just inside the range: a statistic
  r <- ctabx(matrix(c(1e150, 2e150, 3e150, 1e150), 2))$stat
  expect_true(is.finite(r$chisq) && r$p < 1)
})
