# Tests of R/enfal.R (moved here from test-traffic.R).

test_that("enfal: shares and largest remainders", {
  r <- enfal(c(a = 10.2, b = 9.6, c = 6.1, d = 4.5), total = 100, min = 5)
  q <- 80 * c(10.2, 9.6, 6.1, 4.5) / 30.4
  expect_equal(r$exact, 5 + q, tolerance = testthat_tolerance())
  b <- floor(q)
  left <- 80 - sum(b)
  o <- order(-(q - b))
  b[o[seq_len(left)]] <- b[o[seq_len(left)]] + 1
  expect_equal(r$int, 5 + b, tolerance = testthat_tolerance())
  expect_identical(sum(r$int), 100)
  expect_identical(enfal(c(1, 1, 1), 2)$int, c(1, 1, 0))
  expect_error(enfal(c(1, 1), 3, min = 2), "more than `total`")
})
