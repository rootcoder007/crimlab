# Tests of R/erlpri.R (moved here from test-traffic.R).

test_that("erlpri: Cobham's waits conserve the FCFS mean wait", {
  l <- c(2, 5, 8)
  r <- erlpri(l, 1.5, 12)
  expect_output(print(r))
  fc <- erlq(sum(l), 1.5, 12)$tab$wq
  expect_equal(sum(l * r$tab$wq) / sum(l), fc, tolerance = 1e-12)
  expect_equal(r$wfcfs, fc, tolerance = testthat_tolerance())
  expect_equal(erlpri(7, 1.5, 6)$tab$wq, erlq(7, 1.5, 6)$tab$wq,
      tolerance = testthat_tolerance())
  expect_true(all(diff(r$tab$wq) > 0))
  expect_error(erlpri(c(5, 5), 1, 10), "not below `c` = 10")
})
