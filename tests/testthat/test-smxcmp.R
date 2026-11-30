# Tests of R/smxcmp.R (moved here from test-smxplt.R).

d6p <- function() as.matrix(dist(cbind(c(0, 1, 3, 4, 7, 9))))

test_that("smxcmp and smxsim print their tables and draw their boxes", {
  r <- smxcmp(d6p(), ndim = 1, nstart = 3, methods = c("smacof", "tunnel"))
  expect_output(print(r))
  expect_no_error(drw(plot(r)))
  expect_output(print(r), "smacof")
  expect_identical(drw(plot(r)), r)
  s <- smxsim(n = 6, ndim = 2, p = c(1, 2), err = 0.15, nstart = 3, smooth = 3)
  expect_no_error(drw(plot(s)))
  expect_output(print(s), "q=1 smooth sd")
  expect_output(print(s, table = "min"), "smooth")
  expect_output(print(s, table = "aov"))
  expect_identical(drw(plot(s)), s)
})
