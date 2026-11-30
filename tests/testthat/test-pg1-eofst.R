# The formulas of the eofst page, from their definitions.

test_that("eofst: centring, SVD, shares, sdev and sign rule", {
  set.seed(7)
  z <- outer(1:8, c(2, 1, 0, -1, 0.5)) + matrix(rnorm(40), 8)
  r <- eofst(z)
  a <- sweep(z, 2, colMeans(z))
  s <- svd(a)
  k <- sum(s$d^2 > 1e-10 * s$d[1]^2)
  expect_equal(unname(r$center), colMeans(z), tolerance = 1e-14)
  expect_equal(r$explained, s$d[1:k]^2 / sum(a^2), tolerance = 1e-10)
  expect_equal(r$sdev, s$d[1:k] / sqrt(7), tolerance = 1e-10)
  v <- s$v[, 1:k]
  for (j in 1:k) {
    b <- which.max(abs(v[, j]))
    if (v[b, j] < 0) v[, j] <- -v[, j]
  }
  expect_equal(unname(r$eofs), v, tolerance = 1e-8)
  expect_equal(unname(r$pcs), a %*% v, tolerance = 1e-8)
})

test_that("eofst: wide matrix, at most n - 1 components, k", {
  set.seed(8)
  z <- matrix(rnorm(4 * 9), 4)
  r <- eofst(z)
  a <- sweep(z, 2, colMeans(z))
  d <- svd(a)$d
  expect_length(r$sdev, 3L)
  expect_equal(r$sdev, d[1:3] / sqrt(3), tolerance = 1e-10)
  expect_equal(crossprod(r$eofs), diag(3), tolerance = 1e-10,
               ignore_attr = TRUE)
  expect_length(eofst(z, k = 2)$sdev, 2L)
  expect_error(eofst(matrix(1, 3, 2)), "no variation")
})
