# bufexp() and spbias() from the definitions in their help.

test_that("bufexp() counts, sums and nearest distances", {
  rec <- cbind(c(-79.40, -79.38), c(43.65, 43.66))
  src <- cbind(c(-79.39, -79.30, -79.41), c(43.65, 43.70, 43.64))
  w <- c(2, 1, 0.5)
  hv <- function(a, b) {
    p <- a * pi / 180
    q <- b * pi / 180
    h <- sin((q[2] - p[2]) / 2)^2 +
      cos(p[2]) * cos(q[2]) * sin((q[1] - p[1]) / 2)^2
    2 * 6371008.8 * asin(sqrt(h))
  }
  d <- outer(1:2, 1:3, Vectorize(function(i, j) hv(rec[i, ], src[j, ])))
  r <- bufexp(rec, src = src, r = 1500, w = w, lonlat = TRUE)
  expect_equal(r$count, unname(rowSums(d <= 1500)),
      tolerance = testthat_tolerance())
  expect_equal(r$wsum, unname(drop((d <= 1500) %*% w)),
      tolerance = testthat_tolerance())
  expect_equal(r$near, apply(d, 1, min), tolerance = 1e-9)
})

test_that("spbias() looks the bias up by distance", {
  d <- matrix(c(0, 1, 5, -1, 2, 0), 2)
  b <- c(0.5, 0.2, -0.1)
  r <- spbias(d, b, ub = -9)
  ref <- matrix(b[pmin(pmax(d, 0), 2) + 1], 2)
  ref[d == -1] <- -9
  expect_equal(r$bias, ref, tolerance = testthat_tolerance())
})
