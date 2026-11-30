test_that("rgsl joins a dotted square and cuts at the largest gap", {
  b <- matrix(FALSE, 30, 40)
  for (i in seq(3, 11, 4)) for (j in seq(3, 11, 4)) b[i, j] <- TRUE
  b[20:26, 25:35] <- TRUE
  x <- cclab(b)
  g <- rgsl(x)
  expect_no_error(drw(plot(g)))
  # nine dots 4 px apart, the block far away: two clusters
  expect_equal(nrow(g$clus), 2, tolerance = testthat_tolerance())
  expect_equal(sort(g$clus$nreg), c(1, 9), tolerance = testthat_tolerance())
  expect_equal(sort(g$mst$dist)[1:8], rep(4, 8),
      tolerance = testthat_tolerance())
  # the block is sqrt(9^2 + 14^2) px from the nearest dot
  expect_equal(max(g$mst$dist), sqrt(81 + 196),
      tolerance = testthat_tolerance())
  expect_equal(g$h, (4 + sqrt(81 + 196)) / 2, tolerance = testthat_tolerance())
  # the cluster hull of the dots: the 9 x 9 square of their squares
  dots <- g$clus[g$clus$nreg == 9, ]
  expect_equal(dots$hull, 81, tolerance = testthat_tolerance())
  expect_equal(dots$area, 9, tolerance = testthat_tolerance())
  expect_output(print(g), "10 regions in 2 single-linkage clusters")
})

test_that("rgsl distances are least pixel distances and h is honoured", {
  b <- matrix(FALSE, 10, 10)
  b[1, 1] <- TRUE
  b[1, 4] <- TRUE
  b[5, 4] <- TRUE
  b[9, 9:10] <- TRUE
  g <- rgsl(b, h = 3.5)
  ref <- c(3, 4, sqrt(16 + 25))
  expect_equal(sort(g$mst$dist), ref, tolerance = testthat_tolerance())
  expect_equal(g$memb, c(1L, 1L, 2L, 3L), tolerance = testthat_tolerance())
  expect_equal(rgsl(b, h = 4.5)$memb, c(1L, 1L, 1L, 2L),
      tolerance = testthat_tolerance())
  # two regions: no gap, each alone
  b2 <- matrix(FALSE, 3, 5)
  b2[2, c(1, 5)] <- TRUE
  expect_equal(rgsl(b2)$memb, 1:2, tolerance = testthat_tolerance())
  expect_error(rgsl(matrix(FALSE, 2, 2)), "no white region")
  expect_error(rgsl(b, h = -1), "h")
})
