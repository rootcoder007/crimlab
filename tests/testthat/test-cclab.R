test_that("cclab finds regions with 4 and 8 adjacency", {
  b <- matrix(FALSE, 6, 6)
  b[1:2, 1:2] <- TRUE
  b[3, 3] <- TRUE  # touches the first block at a corner only
  b[5:6, 4:6] <- TRUE
  r8 <- cclab(b, 8)
  expect_no_error(drw(plot(r8)))
  r4 <- cclab(b, 4)
  expect_equal(nrow(r8$reg), 2, tolerance = testthat_tolerance())
  expect_equal(nrow(r4$reg), 3, tolerance = testthat_tolerance())
  expect_equal(r8$reg$area, c(5, 6), tolerance = testthat_tolerance())
  expect_identical(r4$lab[3, 3], 2L)
  expect_identical(r4$lab[5, 6], 3L)
  expect_identical(r8$lab == 0L, !b)
  expect_output(print(r8), "2 regions \\(8-connected\\)")
})

test_that("cclab statistics follow their definitions", {
  b <- matrix(FALSE, 10, 12)
  b[2:5, 3:8] <- TRUE  # a filled 4 x 6 rectangle
  b[7:9, 2:4] <- TRUE
  b[8, 3] <- FALSE  # a ring: 8 pixels, hull 9
  r <- cclab(b)
  g <- r$reg
  # the ring starts in column 2, so it is region 1
  expect_equal(g$area, c(8, 24), tolerance = testthat_tolerance())
  expect_equal(g$hull, c(9, 24), tolerance = testthat_tolerance())
  expect_equal(g$solid, c(8 / 9, 1), tolerance = testthat_tolerance())
  expect_equal(c(g$row[2], g$col[2]), c(3.5, 5.5))
  expect_equal(unlist(g[2, c("rmin", "rmax", "cmin", "cmax")]),
               c(rmin = 2, rmax = 5, cmin = 3, cmax = 8),
                   tolerance = testthat_tolerance())
  # a diagonal staircase: hull of the unit squares
  d <- diag(3) == 1
  s <- cclab(d)$reg
  expect_equal(s$area, 3, tolerance = testthat_tolerance())
  # 3 x 3 square minus two corner triangles of area 2
  expect_equal(s$hull, 5, tolerance = testthat_tolerance())
})

test_that("cclab takes thrbin results and refuses non-binary input", {
  m <- matrix(c(0.1, 0.9, 0.9, 0.1), 2)
  expect_equal(nrow(cclab(thrbin(m), 4)$reg), 2,
      tolerance = testthat_tolerance())
  expect_equal(nrow(cclab(matrix(FALSE, 3, 3))$reg), 0,
      tolerance = testthat_tolerance())
  expect_error(cclab(matrix(0.5, 2, 2)), "binary image")
  expect_error(cclab(matrix(TRUE, 2, 2), conn = 6), "4 or 8")
})
