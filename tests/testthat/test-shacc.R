test_that("shacc finds a hole and a notch against the hull", {
  b <- matrix(FALSE, 30, 40)
  b[5:12, 5:35] <- TRUE
  b[18:25, 5:35] <- TRUE
  b[8:9, 15:16] <- FALSE  # a hole of 4 pixels
  b[18:19, 28:30] <- FALSE  # a notch in the top edge, 6 pixels
  a <- shacc(b)
  expect_no_error(drw(plot(a)))
  expect_equal(nrow(a$acc), 2, tolerance = testthat_tolerance())
  expect_identical(a$acc$type, c("missing", "missing"))
  expect_equal(a$acc$area, c(4, 6), tolerance = testthat_tolerance())
  expect_equal(c(a$acc$row[1], a$acc$col[1]), c(8.5, 15.5))
  expect_equal(c(a$acc$row[2], a$acc$col[2]), c(18.5, 29))
  # the notch is wider than tall: its axis is horizontal
  expect_equal(a$acc$orient[2], 0, tolerance = testthat_tolerance())
  expect_equal(a$acc$elong[2], sqrt((9 / 12) / (4 / 12)),
      tolerance = testthat_tolerance())
  expect_identical(a$cand > 0, !b & (row(b) %in% 8:9 & col(b) %in% 15:16 |
                                       row(b) %in% 18:19 & col(b) %in% 28:30))
  expect_equal(nrow(a$wear), 0, tolerance = testthat_tolerance())
  expect_output(print(a), "confirmed or rejected by an examiner")
  # minpx drops the small hole
  expect_equal(shacc(b, minpx = 5)$acc$area, 6,
      tolerance = testthat_tolerance())
})

test_that("shacc orientation follows the moments of a diagonal group", {
  b <- matrix(FALSE, 12, 12)
  b[3:10, 3:10] <- TRUE
  b[cbind(4:7, 4:7)] <- FALSE  # a diagonal scratch from top left
  a <- shacc(b)
  expect_equal(nrow(a$acc), 1, tolerance = testthat_tolerance())
  # rows grow downwards: a top-left to bottom-right line runs at -45 degrees
  expect_equal(a$acc$orient, -45, tolerance = testthat_tolerance())
})

test_that("shacc ellipse finds excess, and flags irregular regions as wear", {
  b <- matrix(FALSE, 40, 40)
  e <- (row(b) - 20)^2 / 100 + (col(b) - 20)^2 / 36 <= 1
  b[e] <- TRUE
  b[19:21, 27:31] <- TRUE  # a spur out of the right side
  a <- shacc(b, "ellipse", minpx = 3)
  expect_true(any(a$acc$type == "excess" & a$acc$col > 26))
  # a comb: solidity well below 0.8
  w <- matrix(FALSE, 20, 20)
  w[2:4, 2:18] <- TRUE
  for (j in seq(2, 18, 4)) w[5:18, j] <- TRUE
  s <- shacc(w, minwear = 10)
  expect_equal(nrow(s$wear), 1, tolerance = testthat_tolerance())
  expect_lt(s$wear$solid, 0.8)
  expect_error(shacc(matrix(0.5, 2, 2)), "binary image")
  expect_error(shacc(b, minpx = 0), "minpx")
})
