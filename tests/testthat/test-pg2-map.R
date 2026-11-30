# The formulas of the help pages of R/map.R, computed from their
# definitions in plain R and compared with the functions.

test_that("chomap() breaks and classes; prpmap() radii", {
  sq <- function(x0) cbind(x0 + c(0, 1, 1, 0), c(0, 0, 1, 1))
  polys <- lapply(0:5, sq)
  v <- c(3, 10, 1, 7, 2, 30)
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  q <- chomap(polys, v, brk = 3)
  e <- chomap(polys, v, brk = 3, mthd = "equal")
  r <- prpmap(c(0, 4, 1, 3), c(0, 1, 3, 4), v = c(4, 1, 0, 9), rmax = 2)
  grDevices::dev.off()
  unlink(f)
  b <- stats::quantile(v, (0:3) / 3, type = 7, names = FALSE)
  expect_equal(q$breaks, b, tolerance = 1e-14)
  expect_equal(q$areas$cls,
               findInterval(v, b, rightmost.closed = TRUE, all.inside = TRUE),
                   tolerance = testthat_tolerance())
  expect_equal(e$breaks, seq(1, 30, length.out = 4), tolerance = 1e-14)
  expect_equal(r$pts$r, 2 * sqrt(c(4, 1, 0, 9) / 9), tolerance = 1e-14)
})
