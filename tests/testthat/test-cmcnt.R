# cmcnt(): congruent matching cells by grid registration of each cell.

shifted <- function() {
  set.seed(5)
  a <- matrix(rnorm(40 * 40), 40)
  b <- matrix(NA_real_, 40, 40)
  b[1:38, ] <- a[3:40, ] + matrix(rnorm(38 * 40, 0, 0.2), 38)
  list(a = a, b = b)
}

test_that("cmcnt finds the common registration of a shifted copy", {
  s <- shifted()
  r <- cmcnt(s$a, s$b, cell = 10, ang = c(-3, 0, 3), maxs = 3)
  expect_no_error(drw(plot(r)))
  expect_s3_class(r, "cmcnt")
  expect_equal(nrow(r$cells), 16, tolerance = testthat_tolerance())
  expect_equal(unname(r$reg), c(0, 0, -2), tolerance = testthat_tolerance())
  low <- r$cells[r$cells$row >= 2, ]
  expect_true(all(low$cmc))
  expect_true(all(low$dy == -2 & low$dx == 0 & low$ang == 0))
  expect_gte(r$n, 12)
  # the correlation of one cell at its registration, from the definition
  i <- which(r$cells$row == 3 & r$cells$col == 2)
  expect_equal(r$cells$ccf[i], stats::cor(as.vector(s$a[21:30, 11:20]),
                                          as.vector(s$b[19:28, 11:20])),
               tolerance = 1e-12)
})

test_that("cmcnt counts few cells for unrelated surfaces", {
  set.seed(6)
  a <- matrix(rnorm(1600), 40)
  b <- matrix(rnorm(1600), 40)
  r <- cmcnt(a, b, cell = 10, ang = 0, maxs = 2, tccf = 0.6)
  expect_lte(r$n, 1)
})

test_that("cmcnt rotation is an exact quarter turn at 90 degrees", {
  b <- matrix(as.numeric(1:25), 5)
  expect_equal(.cmrot(b, 90), t(b)[, 5:1], tolerance = testthat_tolerance())
  expect_identical(.cmrot(b, 0), b)
  expect_equal(.cmrot(b, 360), b, tolerance = testthat_tolerance())
})

test_that("cmcnt skips cells without valid pixels", {
  s <- shifted()
  a <- s$a
  a[1:10, 1:10] <- NA
  r <- cmcnt(a, s$b, cell = 10, ang = 0, maxs = 3)
  expect_true(is.na(r$cells$ccf[1]))
  expect_false(r$cells$cmc[1])
  expect_equal(r$ncell, sum(!is.na(r$cells$ccf)),
      tolerance = testthat_tolerance())
})

test_that("cmcnt refuses impossible inputs and plots", {
  a <- matrix(rnorm(100), 10)
  expect_error(cmcnt(a, a[1:9, ], 3), "one size")
  expect_error(cmcnt(a, a, 20), "larger")
  expect_error(cmcnt(a, a, 2), "cell")
  expect_error(cmcnt(a, a, 5, minv = 0), "minv")
  expect_error(cmcnt(a, a, 5, tccf = 2), "tccf")
  pdf(NULL)
  on.exit(dev.off())
  d <- plot(cmcnt(a, a, 5, ang = 0, maxs = 1))
  expect_equal(nrow(d), 4, tolerance = testthat_tolerance())
  expect_true(all(d$cmc))
})
