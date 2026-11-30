# plot.ctabx(type = "mosaic"): tile areas, residual shading bins, and the
# default plot unchanged.

test_that("tiles: widths by row totals, heights by row proportions", {
  tab <- matrix(c(20, 5, 10, 15, 30, 0), 2,
                dimnames = list(force = c("hands", "CEW"),
                                inj = c("none", "minor", "major")))
  d <- .pmtile(tab)
  n <- sum(tab)
  a <- (d$x1 - d$x0) * (d$y1 - d$y0) / ((1 - 0.02) * (1 - 2 * 0.02))
  expect_equal(a, c(t(tab)) / n, tolerance = 1e-12)
  expect_equal(unique(d$x1 - d$x0), unname((1 - 0.02) * rowSums(tab) / n),
               tolerance = 1e-12)
  e <- outer(rowSums(tab), colSums(tab)) / n
  expect_equal(d$res, c(t((tab - e) / sqrt(e))), tolerance = 1e-12)
  # first column at the top of each strip, gaps of 0.02
  expect_equal(d$y1[d$col == "none"], c(1, 1), tolerance = testthat_tolerance())
  expect_equal(d$x0[d$row == "CEW"][1], (1 - 0.02) * 60 / 80 + 0.02,
               tolerance = 1e-12)
  # an empty row is left out
  t2 <- rbind(tab, other = 0)
  expect_equal(.pmtile(t2), d, tolerance = testthat_tolerance())
})

test_that("the plot draws from a ctabx result; the default is unchanged", {
  wp <- c("none", "none", "knife", "gun", "none", "knife", "gun", "none",
          "gun", "none")
  fc <- c("hands", "hands", "CEW", "firearm", "CEW", "hands", "firearm",
          "hands", "CEW", "hands")
  r <- ctabx(wp, fc)
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  m <- plot(r, type = "mosaic")
  expect_s3_class(m, "data.frame")
  expect_equal(sum(m$n), 10, tolerance = testthat_tolerance())
  expect_equal(nrow(m), length(r$tab[rowSums(r$tab) > 0,
                                     colSums(r$tab) > 0]),
                                         tolerance = testthat_tolerance())
  old <- plot(r)
  expect_named(old, c("row", "col", "value"))
  expect_error(plot(r, type = "bars"), "type")
  grDevices::dev.off()
  unlink(f)
})
