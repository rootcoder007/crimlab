# Tests of R/losgeo.R (moved here from test-losx.R).

test_that("losgeo: label anchors and box come from the core", {
  V <- rbind(c(-3, 3), c(-2.3, 2.6), c(1.2, 0.6), c(1, -1))
  C <- rbind(c(-2, 2), c(2, -2))
  g <- losgeo(V, C)
  expect_equal(g$box, c(-3, 2, -2, 3), tolerance = testthat_tolerance())
  expect_equal(g$lv, V + matrix(0.03 * 5, 4, 2), tolerance = 1e-12)
  expect_silent(plot(g, which = 1, vlab = c("X", "X'", "Y'", "Y"),
                     clab = c("A", "B")))
  expect_silent(plot(g, which = 1, vlab = TRUE, line = FALSE))
  expect_true(is.na(g$rho))
  expect_length(g$diss, 0L)
})
