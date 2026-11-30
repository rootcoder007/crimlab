# The closed forms of nsbnd(), impfpr() and rnkres().

test_that("nsbnd(), impfpr() and rnkres() follow their help", {
  po <- c(a = 0.35, b = 0.55)
  r <- nsbnd(po, a = c(0, 0.1), b = c(0, 0.2))
  as <- pmin(0.1, po)
  bs <- pmin(0.2, 1 - po)
  expect_equal(r$bnd$lo, unname((po - as) / (1 - as - 0)),
      tolerance = testthat_tolerance())
  expect_equal(r$bnd$hi, unname((po - 0) / (1 - 0 - bs)),
      tolerance = testthat_tolerance())
  f <- impfpr(p = c(0.3, 0.5), ppv = 0.6, fnr = 0.25)
  p <- c(0.3, 0.5)
  expect_equal(unname(f), p / (1 - p) * (0.4 / 0.6) * 0.75,
      tolerance = testthat_tolerance())
  k <- rnkres(c(a = 0.2, b = 0.35, c = 0.8), hw = c(0.1, 0.1, 0.05))
  est <- c(0.2, 0.35, 0.8)
  hw <- c(0.1, 0.1, 0.05)
  id <- abs(outer(est, est, "-")) > outer(hw, hw, "+")
  expect_equal(unname(k$id[upper.tri(k$id)]), id[upper.tri(id)],
      tolerance = testthat_tolerance())
})
