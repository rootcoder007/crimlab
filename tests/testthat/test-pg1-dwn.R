# The formulas of the dviscr, dwnexp and tailwd pages, from their
# definitions.

test_that("dviscr: the kinship index of a sibling, product over markers", {
  fr <- data.frame(locus = rep(c("A", "B"), each = 3),
                   allele = rep(c("1", "2", "3"), 2),
                   freq = c(0.2, 0.3, 0.5, 0.1, 0.6, 0.3))
  rem <- data.frame(id = "r", locus = c("A", "B"), a1 = c("1", "2"),
                    a2 = c("2", "2"))
  ref <- data.frame(id = "f", locus = c("A", "B"), a1 = c("1", "2"),
                    a2 = c("3", "3"))
  r <- dviscr(rem, ref, fr, rel = "sibling")
  # marker A: G2 = 12, G1 = 13; q_1(G2) = p_2 = 0.3, q_3(G2) = 0
  ka <- 1 / 4 + 1 / 2 * (0.5 * (0.3 + 0)) / (2 * 0.2 * 0.3) + 0
  # marker B: G2 = 22, G1 = 23; q_2(G2) = p_2 = 0.6, q_3 = 0
  kb <- 1 / 4 + 1 / 2 * (0.5 * (0.6 + 0)) / 0.36 + 0
  expect_equal(r$lr, ka * kb, tolerance = 1e-12)
  expect_equal(r$nfp, min(1, 1 / (ka * kb)), tolerance = 1e-12)
})

test_that("dwnexp: the sector rule and tailwd's component", {
  r <- dwnexp(sx = 0, sy = 0, sper = NULL, sdir = 270,
              rx = c(100, -100, 100), ry = c(0, 0, 100), rule = "sector",
              half = 30, rad = 500, from = TRUE)
  # wind from 270 blows to 90 (east): only the place due east is reached
  expect_equal(r$n, c(1, 0, 0), tolerance = testthat_tolerance())
  tw <- tailwd(c(70, 160, 250), c(5, 5, 5), course = 250)
  expect_equal(tw, 5 * cos((c(70, 160, 250) + 180 - 250) * pi / 180),
               tolerance = 1e-14)
})
