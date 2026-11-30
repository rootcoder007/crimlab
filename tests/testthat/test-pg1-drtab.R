# The flag rule of the drfttab page, from the column tests.

test_that("drfttab: p < alpha or a large PSI on enough values", {
  set.seed(27)
  a <- data.frame(u = rnorm(200), g = sample(c("a", "b"), 200, TRUE))
  b <- data.frame(u = rnorm(200, 0.5), g = sample(c("a", "b"), 200, TRUE))
  r <- drfttab(a, b, alpha = 0.01)
  k <- drftks(a$u, b$u)
  ps <- drftpsi(a$u, b$u)
  ru <- r[r$column == "u", ]
  fl <- k[["p_value"]] < 0.01 || (ps[["psi"]] > 0.25 && 200 >= 100)
  expect_equal(ru$p, k[["p_value"]], tolerance = 1e-12)
  expect_equal(isTRUE(ru$flag), fl, tolerance = testthat_tolerance())
  h <- drfthomog(a$g, b$g)
  expect_equal(r$p[r$column == "g"], h[["p_value"]], tolerance = 1e-12)
})
