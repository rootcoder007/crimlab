# The counts of the rgnmapcmp() help page.

test_that("rgnmapcmp() counts units and cells as its help says", {
  pub <- data.frame(u = c("a", "b ", "c"), v = c("1", "2", "3"),
                    z = c(1, 2, NA))
  obs <- data.frame(u = c("a", "b", "d"), v = c("1", "9", "3"),
                    z = c(1 + 1e-12, 2.1, NA))
  r <- rgnmapcmp(pub, obs, "u")
  expect_equal(r$cells, c(4, 2, 2), tolerance = testthat_tolerance())
  expect_equal(r$mismatched, c(2, 1, 1), tolerance = testthat_tolerance())
})
