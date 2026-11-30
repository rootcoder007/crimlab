# The block property and the imbalance bound of the rndalc() help page.

test_that("rndalc() complete blocks hold the exact ratio", {
  r <- rndalc(50, arms = c("A", "B"), ratio = c(2, 1), block = c(3, 6),
              seed = 11)
  a <- r$alloc
  for (b in unique(a$block)) {
    s <- a$arm[a$block == b]
    if (length(s) %% 3 == 0 && b != max(a$block)) {
      expect_equal(sum(s == "A"), 2 * sum(s == "B"),
          tolerance = testthat_tolerance())
    }
  }
  na <- cumsum(a$arm == "A")
  nb <- cumsum(a$arm == "B")
  expect_true(all(abs(na - nb * 2) <= 2 * 6 / 3 + 1e-12))
  expect_equal(sum(r$tab), 50, tolerance = testthat_tolerance())
})
