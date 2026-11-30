# The prediction rule of the rfor() help page on cases it pins down.

test_that("rfor() of unsplit trees predicts the bag mean", {
  set.seed(1)
  x <- matrix(runif(40), 20)
  y <- rnorm(20)
  w <- rep(1:2, 10)
  r <- rfor(x, y, ntree = 3, minnode = 100, frac = 1, repl = FALSE, w = w)
  expect_equal(r$pred, rep(sum(w * y) / sum(w), 20), tolerance = 1e-12)
  # one tree, every row in its own leaf: the tree interpolates
  x2 <- matrix(1:10, 10)
  y2 <- (1:10)^2
  r2 <- rfor(x2, y2, ntree = 1, minnode = 1, frac = 1, repl = FALSE,
             mtry = 1)
  expect_equal(r2$pred, y2, tolerance = testthat_tolerance())
})
