# xpcp() profiles and ssdup() groups from the definitions in their help.

test_that("xpcp() profiles are predictions with one input moved", {
  set.seed(20)
  x <- cbind(a = rnorm(20), b = rnorm(20))
  f <- function(m) 1 + 2 * m[, "a"] - 0.5 * m[, "b"]^2
  p <- xpcp(x, f, "a", newx = x[1:2, ], grid = 4)
  expect_output(print(p))
  ref <- t(vapply(1:2, function(r) {
    vapply(p$grid, function(z) {
      m <- x[r, , drop = FALSE]
      m[, "a"] <- z
      f(m)
    }, 0)
  }, numeric(4)))
  expect_equal(unname(p$prof), ref, tolerance = 1e-12)
  expect_equal(unname(p$pred), unname(f(x[1:2, ])), tolerance = 1e-12)
})

test_that("ssdup() groups rows equal on same that differ on diff", {
  d <- data.frame(amt = c(10, 10, 10, 5, 5, 7), inv = c(1, 1, 1, 2, 2, 3),
                  ven = c("a", "a", "b", "c", "c", "d"))
  r <- ssdup(d, same = c("amt", "inv"), diff = "ven")
  expect_identical(sort(r$row[r$type == "sss"]), c(1L, 2L, 4L, 5L))
  expect_identical(sort(r$row[r$type == "ssd"]), 1:3)
})
