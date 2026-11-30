# The projection rule of the snapln() help page.

test_that("snapln() distance, foot and position follow the help", {
  seg <- data.frame(id = c("s1", "s1", "s2", "s2"), x = c(0, 10, 10, 10),
                    y = c(0, 0, 0, 8))
  px <- c(3, 9, 12, 5)
  py <- c(2, 1, 4, -1)
  r <- snapln(px, py, seg = seg)
  expect_output(print(r))
  foot <- function(p, a, b) {
    u <- min(1, max(0, sum((p - a) * (b - a)) / sum((b - a)^2)))
    q <- a + u * (b - a)
    c(sqrt(sum((p - q)^2)), u)
  }
  for (i in 1:4) {
    p <- c(px[i], py[i])
    d1 <- foot(p, c(0, 0), c(10, 0))
    d2 <- foot(p, c(10, 0), c(10, 8))
    k <- if (d1[1] <= d2[1]) 1 else 2
    expect_equal(r$pts$dist[i], min(d1[1], d2[1]), tolerance = 1e-12)
    expect_equal(r$pts$pos[i], c(d1[2], d2[2])[k], tolerance = 1e-12)
  }
  expect_equal(r$cnt$len, c(10, 8), tolerance = testthat_tolerance())
  expect_equal(r$cnt$rate, r$cnt$n / c(10, 8), tolerance = testthat_tolerance())
})
