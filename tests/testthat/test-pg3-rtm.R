# The definitions of crchyp(), hitscr() and rtmfit().

test_that("crchyp(), hitscr() and rtmfit() follow their help pages", {
  x <- c(0, 4, 2, 1)
  y <- c(0, 0, 3, 1)
  r <- crchyp(x, y, home = rbind(c(2, 0), c(9, 9)))
  d <- as.matrix(dist(cbind(x, y)))
  k <- which(d == max(d), arr.ind = TRUE)[1, ]
  expect_equal(r$r, max(d) / 2, tolerance = testthat_tolerance())
  cen <- colMeans(cbind(x, y)[sort(k), ])
  expect_equal(unname(unlist(r$centre)), unname(cen),
      tolerance = testthat_tolerance())
  inn <- sqrt((x - cen[1])^2 + (y - cen[2])^2) <= r$r + 1e-12 * max(1, r$r)
  expect_equal(r$share, mean(inn), tolerance = testthat_tolerance())
  expect_equal(r$mar, c(TRUE, FALSE), tolerance = testthat_tolerance())
  s <- c(0.9, 0.5, 0.7, 0.5, 0.1)
  h <- hitscr(s, home = 2)
  expect_equal(c(h$hit, h$hitt), 100 * c(2, 4) / 5,
      tolerance = testthat_tolerance())
  yy <- c(1, 2, 4, 8, 3, 5)
  z <- data.frame(bars = c(0, 1, 0, 1, 0, 1), stops = c(0, 0, 1, 1, 1, 0))
  f <- rtmfit(yy, as.list(z))
  g <- glm(yy ~ bars + stops, family = poisson(), data = z)
  expect_equal(f$coef$est, unname(coef(g)), tolerance = 1e-8)
  rr <- exp(as.matrix(z) %*% coef(g)[-1])
  expect_equal(f$cells$score, c(rr / min(rr)), tolerance = 1e-8)
})
