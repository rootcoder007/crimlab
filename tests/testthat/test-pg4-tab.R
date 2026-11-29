# tabrpt() rates and thrtst() hit-rate test recomputed from their help.

test_that("tabrpt() pooled rates are per x sum of counts over population", {
  d <- data.frame(yr = rep(2020:2023, 2), g = rep(c("a", "b"), each = 4),
                  n = c(30, 35, 28, 40, 12, 15, 11, 20),
                  pop = c(1e4, 1e4, 1.1e4, 1.1e4, 5e3, 5e3, 5e3, 6e3))
  r <- tabrpt(d, "n", "yr", by = "g", pop = "pop", per = 1000)
  ra <- 1000 * sum(d$n[1:4]) / sum(d$pop[1:4])
  rb <- 1000 * sum(d$n[5:8]) / sum(d$pop[5:8])
  rt <- r$rates
  v <- unlist(rt[vapply(rt, is.data.frame, NA)][[1]][, c("rate")])
  expect_equal(sort(unname(v)), sort(c(ra, rb)), tolerance = 1e-12)
})

test_that("thrtst() outcome test is the z of its help", {
  d <- data.frame(g = c("a", "b", "c"), st = c(1000, 800, 600),
                  s = c(100, 120, 90), h = c(30, 24, 27))
  r <- thrtst(d$st, d$s, d$h, d$g, ref = "a")
  h <- d$h / d$s
  z <- (h - h[1]) / sqrt(h * (1 - h) / d$s + h[1] * (1 - h[1]) / d$s[1])
  ht <- r$hit
  expect_equal(ht$hrate, h, tolerance = 1e-14)
  expect_equal(ht$z[-1], z[-1], tolerance = 1e-12)
})
