# The estimator of the ratetc() help page, computed literally.

test_that("ratetc() TOC, AUTOC and Qini are the means of its help", {
  set.seed(8)
  n <- 30
  pri <- round(runif(n), 1)
  g <- rnorm(n) + pri
  r <- ratetc(pri, score = g, q = c(0.25, 0.5, 1), nboot = 0)
  o <- order(-pri)
  gs <- g[o]
  ps <- pri[o]
  gs <- ave(gs, ps)
  gb <- mean(g)
  toc <- cumsum(gs) / seq_len(n) - gb
  expect_equal(r$est$est[r$est$term == "autoc"], mean(toc),
               tolerance = 1e-12)
  expect_equal(r$est$est[r$est$term == "qini"],
               mean(seq_len(n) / n * toc), tolerance = 1e-12)
  tu <- function(u) {
    k <- floor(n * u)
    (sum(gs[seq_len(k)]) + (n * u - k) * if (k < n) gs[k + 1] else 0) /
      (n * u) - gb
  }
  expect_equal(r$toc$est, vapply(c(0.25, 0.5, 1), tu,
      FUN.VALUE = 0), tolerance = 1e-12)
  expect_equal(r$ate, gb, tolerance = testthat_tolerance())
})
