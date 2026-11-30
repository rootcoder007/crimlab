# The definitions of the prohs() and pscred() help pages.

test_that("prohs() risk, hot cells and PAI follow their definitions", {
  p <- cbind(x = c(150, 420, 380, 90, 260, 440, 120),
             y = c(150, 330, 360, 410, 210, 70, 140))
  tt <- c(80, 95, 98, 60, 99, 101, 104)
  r <- prohs(p, t = tt, at = 100, win = c(0, 500, 0, 500), cell = 100,
             bw = 200, tw = 30, tunit = 7, top = 0.2, ahead = 7)
  cx <- seq(50, 450, 100)
  z <- outer(cx, cx, Vectorize(function(u, v) {
    k <- tt < 100 & tt >= 70
    d <- sqrt((u - p[k, 1])^2 + (v - p[k, 2])^2)
    sum((d <= 200) / (1 + d / 100) / (1 + (100 - tt[k]) / 7))
  }))
  expect_equal(r$z, z, tolerance = 1e-12, ignore_attr = TRUE)
  kh <- ceiling(0.2 * 25)
  hot <- matrix(FALSE, 5, 5)
  hot[order(-z)[seq_len(kh)]] <- TRUE
  hot <- hot & z > 0
  expect_equal(unclass(r$hot), hot, ignore_attr = TRUE)
  te <- tt >= 100 & tt < 107
  hc <- hot[cbind(floor(p[te, 1] / 100) + 1, floor(p[te, 2] / 100) + 1)]
  expect_equal(unname(r$eval[c("n", "hits")]), c(sum(te), sum(hc)),
      tolerance = testthat_tolerance())
  expect_equal(unname(r$eval["pai"]), (sum(hc) / sum(te)) / (sum(hot) / 25),
      tolerance = testthat_tolerance())
})

test_that("pscred() is ratio times days and the remainder", {
  r <- pscred(c(10, 30, 45), ratio = c(1, 1.5, 1.5), sentence = 60)
  expect_equal(r$credit, c(10, 45, 67.5))
  expect_equal(r$remain, pmax(60 - c(10, 45, 67.5), 0),
      tolerance = testthat_tolerance())
})
