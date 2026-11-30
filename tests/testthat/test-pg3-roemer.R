# The quantile and the summaries of the roemer() help page.

test_that("roemer() iop and value are those of its help", {
  y <- c(1, 4, 2, 8, 3, 9, 5, 6)
  ty <- c("a", "a", "a", "a", "b", "b", "b", "b")
  w <- c(1, 2, 1, 1, 1, 1, 2, 1)
  p <- c(0.25, 0.5, 1)
  r <- roemer(y, ty, probs = p, w = w)
  wq <- function(v, ww, pp) {
    o <- order(v)
    cw <- cumsum(ww[o]) / sum(ww)
    vapply(pp, function(z) v[o][which(cw >= z - 1e-12)[1]], FUN.VALUE = 0)
  }
  qa <- wq(y[1:4], w[1:4], p)
  qb <- wq(y[5:8], w[5:8], p)
  rg <- pmax(qa, qb) - pmin(qa, qb)
  expect_equal(unname(r$sum["iop"]), mean(rg), tolerance = testthat_tolerance())
  expect_equal(unname(r$sum["value"]), mean(pmin(qa, qb)),
      tolerance = testthat_tolerance())
})
