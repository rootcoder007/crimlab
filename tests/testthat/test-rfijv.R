# rfor(ijv = TRUE): the replayed bags reproduce the forest's out-of-bag
# predictions; the variance follows its formula from the trees and bags.

ijref <- function(tb, N, repl, s) {
  n <- ncol(N)
  B <- nrow(N)
  apply(tb, 1, function(t) {
    C <- colMeans((N - rep(colMeans(N), each = B)) * (t - mean(t)))
    if (repl) sum(C^2) - n / B^2 * sum((t - mean(t))^2)
    else (n - 1) / n * (n / (n - s))^2 * sum(C^2)
  })
}

test_that("bags, trees and the infinitesimal jackknife", {
  set.seed(5)
  x <- matrix(runif(150), 50)
  y <- x[, 1] + 2 * x[, 2] + rnorm(50)
  for (repl in c(TRUE, FALSE)) {
    fr <- if (repl) 1 else 0.5
    f <- rfor(x, y, ntree = 60, mtry = 2, frac = fr, repl = repl, seed = 7,
              ijv = TRUE)
    k <- .sv("rfijv", list(x = x, y = y, newx = x, ntree = 60,
                                     mtry = 2, minnode = 5, frac = fr,
                                     repl = repl, hon = FALSE, imb = 0,
                                     seed = 7))
    N <- t(matrix(k$inbag, 50))
    tb <- k$trees
    expect_equal(rowSums(N), rep(round(fr * 50), 60),
        tolerance = testthat_tolerance())
    ob <- vapply(1:50, function(i) mean(tb[i, N[, i] == 0]), FUN.VALUE = 0)
    ok <- is.finite(f$oob)
    expect_equal(ob[ok], f$oob[ok], tolerance = 1e-12)
    expect_equal(rowMeans(tb), f$pred, tolerance = 1e-12)
    v <- ijref(tb, N, repl, 25)
    expect_equal(f$var, v, tolerance = 1e-10)
    expect_equal(f$se, sqrt(pmax(v, 0)), tolerance = 1e-10)
  }
})

test_that("ijv refuses weights; plain calls are unchanged", {
  x <- matrix(runif(60), 30)
  y <- rnorm(30)
  expect_error(rfor(x, y, ntree = 5, w = rep(1, 30), ijv = TRUE), "w")
  a <- rfor(x, y, ntree = 5)
  expect_null(a$se)
  expect_equal(rfor(x, y, ntree = 5, ijv = TRUE)$pred, a$pred,
      tolerance = testthat_tolerance())
})
