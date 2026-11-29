# The models of the help pages of R/fbloop.R and R/fdrep.R, computed from
# their definitions in plain R and compared with the functions.

test_that("fbloop() is the urn of the page, draw for draw", {
  lam <- c(0.3, 0.6, 0.2)
  for (fix in c(FALSE, TRUE)) {
    a <- fbloop(lam, days = 40, prior = c(1, 2, 1), fix = fix, nrep = 1,
                seed = 7)
    set.seed(7)
    n <- c(1, 2, 1)
    for (t in 1:40) {
      p <- n / sum(n)
      u <- stats::runif(1)
      v <- stats::runif(1)
      r <- min(1 + sum(u >= cumsum(p)), 3)
      if (v < lam[r]) n[r] <- n[r] + if (fix) 1 / p[r] else 1
    }
    expect_equal(unname(a$final[1, ]), n / sum(n), tolerance = 1e-12)
  }
})

test_that("fdrep() is the median of the groups' type-1 quantiles", {
  x <- c(1, 2, 3, 4, 3, 4, 5, 6, 10, 20, 30)
  g <- rep(c("a", "b", "c"), c(4, 4, 3))
  r <- fdrep(x, g, lambda = 0.25)$x
  u <- ave(x, g, FUN = function(v) rank(v) / length(v))
  q <- vapply(c("a", "b", "c"), function(l) {
    stats::quantile(x[g == l], u, type = 1, names = FALSE)
  }, numeric(11))
  tgt <- apply(q, 1, stats::median)
  expect_equal(r, 0.75 * x + 0.25 * tgt, tolerance = 1e-14)
})
