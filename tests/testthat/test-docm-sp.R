# The point-pattern functions recomputed from the definitions in their
# help pages.

test_that("cgmedn() and cvhull() are the formulas of their help", {
  x <- c(0, 4, 4, 0, 2, 1, 3)
  y <- c(0, 0, 3, 3, 1, 2, 4)
  expect_equal(unname(cgmedn(x, y)), c(median(x), median(y)),
      tolerance = testthat_tolerance())
  h <- cvhull(x, y)
  v <- cbind(x, y)[h$idx, ]
  w <- rbind(v[-1, ], v[1, ])
  expect_equal(h$area, sum(v[, 1] * w[, 2] - w[, 1] * v[, 2]) / 2,
               tolerance = 1e-12)
  expect_equal(h$perim, sum(sqrt(rowSums((w - v)^2))), tolerance = 1e-12)
  expect_identical(sort(h$idx), sort(chull(x, y)))
})

test_that("fzmode() and stmavg() count and average as their help says", {
  set.seed(13)
  x <- runif(30, 0, 5)
  y <- runif(30, 0, 5)
  d <- as.matrix(dist(cbind(x, y)))
  expect_equal(fzmode(x, y, r = 1), unname(rowSums(d <= 1)),
      tolerance = testthat_tolerance())
  dm <- as.matrix(dist(cbind(x, y), method = "manhattan"))
  expect_equal(fzmode(x, y, r = 1, metric = "manhattan"),
               unname(rowSums(dm <= 1)), tolerance = testthat_tolerance())
  cn <- rpois(30, 2)
  expect_equal(fzmode(x, y, r = 1, count = cn), unname(drop((d <= 1) %*% cn)),
      tolerance = testthat_tolerance())
  tt <- c(3, 1, 2, 2, 5, 4, 1)
  xx <- c(1, 2, 3, 4, 5, 6, 7)
  yy <- xx^2
  o <- order(tt)
  m <- t(vapply(seq_along(tt), function(q) {
    w <- max(1, q - 2):min(7, q + 2)
    c(mean(xx[o][w]), mean(yy[o][w]), length(w))
  }, numeric(3)))
  r <- stmavg(xx, yy, t = tt, span = 5)
  expect_equal(unname(as.matrix(r[o, c("mx", "my", "n")])), unname(m),
               tolerance = 1e-12)
})

test_that("kmpart() takes Lloyd's steps of its help", {
  set.seed(14)
  x <- c(rnorm(20), rnorm(20, 4))
  y <- c(rnorm(20), rnorm(20, 3))
  c0 <- cbind(c(-1, 0, 5), c(0, 2, 3))
  cx <- c0
  for (it in 1:50) {
    g <- apply(cbind(x, y), 1, function(p) which.min(colSums((t(cx) - p)^2)))
    if (it > 1 && identical(g, g0)) break
    g0 <- g
    for (j in 1:3) if (any(g == j)) cx[j, ] <- colMeans(cbind(x, y)[g == j, ])
  }
  r <- kmpart(x, y, k = 3, init = c0)
  expect_equal(r$cl, g, tolerance = testthat_tolerance())
  expect_equal(unname(as.matrix(r$cen[, c("x", "y")])), unname(cx),
               tolerance = 1e-12)
  ss <- sum((cbind(x, y) - cx[g, ])^2)
  expect_equal(unname(r$fit["ss"]), ss, tolerance = 1e-10)
  expect_equal(unname(r$fit["conv"]), 1, tolerance = testthat_tolerance())
  k <- kmeans(cbind(x, y), c0, algorithm = "Lloyd", iter.max = 50)
  expect_equal(r$cl, unname(k$cluster), tolerance = testthat_tolerance())
})

test_that("stacel() circles, merging and areas are those of its help", {
  set.seed(15)
  x <- c(rnorm(15, 2, 0.2), runif(30, 0, 10), rnorm(10, 7, 0.2))
  y <- c(rnorm(15, 2, 0.2), runif(30, 0, 10), rnorm(10, 7, 0.2))
  win <- c(0, 10, 0, 10)
  g <- expand.grid(a = 0:9, b = 0:9)
  gx <- win[1] + g$a * 10 / 9
  gy <- win[3] + g$b * 10 / 9
  inc <- sqrt(outer(gx, x, "-")^2 + outer(gy, y, "-")^2) <= 1
  cnt <- rowSums(inc)
  o <- order(-cnt, seq_along(cnt))
  keep <- o[cnt[o] >= 2][1:8]
  s <- inc[keep, , drop = FALSE]
  a <- (s %*% t(s)) > 0
  for (i in 1:8) a <- (a %*% a) > 0
  grp <- apply(a, 1, which.max)
  pts <- lapply(unique(grp), function(q) {
    which(colSums(s[grp == q, , drop = FALSE]) > 0)
  })
  pts <- Filter(function(p) length(p) >= 5, pts)
  pts <- pts[order(-lengths(pts))]
  r <- stacel(x, y, win = win, nx = 10, ny = 10, r = 1, top = 8, minpts = 5)
  expect_equal(r$clusters$points, lengths(pts),
      tolerance = testthat_tolerance())
  for (q in seq_along(pts)) {
    expect_identical(which(r$cl == q), pts[[q]])
    expect_equal(r$clusters$mx[q], mean(x[pts[[q]]]), tolerance = 1e-12)
  }
})

test_that("jtacc() hit scores are the shares of its help", {
  p <- matrix(c(1, 3, 3, 2, 0, 5), 3, 2)
  r <- jtacc(p, win = c(0, 3, 0, 2), base = c(1.5, 0.5))
  ph <- p[2, 1]
  expect_equal(unname(r["p"]), ph, tolerance = testthat_tolerance())
  expect_equal(unname(r["hitbest"]), (1 + sum(p > ph)) / 6,
      tolerance = testthat_tolerance())
  expect_equal(unname(r["hitworst"]), sum(p >= ph) / 6,
      tolerance = testthat_tolerance())
  expect_equal(unname(r["peak"]), 6, tolerance = testthat_tolerance())
  expect_equal(unname(r["err"]), sqrt((2.5 - 1.5)^2 + (1.5 - 0.5)^2),
               tolerance = 1e-12)
})
