# The weights of spwt() computed from the definitions of its help.

test_that("spwt() neighbour sets and weights are those of its help", {
  set.seed(2)
  p <- cbind(x = runif(15), y = runif(15))
  d <- as.matrix(dist(p))
  # knn, inverse distance squared, row-standardised
  w <- spwt(p, k = 3, idw = 2)
  for (i in 1:15) {
    j <- order(replace(d[i, ], i, Inf))[1:3]
    w0 <- d[i, j]^-2
    q <- w$i == i
    expect_identical(w$j[q], unname(sort(j)))
    expect_equal(w$w[q], unname((w0 / sum(w0))[order(j)]), tolerance = 1e-12)
  }
  # band: distance <= d, raw weights 1
  b <- spwt(p, type = "band", d = 0.3, style = "raw")
  a <- which(d <= 0.3 & row(d) != col(d), arr.ind = TRUE)
  a <- a[order(a[, 1], a[, 2]), , drop = FALSE]
  expect_identical(cbind(b$i, b$j), unname(a))
  expect_identical(b$w, rep(1, nrow(a)))
  # manhattan distances
  m <- spwt(p, k = 2, metric = "manhattan")
  dm <- as.matrix(dist(p, method = "manhattan"))
  expect_equal(m$d, dm[cbind(m$i, m$j)], tolerance = 1e-12)
  # ties at the k-th distance go to the lower row number
  g <- cbind(c(0, 1, -1, 0, 0), c(0, 0, 0, 1, -1))
  t1 <- spwt(g, k = 2)
  expect_identical(t1$j[t1$i == 1], 2:3)
  # row standardisation: S0 is the number of units with neighbours
  cg <- spwt(nb = list(2, c(1, 3), 2, 0), type = "contig")
  expect_equal(sum(cg$w), 3, tolerance = 1e-12)
})
