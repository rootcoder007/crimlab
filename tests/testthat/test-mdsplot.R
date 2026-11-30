# The plot methods of the scaling family: each draws and returns the data
# it drew, checked against the result and the definitions of Borg and
# Groenen (2005, sections 3.3-3.4).

test_that("MDS plots: configuration, Shepard, scree and stress per point", {
  set.seed(1)
  D <- as.matrix(dist(matrix(rnorm(30), 10)))^1.2
  rownames(D) <- letters[1:10]
  f <- smacf(D)
  d <- drw(plot(f, D = D))
  expect_equal(d$x, f$coords[, 1], tolerance = testthat_tolerance())
  expect_equal(d$label, letters[1:10], tolerance = testthat_tolerance())
  s <- drw(plot(f, "shepard", D = D))
  expect_equal(s$delta, D[upper.tri(D)], tolerance = testthat_tolerance())
  expect_equal(s$dist, as.matrix(dist(f$coords))[upper.tri(D)],
               tolerance = 1e-12, ignore_attr = TRUE)
  p <- drw(plot(f, "spp", D = D))
  # the mean stress per point is the normalised stress (section 3.4)
  dd <- as.matrix(dist(f$coords))[upper.tri(D)]
  expect_equal(mean(p$spp), sum((D[upper.tri(D)] - dd)^2) /
                 sum(D[upper.tri(D)]^2), tolerance = 1e-12)
  sc <- drw(plot(f, "scree", D = D, kmax = 3))
  expect_equal(sc$stress[2], sqrt(f$stress / sum(D[upper.tri(D)]^2)),
               tolerance = 1e-10)
  expect_error(drw(plot(f, "shepard")), "needs `D`")
  expect_error(drw(plot(f, dims = 1:3)), "two of")
})

test_that("cmdsf plots recover D from B; nmdsf draws monotone d-hats", {
  set.seed(2)
  D <- as.matrix(dist(matrix(rnorm(24), 8)))
  c2 <- cmdsf(D)
  s <- drw(plot(c2, "shepard"))
  expect_equal(s$delta, D[upper.tri(D)], tolerance = 1e-10)
  sc <- drw(plot(c2, "scree", kmax = 4))
  expect_equal(sc$stress[2], c2$stress, tolerance = 1e-12)
  n <- nmdsf(D, maxit = 50)
  sh <- drw(plot(n, "shepard", D = D))
  o <- order(sh$delta)
  expect_true(all(diff(sh$dhat[o]) >= -1e-12))
  expect_equal(sh$dhat[o], stats::isoreg(sh$dist[o])$yf, tolerance = 1e-12)
})

test_that("Procrustes, INDSCAL, GPA and bootstrap plots", {
  set.seed(3)
  X <- matrix(rnorm(12), 6)
  Tg <- X %*% matrix(c(0, 1, -1, 0), 2) + 1
  pr <- procrs(X, Tg)
  d <- drw(plot(pr, Tg))
  expect_equal(d$x, pr$rotated[, 1], tolerance = testthat_tolerance())
  expect_error(drw(plot(pr)), "target")
  D1 <- as.matrix(dist(X))
  D2 <- as.matrix(dist(X %*% diag(c(1, 0.5))))
  ind <- indscl(list(D1, D2))
  w <- drw(plot(ind))
  expect_equal(w$w1, ind$weights[, 1], tolerance = testthat_tolerance())
  g <- gproc(list(X, Tg, 2 * X))
  gp <- drw(plot(g))
  expect_equal(nrow(gp), 18L, tolerance = testthat_tolerance())
  V <- matrix(rnorm(200, rep(c(0, 1, 3, 4, 6), each = 40)), 40)
  b <- mdsbt(V, nboot = 20)
  e <- drw(plot(b, reps = TRUE))
  # every ellipse point is on (z - x_i)' S^-1 (z - x_i) = crit
  z1 <- as.matrix(e[e$label == "1", c("x", "y")])
  m2 <- mahalanobis(z1, b$est[1, ], b$cov[, , 1])
  expect_equal(m2, rep(b$crit, 100), tolerance = 1e-8, ignore_attr = TRUE)
  sb <- drw(plot(scboot(matrix(rnorm(100), 20, 5) + rep(1:5, each = 20),
                        nboot = 10)))
  expect_equal(nrow(sb), 5L, tolerance = testthat_tolerance())
})

test_that("biplots and the remaining pictures draw their coordinates", {
  tb <- matrix(c(8, 39, 25, 3, 13, 9, 30, 11, 2, 10, 7, 6, 39, 1, 2), 5)
  ca <- corran(tb)
  m <- drw(plot(ca))
  expect_equal(m$rows$x, ca$rowp[, 1], tolerance = testthat_tolerance())
  expect_equal(m$cols$x, ca$cols[, 1], tolerance = testthat_tolerance())
  sy <- drw(plot(ca, map = "symmetric"))
  expect_equal(sy$cols$x, ca$colp[, 1], tolerance = testthat_tolerance())
  set.seed(4)
  P <- prop.table(matrix(rpois(40, 20), 10), 1)
  b <- webip(P, acos(pmin(sqrt(P) %*% t(sqrt(P)), 1)))
  bb <- drw(plot(b))
  expect_equal(bb$cols$y, b$colc[, 2], tolerance = testthat_tolerance())
  v <- vecunf(matrix(rnorm(30), 6))
  vv <- drw(plot(v))
  expect_equal(vv$rows$x, v$coords[, 1], tolerance = testthat_tolerance())
  u <- udscl(as.matrix(dist(c(1, 2, 4, 8))))
  expect_equal(drw(plot(u))$x, u$coords, tolerance = testthat_tolerance())
  a <- asymds(matrix(c(0, 3, 1, 2, 0, 4, 5, 1, 0), 3))
  expect_equal(drw(plot(a))$y, a$coords[, 2], tolerance = testthat_tolerance())
})
